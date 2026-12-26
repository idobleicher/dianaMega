"""Screen PubMed for an E3 ligase for each candidate that no curated database assigns one to.

Searches the substrate's name together with ubiquitin / degron / proteasome vocabulary, then reads the
abstracts and reports which E3 ligase or substrate receptor is co-mentioned with degradation language.
"""
import json
import re
import sys
import threading
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree

import pandas as pd

BASE = Path(sys.argv[1])
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "degradomics-annotator"          # generic client name; no personal contact details are sent
MAX_PAPERS = 30
REQUESTS_PER_SECOND = 3
TOPIC = ('(ubiquitin*[tiab] OR ubiquityl*[tiab] OR degron[tiab] OR proteasom*[tiab] OR "E3"[tiab] '
         'OR cullin[tiab] OR CRL2[tiab] OR CRL4[tiab] OR "substrate receptor"[tiab] OR degrad*[tiab] '
         'OR "protein stability"[tiab] OR "half-life"[tiab] OR turnover[tiab])')
DEGRADATION_WORDS = re.compile(
    r"ubiquitin|ubiquityl|degron|proteasom|degrad|turnover|stabil|half-life|polyubiquit", re.I)
E3_FAMILY = re.compile(
    r"^(RNF\d|TRIM\d|FBXW\d|FBXL\d|FBXO\d|KLHL\d|KLHDC\d|ASB\d|SOCS\d|HERC\d|CUL\d|DCAF\d|UBR\d|WWP\d|"
    r"NEDD4|SMURF\d|ITCH|MDM2|MDM4|SKP1|SKP2|BTRC|FBXW7|FZR1|CDC20|SPOP|SPOPL|KEAP1|VHL|APPBP2|ZER1|"
    r"ZYG11A|ZYG11B|FEM1A|FEM1B|FEM1C|TRAF\d|PJA\d|MARCHF\d|BIRC\d|XIAP|SIAH\d|HUWE1|UBE3\d|UBE4\d|"
    r"STUB1|PRKN|LNX\d|MIB\d|MGRN1|RLIM|TOPORS|ARIH\d|RBX1|ANAPC\d|DTL|DDB\d|GID4|MKRN\d|PELI\d|RAD18|"
    r"RFWD\d|TRIP12|WSB\d|ZNRF\d|LTN1|HACE1|HECTD\d|UBR5|COP1|DET1|KCTD\d|BTBD\d|TNFAIP1|ZBTB16|CBL|CBLB|"
    r"CBLL1|PARK\d|TRPC4AP|CRBN|DCAF15|VPRBP|AMFR|RNF\d{2,3}|SYVN1|MARCH\d|UHRF\d|BARD1|BRCA1|CHFR|"
    r"TRAIP|NHLRC1|PPIL2|RCHY1|RNF4|SHPRH|TTC3|UBOX5|WDR\d+)$")


class Throttle:
    """Keep the whole pool inside NCBI's three-requests-a-second limit for anonymous clients."""

    def __init__(self, per_second):
        self.interval = 1.0 / per_second
        self.lock = threading.Lock()
        self.next_at = 0.0

    def wait(self):
        with self.lock:
            now = time.monotonic()
            self.next_at = max(now, self.next_at) + self.interval
            due = self.next_at - self.interval
        time.sleep(max(0.0, due - now))


THROTTLE = Throttle(REQUESTS_PER_SECOND)


def fetch(endpoint, **params):
    """One throttled E-utilities call, retried once on a transient failure."""
    params.update(tool=TOOL, db="pubmed")
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(params)
    for attempt in (1, 2):
        THROTTLE.wait()
        try:
            with urllib.request.urlopen(url, timeout=25) as reply:
                return reply.read()
        except OSError:
            if attempt == 2:
                return None
            time.sleep(1.5)
    return None


def abstracts_for(gene):
    """PMIDs and abstracts for one gene searched with the degradation vocabulary."""
    found = fetch("esearch.fcgi", retmode="json", retmax=MAX_PAPERS,
                  term=f'"{gene}"[Title/Abstract] AND {TOPIC}')
    if found is None:
        return None, []
    result = json.loads(found)["esearchresult"]
    pmids = result.get("idlist", [])
    if not pmids:
        return int(result.get("count", 0)), []
    payload = fetch("efetch.fcgi", retmode="xml", id=",".join(pmids))
    if payload is None:
        return int(result["count"]), []
    papers = []
    for article in ElementTree.fromstring(payload).iter("PubmedArticle"):
        pmid = article.findtext(".//PMID") or ""
        title = "".join(article.find(".//ArticleTitle").itertext()) if article.find(".//ArticleTitle") is not None else ""
        year = article.findtext(".//PubDate/Year") or article.findtext(".//PubDate/MedlineDate") or ""
        text = " ".join("".join(node.itertext()) for node in article.iter("AbstractText"))
        papers.append({"pmid": pmid, "year": year[:4], "title": title, "text": f"{title} {text}"})
    return int(result["count"]), papers


ACTS_ON = (r"(?:ubiquitinat\w*|ubiquitylat\w*|degrad\w*|destabilis\w*|destabiliz\w*|targets?|targeting|"
           r"turnover|proteolysis|stability)")


def sentences(text):
    """Split an abstract into sentences, keeping gene names with digits intact."""
    return re.split(r"(?<=[.;])\s+(?=[A-Z0-9])", text)


def e3_candidates(gene, papers, e3_symbols):
    """E3 symbols linked to the gene in an abstract, graded by how direct the statement is.

    'direct' = one sentence names the E3, the gene and a degradation verb in a plausible order.
    'sentence' = both names and a degradation verb share a sentence, order unclear.
    'abstract' = both names somewhere in the same abstract: weak, often unrelated.
    """
    gene_pattern = rf"\b{re.escape(gene)}\b"
    hits = {}
    for paper in papers:
        if not re.search(gene_pattern, paper["text"], re.I) or not DEGRADATION_WORDS.search(paper["text"]):
            continue
        found = set(re.findall(r"\b[A-Z][A-Z0-9-]{2,9}\b", paper["text"].upper())) & e3_symbols
        found.discard(gene.upper())
        for symbol in found:
            grade, where = "abstract", ""
            for sentence in sentences(paper["text"]):
                has_both = re.search(gene_pattern, sentence, re.I) and re.search(rf"\b{symbol}\b", sentence)
                if not has_both or not DEGRADATION_WORDS.search(sentence):
                    continue
                forward = re.search(rf"\b{symbol}\b.{{0,90}}{ACTS_ON}.{{0,60}}{gene_pattern}", sentence, re.I)
                backward = re.search(rf"{gene_pattern}.{{0,90}}{ACTS_ON}.{{0,40}}by.{{0,40}}\b{symbol}\b", sentence, re.I)
                grade, where = ("direct", sentence.strip()) if (forward or backward) else \
                    (grade if grade == "direct" else "sentence", where or sentence.strip())
                if grade == "direct":
                    break
            record = dict(paper, grade=grade, quote=where[:300])
            record.pop("text", None)
            hits.setdefault(symbol, []).append(record)
    order = {"direct": 0, "sentence": 1, "abstract": 2}
    for symbol in hits:
        hits[symbol].sort(key=lambda p: order[p["grade"]])
    return dict(sorted(hits.items(), key=lambda kv: (order[kv[1][0]["grade"]], -len(kv[1]))))


def main():
    data = pd.read_pickle(BASE / "scored.pkl")
    uniprot = pd.read_csv(BASE / "dl_uniprot/human.tsv", sep="\t")
    names = uniprot["Protein names"].fillna("")
    is_e3 = (uniprot["Keywords"].fillna("").str.contains("Ubl conjugation pathway")
             & names.str.contains(r"ligase|F-box|BTB|kelch|SOCS box|cullin|anaphase-promoting|"
                                  r"substrate recognition|DDB1- and CUL4", case=False))
    e3_symbols = {str(g).split(";")[0].upper() for g in uniprot.loc[is_e3, "Gene Names (primary)"].dropna()}
    e3_symbols |= {s for s in uniprot["Gene Names (primary)"].dropna().astype(str) if E3_FAMILY.match(s.upper())}
    e3_symbols -= {"TP53", "MYC", "EGFR"}
    print("E3 symbols recognised:", len(e3_symbols))

    unstable = data[~data["evidence"].isin(["", "Tables disagree"])]
    nuclear = unstable[unstable["nuclear"] != ""]
    granule = data[((data["pbody"] != "") | (data["sg"] != "") | data["hpa_bodies"])
                   & ((data["t1_pct"] <= 20) | (data["t2_pct"] <= 20))]
    wanted = pd.concat([nuclear, granule]).drop_duplicates("canonical")
    genes = sorted(set(wanted.loc[wanted["e3_names"] == "", "primary_gene"]))
    print("genes to screen:", len(genes))

    cache_path = BASE / "pubmed_raw.json"
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    missing = [g for g in genes if g not in cache]
    if missing:
        started = time.monotonic()
        with ThreadPoolExecutor(REQUESTS_PER_SECOND) as pool:
            for gene, (count, papers) in zip(missing, pool.map(abstracts_for, missing)):
                cache[gene] = {"count": count, "papers": papers}
        cache_path.write_text(json.dumps(cache), encoding="utf-8")
        print(f"fetched {len(missing)} genes in {time.monotonic() - started:.0f} s")
    results = {g: (cache[g]["count"], cache[g]["papers"]) for g in genes}

    report = {}
    for gene, (count, papers) in results.items():
        hits = e3_candidates(gene, papers, e3_symbols)
        report[gene] = {
            "pubmed_hits": count,
            "e3": {symbol: found[:3] for symbol, found in hits.items()},
            "papers": [{"pmid": p["pmid"], "year": p["year"], "title": p["title"]} for p in papers[:4]],
        }
    (BASE / "pubmed.json").write_text(json.dumps(report), encoding="utf-8")

    direct = {g: {s: p for s, p in r["e3"].items() if p[0]["grade"] == "direct"} for g, r in report.items()}
    direct = {g: v for g, v in direct.items() if v}
    print(f"\ncandidates with a DIRECT E3 statement in a PubMed abstract: {len(direct)} of {len(genes)}")
    for gene, found in sorted(direct.items()):
        for symbol, papers in found.items():
            print(f"  {gene:10s} <- {symbol:10s} PMID {papers[0]['pmid']} ({papers[0]['year']})")
            print(f"             \"{papers[0]['quote'][:190]}\"")
    print("\nno E3 found, and no papers at all:",
          ", ".join(g for g, r in sorted(report.items()) if not r["papers"]))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
