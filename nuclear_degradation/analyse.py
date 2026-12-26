"""Score protein instability in both degradomics tables and annotate localization and known E3s."""
import csv
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(sys.argv[1])
HALF_LIFE_CUTOFF_H = 6.0
OTHER_TABLE_MAX_PERCENTILE = 25.0
MIN_RESCUE = 0.15
FDR_MAX = 0.05
NUCLEAR_WORDS = re.compile(r"nucle(us|olus|oplasm|ar)|chromosome|cajal|pml body|telomere|centromere", re.I)
HPA_NUCLEAR = {
    "Nuclear bodies", "Nuclear membrane", "Nuclear speckles", "Nucleoli",
    "Nucleoli fibrillar center", "Nucleoli rim", "Nucleoplasm",
}
HPA_NEUTRAL = {"Mitotic chromosome", "Kinetochore"}
OUTSIDE_WORDS = re.compile(r"cyto(plasm|sol)|membrane|mitochond|golgi|reticulum|extracell|vesicle|centrosome", re.I)
E3_IN_PTM = re.compile(r"ubiquitinat|ubiquitylat|degrad", re.I)


def bh_fdr(p_values):
    """Return Benjamini-Hochberg adjusted p-values, keeping NaN where the test failed."""
    p = np.asarray(p_values, float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    out[ok] = stats.false_discovery_control(p[ok])
    return out


def half_life(slope):
    """Convert a ln(fraction)/hour slope to a half-life in hours (inf when not decaying)."""
    return np.where(slope < 0, np.log(2) / -np.where(slope < 0, slope, -1), np.inf)


def score_table1(df):
    """Yi et al. table: WT untreated 0/5/10/15 h, log-linear fit forced through 0 h."""
    cols = [f"WT_UT{t}h{r}_ratio" for t in (5, 10, 15) for r in (1, 2)]
    values = df[cols].apply(pd.to_numeric, errors="coerce")
    out = pd.DataFrame({"acc": df["UniProt ID"], "gene": df["Gene Symbol"], "desc": df["Description"]})
    out["t1_peptides"] = df["WT Quant Peptides"]
    for t in (5, 10, 15):
        out[f"t1_{t}h"] = values[[f"WT_UT{t}h1_ratio", f"WT_UT{t}h2_ratio"]].mean(axis=1)
    # Same fit the workbook performs: ln of the replicate-mean ratio, regressed through the 0 h point.
    means = out[[f"t1_{t}h" for t in (5, 10, 15)]].clip(lower=0.01).to_numpy()
    hours = np.array([5, 10, 15], float)
    slope = (np.log(means) * hours).sum(axis=1) / (hours ** 2).sum()
    out["t1_halflife"] = np.where(np.isnan(slope), np.nan, half_life(slope))
    out["t1_reps_agree"] = (values[["WT_UT10h1_ratio", "WT_UT10h2_ratio"]] < 0.5).all(axis=1)
    for ko in ("ATG7", "RB1CC1"):
        ko_values = df[[f"{ko}_UT10h1_ratio", f"{ko}_UT10h2_ratio"]].apply(pd.to_numeric, errors="coerce")
        out[f"t1_{ko}_10h"] = ko_values.mean(axis=1)
    out["t1_pct"] = out["t1_10h"].rank(pct=True) * 100
    return out


def score_table2(df):
    """AT-0-2B table: 0 h vs 6 h chase, with Bortezomib and MLN7243 (E1 inhibitor) rescue."""
    def ratios(prefix):
        return df[[c for c in df if str(c).startswith(prefix) and str(c).endswith("Ratio_0h")]]

    zero, six, btz, mln = (ratios(p) for p in ("UT_0h", "UT_6h", "Btz_6h", "MLN7243_6h"))
    out = pd.DataFrame({"acc": df["UniProtID"], "gene": df["Gene Symbol"], "desc": df["Description"]})
    out["t2_peptides"] = df["Number of peptides"]
    out["t2_cluster"] = df["Cluster A"].astype(str)
    out["t2_6h"], out["t2_btz"], out["t2_mln"] = six.mean(axis=1), btz.mean(axis=1), mln.mean(axis=1)
    out["t2_halflife"] = half_life(np.log(out["t2_6h"].clip(lower=0.01)) / 6)
    out["t2_decay_fdr"] = bh_fdr(stats.ttest_ind(zero, six, axis=1, equal_var=False).pvalue)
    out["t2_btz_fdr"] = bh_fdr(stats.ttest_ind(btz, six, axis=1, equal_var=False).pvalue)
    out["t2_mln_fdr"] = bh_fdr(stats.ttest_ind(mln, six, axis=1, equal_var=False).pvalue)
    out["t2_pct"] = out["t2_6h"].rank(pct=True) * 100
    return out


def degradation_route(row):
    """Classify the route from table 2 drug rescue."""
    if pd.isna(row["t2_6h"]):
        return "No drug data (not in table 2)"
    btz_gain, mln_gain = row["t2_btz"] - row["t2_6h"], row["t2_mln"] - row["t2_6h"]
    if row["t2_btz_fdr"] >= FDR_MAX or btz_gain < MIN_RESCUE:
        return "Not rescued by Bortezomib"
    fraction = mln_gain / btz_gain
    if fraction < 0.25:
        return "Proteasome, E1-independent (candidate ubiquitin-independent)"
    if fraction < 0.6:
        return "Proteasome, partly E1-dependent"
    return "Proteasome, E1/ubiquitin-dependent"


def uniprot_locations(text):
    """Return the location phrases of the first (canonical) UniProt location block."""
    if not isinstance(text, str):
        return []
    text = re.split(r"\bNote=", text.replace("SUBCELLULAR LOCATION:", " "))[0]
    text = re.sub(r"\{[^}]*\}|\[[^\]]*\]:", " ", text)
    return [part.strip(" ;,") for part in re.split(r"\.\s", text + " ") if part.strip(" .;,")]


def uniprot_scope(text):
    """'only' / 'mixed' / 'none' nuclear localization, or '' when UniProt has no data."""
    parts = uniprot_locations(text)
    if not parts:
        return ""
    nuclear = [bool(NUCLEAR_WORDS.search(p)) and "perinuclear" not in p.lower() for p in parts]
    return "only" if all(nuclear) else "mixed" if any(nuclear) else "none"


def hpa_scope(row):
    """Same scopes as uniprot_scope, from reliable Human Protein Atlas imaging."""
    if row["Reliability"] == "Uncertain":
        return ""
    places = {p for c in ("Main location", "Additional location") for p in str(row[c]).split(";") if p != "nan"}
    places -= HPA_NEUTRAL
    if not places:
        return ""
    inside = places & HPA_NUCLEAR
    return "only" if inside == places else "mixed" if inside else "none"


def nuclear_call(row):
    """Combine UniProt and HPA into one nuclear-only verdict."""
    scopes = (row["uniprot_scope"], row["hpa_scope"])
    if scopes == ("only", "only"):
        return "Nuclear only: UniProt + HPA agree"
    if scopes == ("only", ""):
        return "Nuclear only: UniProt (no reliable HPA image)"
    if scopes == ("", "only"):
        return "Nuclear only: HPA (no UniProt location)"
    if "only" in scopes:
        return "Conflict: nuclear-only in one source, wider in the other"
    return ""


def load_e3(base):
    """Collect human E3 -> substrate pairs from UbiBrowser (literature set) and SIGNOR."""
    known = defaultdict(lambda: defaultdict(set))
    with gzip.open(base / "dl_ubi/lit.gz", "rt", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row["species"] == "H.sapiens":
                known[row["SwissProt AC (Substrate)"]][row["Gene Symbol (E3)"].upper()].add(
                    ("UbiBrowser", row["SOURCEID"]))
    with open(base / "dl_ubi/signor.tsv", encoding="utf-8", errors="replace") as handle:
        for row in csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            is_ub = row[9] in ("ubiquitination", "polyubiquitination", "monoubiquitination")
            is_enzyme = row[1] in ("protein", "complex", "proteinfamily") and not row[0].upper().startswith(("UBE2", "UB:"))
            if is_ub and is_enzyme and row[12] in ("9606", "-1", ""):
                known[row[6]][row[0].upper()].add(("SIGNOR", row[21]))
    return known


def ptm_sentences(text):
    """UniProt PTM sentences that mention ubiquitination or degradation."""
    if not isinstance(text, str):
        return ""
    text = re.sub(r"\{[^}]*\}", "", text.replace("PTM: ", ""))
    return " ".join(s.strip() for s in re.split(r"(?<=\.)\s+", text) if E3_IN_PTM.search(s))[:600]


def main():
    t1, t2 = score_table1(pd.read_pickle(BASE / "A.pkl")), score_table2(pd.read_pickle(BASE / "B.pkl"))
    uni = pd.read_csv(BASE / "dl_uniprot/human.tsv", sep="\t")
    primary = {str(g).split(";")[0]: a for a, g in zip(uni["Entry"], uni["Gene Names (primary)"])}
    reviewed = set(uni["Entry"])
    for table in (t1, t2):
        table["canonical"] = [a if a in reviewed else primary.get(g, a) for a, g in zip(table["acc"], table["gene"])]
        table["is_canonical"] = table["acc"].isin(reviewed)
    # One row per gene product: prefer the reviewed entry, then the one with most peptides.
    t1 = t1.sort_values(["is_canonical", "t1_peptides"], ascending=False).drop_duplicates("canonical")
    t2 = t2.sort_values(["is_canonical", "t2_peptides"], ascending=False).drop_duplicates("canonical")
    data = t1.merge(t2, on="canonical", how="outer", suffixes=("", "_2"))
    for col in ("gene", "desc"):
        data[col] = data[col].fillna(data[col + "_2"])

    hit1 = (data["t1_halflife"] <= HALF_LIFE_CUTOFF_H) & data["t1_reps_agree"]
    hit2 = (data["t2_halflife"] <= HALF_LIFE_CUTOFF_H) & (data["t2_decay_fdr"] < FDR_MAX)
    ok1 = data["t1_pct"].isna() | (data["t1_pct"] <= OTHER_TABLE_MAX_PERCENTILE)
    ok2 = data["t2_pct"].isna() | (data["t2_pct"] <= OTHER_TABLE_MAX_PERCENTILE)
    data["evidence"] = np.select(
        [hit1 & hit2, hit1 & data["t2_pct"].isna(), hit2 & data["t1_pct"].isna(),
         hit1 & ok2, hit2 & ok1, hit1 | hit2],
        ["Both tables", "Table 1 only (not measured in table 2)", "Table 2 only (not measured in table 1)",
         "Table 1, supported by table 2", "Table 2, supported by table 1", "Tables disagree"], "")
    data["best_halflife"] = data[["t1_halflife", "t2_halflife"]].min(axis=1)
    data["route"] = data.apply(degradation_route, axis=1)

    data = data.merge(uni.rename(columns={"Entry": "canonical"}), on="canonical", how="left")
    hpa = pd.read_csv(BASE / "dl_hpa/subcellular_location.tsv", sep="\t").drop_duplicates("Gene name")
    data["primary_gene"] = data["Gene Names (primary)"].fillna(data["gene"]).str.split(";").str[0]
    data = data.merge(hpa, left_on="primary_gene", right_on="Gene name", how="left")
    data["uniprot_loc"] = data["Subcellular location [CC]"].map(lambda t: "; ".join(uniprot_locations(t)))
    data["hpa_loc"] = data[["Main location", "Additional location"]].apply(
        lambda r: "; ".join(str(v).replace(";", "; ") for v in r if isinstance(v, str)), axis=1)
    data["uniprot_scope"] = data["Subcellular location [CC]"].map(uniprot_scope)
    data["hpa_scope"] = data.apply(hpa_scope, axis=1)
    data["nuclear"] = data.apply(nuclear_call, axis=1)

    go = pd.read_csv(BASE / "dl_uniprot/goa_pbsg.tsv", sep="\t")
    go = go[~go["QUALIFIER"].str.startswith("NOT")]
    for label, term, word in (("pbody", "GO:0000932", "P-body"), ("sg", "GO:0010494", "Stress granule")):
        rows = go[go["GO TERM"] == term]
        manual = set(rows[rows["GO EVIDENCE CODE"] != "IEA"]["GENE PRODUCT ID"])
        automatic = set(rows["GENE PRODUCT ID"]) - manual
        in_uniprot = data["Subcellular location [CC]"].fillna("").str.contains(word, case=False)
        data[label] = np.select(
            [in_uniprot & data["canonical"].isin(manual), in_uniprot, data["canonical"].isin(manual),
             data["canonical"].isin(automatic)],
            ["UniProt + GO", "UniProt", "GO (curated)", "GO (automatic)"], "")
    data["hpa_bodies"] = data["hpa_loc"].str.contains("Cytoplasmic bodies") & (data["Reliability"] != "Uncertain")

    data["go_outside"] = data["Gene Ontology (cellular component)"].fillna("").map(lambda t: "; ".join(
        re.sub(r"\s*\[GO:\d+\]", "", x).strip() for x in t.split(";") if OUTSIDE_WORDS.search(x)))
    known = load_e3(BASE)
    data["e3_names"] = data["canonical"].map(lambda a: ", ".join(sorted(known[a])) if a in known else "")
    data["e3_refs"] = data["canonical"].map(lambda a: "; ".join(
        f"{e3}: " + ", ".join(sorted({f'{src} PMID {pmid}' for src, pmid in refs})[:3])
        for e3, refs in sorted(known[a].items())) if a in known else "")
    data["ptm_note"] = data["Post-translational modification"].map(ptm_sentences)
    data.to_pickle(BASE / "scored.pkl")

    print("total proteins", len(data)); print(data["evidence"].value_counts().to_string())
    unstable = data[~data["evidence"].isin(["", "Tables disagree"])]
    print("\nnuclear calls\n", unstable["nuclear"].value_counts().to_string())
    nuclear = unstable[unstable["nuclear"].str.startswith("Nuclear only")]
    print("\nroute\n", nuclear["route"].value_counts().to_string())
    print("\nE3 in database", (nuclear["e3_names"] != "").sum(), "none", (nuclear["e3_names"] == "").sum(),
          "none in DB but UniProt note", ((nuclear["e3_names"] == "") & (nuclear["ptm_note"] != "")).sum())
    shown = ["primary_gene", "t1_10h", "t2_6h", "t2_btz", "t2_mln", "best_halflife", "evidence", "route", "e3_names"]
    granule = data[(data["pbody"] != "") | (data["sg"] != "") | data["hpa_bodies"]]
    print("\ngranule proteins measured", len(granule), "unstable", (~granule["evidence"].isin(["", "Tables disagree"])).sum())
    print(granule.sort_values("best_halflife").head(45)[shown[:7] + ["pbody", "sg", "hpa_bodies", "e3_names"]].round(2).to_string())
    print(nuclear.sort_values("best_halflife")[shown].round(2).to_string())


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 260)
    pd.set_option("display.max_colwidth", 48)
    main()
