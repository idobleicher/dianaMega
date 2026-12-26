"""Write the nuclear / granule degradation-candidate workbook from scored.pkl."""
import json
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation import LAB_SUPPLIED, VERIFIED, c_degron, grade_of  # noqa: E402
from openpyxl.formatting.rule import CellIsRule
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

BASE = Path(sys.argv[1])
OUT = Path(sys.argv[2])
HALF_LIFE_CUTOFF_H = 6.0
TOP_PERCENTILE = 20.0
FONT = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="1F3864")
BAND_FILL = PatternFill("solid", fgColor="E8EDF5")
HOT_FILL = PatternFill("solid", fgColor="F8CBAD")
FLAG_FILL = PatternFill("solid", fgColor="FFF2CC")
THIN = Side("thin", color="BFBFBF")
E3_SELF = re.compile(r"ubiquitin-protein ligase|E3 ubiquitin|ubiquitin ligase|F-box|BTB/POZ|"
                     r"speckle-type POZ|kelch-like|ankyrin repeat and SOCS box|DDB1- and CUL4", re.I)


def tier(row):
    """Group the nuclear calls into the two tiers the sheets use."""
    if row["nuclear"].startswith("Nuclear only"):
        return "A. Nuclear only"
    if row["nuclear"].startswith("Conflict"):
        return "B. Nuclear-enriched, some cytoplasmic signal"
    return ""


def strip_self(row):
    """Drop self-ubiquitination pairs: a protein listed as its own E3 is not an answer to 'which E3?'."""
    others = [e3 for e3 in row["e3_names"].split(", ") if e3 and e3 != row["primary_gene"].upper()]
    return ", ".join(others)


def e3_status(row):
    """One phrase for whether the E3 that degrades this protein is known."""
    if row["e3_names"]:
        return "Known (curated database): " + row["e3_names"]
    if row["pubmed_e3"]:
        return "Known from PubMed, not yet in databases: " + row["pubmed_e3"]
    if row["lab_e3"]:
        return "Lab-reported, unpublished link: " + row["lab_e3"]
    if row["self_ub"]:
        return "Self-ubiquitination only (" + row["self_ub"] + "); no trans-acting E3 known"
    if row["ptm_note"]:
        return "No E3 in databases; UniProt records ubiquitination"
    if row["pubmed_weak"]:
        return "No E3 established; weak PubMed co-mentions only (see next columns)"
    if row["pubmed_hits"] and not pd.isna(row["pubmed_hits"]):
        return f"No E3 found; {int(row['pubmed_hits'])} paper(s) searched, none naming a ligase"
    return "No E3 known: no database entry and no PubMed paper on its degradation"


def write_sheet(book, title, frame, columns, notes, hot=None):
    """Write one formatted sheet: notes block, header row, then the rows."""
    sheet = book.create_sheet(title)
    row_at = 1
    for note in notes:
        cell = sheet.cell(row_at, 1, note)
        cell.font = Font(FONT, size=10, italic=not note.endswith(":"), bold=note.endswith(":"))
        row_at += 1
    row_at += 1
    header_row = row_at
    for index, (key, label, width, _) in enumerate(columns, start=1):
        cell = sheet.cell(header_row, index, label)
        cell.font = Font(FONT, size=10, bold=True, color="FFFFFF")
        cell.fill = HEAD_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        sheet.column_dimensions[get_column_letter(index)].width = width
    sheet.row_dimensions[header_row].height = 46

    for offset, (_, record) in enumerate(frame.iterrows()):
        excel_row = header_row + 1 + offset
        for index, (key, _, _, fmt) in enumerate(columns, start=1):
            value = record[key] if not callable(key) else key(record, excel_row)
            if isinstance(value, float) and not np.isfinite(value):
                value = None
            cell = sheet.cell(excel_row, index, value)
            cell.font = Font(FONT, size=10)
            cell.alignment = Alignment(wrap_text=fmt == "text", vertical="top")
            cell.border = Border(bottom=THIN)
            if fmt and fmt != "text":
                cell.number_format = fmt
            if offset % 2:
                cell.fill = BAND_FILL
    last = header_row + len(frame)
    sheet.freeze_panes = sheet.cell(header_row + 1, 4)
    sheet.auto_filter.ref = f"A{header_row}:{get_column_letter(len(columns))}{last}"
    if hot and len(frame):
        letter = get_column_letter([c[0] for c in columns].index(hot) + 1)
        sheet.conditional_formatting.add(
            f"{letter}{header_row + 1}:{letter}{last}",
            CellIsRule(operator="lessThanOrEqual", formula=["3"], fill=HOT_FILL))
    return sheet


def decay_block(offset):
    """Decay columns; the two half-life columns are Excel formulas over the ratios that precede them.

    offset is how many columns come before this block, so the formulas point at the right letters.
    """
    def letter(position):
        return get_column_letter(offset + position)

    def table1_half_life(_, row):
        slope = "+".join(f"{hours}*LN(MAX({letter(position)}{row},0.01))"
                         for position, hours in ((2, 5), (3, 10), (4, 15)))
        guard = f'COUNT({letter(2)}{row}:{letter(4)}{row})<3'
        return f'=IF({guard},"",IFERROR(LN(2)/-(({slope})/350),""))'

    def table2_half_life(_, row):
        return f'=IF({letter(6)}{row}="","",IFERROR(LN(2)*6/-LN(MAX({letter(6)}{row},0.01)),""))'

    return [
        ("t1_peptides", "T1 peptides", 9, "0"),
        ("t1_5h", "T1 5 h", 8, "0.00"),
        ("t1_10h", "T1 10 h", 8, "0.00"),
        ("t1_15h", "T1 15 h", 8, "0.00"),
        (table1_half_life, "T1 half-life (h)", 10, "0.0"),
        ("t2_6h", "T2 6 h", 8, "0.00"),
        (table2_half_life, "T2 half-life (h)", 10, "0.0"),
        ("t2_decay_fdr", "T2 decay FDR", 10, "0.0E+00"),
        ("t2_btz", "T2 +Btz 6 h", 9, "0.00"),
        ("t2_mln", "T2 +MLN7243 6 h", 10, "0.00"),
        ("best_halflife", "Shortest half-life (h)", 11, "0.0"),
        ("evidence", "Instability evidence", 24, "text"),
        ("route", "Degradation route (drug rescue)", 30, "text"),
    ]


def main():
    data = pd.read_pickle(BASE / "scored.pkl")
    screen = json.loads((BASE / "pubmed.json").read_text(encoding="utf-8"))
    sequences = pd.read_csv(BASE / "dl_uniprot/seq.tsv", sep="\t").set_index("Entry")["Sequence"]

    def pubmed_columns(gene):
        """Collapse one gene's PubMed screen into strong hits, weak hits and a citation string."""
        found = screen.get(gene)
        if not found:
            return pd.Series({"pubmed_hits": 0, "pubmed_e3": "", "pubmed_weak": "", "pubmed_refs": "",
                              "pubmed_quote": ""})
        strong, weak, refs, quote = [], [], [], ""
        for symbol, papers in found["e3"].items():
            grade, detail = grade_of(gene, symbol, papers)
            if grade in ("rejected", "negated"):
                continue
            citation = f"{symbol} (PMID {papers[0]['pmid']}, {papers[0]['year']})"
            if grade == "verified":
                strong.append(symbol)
                refs.append(citation + " - checked")
                quote = quote or detail
            elif grade == "direct":
                strong.append(symbol)
                refs.append(citation)
                quote = quote or detail
            else:
                weak.append(citation)
        return pd.Series({"pubmed_hits": found["pubmed_hits"], "pubmed_e3": ", ".join(dict.fromkeys(strong)),
                          "pubmed_weak": "; ".join(weak[:6]), "pubmed_refs": "; ".join(refs),
                          "pubmed_quote": quote})

    data = pd.concat([data, data["primary_gene"].apply(pubmed_columns)], axis=1)
    data["lab_e3"] = data["primary_gene"].map(lambda g: LAB_SUPPLIED.get(g, ("", ""))[0])
    data["lab_note"] = data["primary_gene"].map(lambda g: LAB_SUPPLIED.get(g, ("", ""))[1])
    degrons = data["canonical"].map(sequences).map(c_degron)
    data["c_degron"] = [d[0] for d in degrons]
    data["c_degron_e3"] = [d[1] for d in degrons]
    data["self_e3"] = np.where(
        data["Protein names"].fillna("").str.contains(E3_SELF)
        | data["Function [CC]"].fillna("").str.contains(r"substrate.{0,30}(?:receptor|recognition)", regex=True), "yes", "")
    data["self_ub"] = np.where(data.apply(lambda r: r["primary_gene"].upper() in r["e3_names"].split(", "), axis=1),
                               data["primary_gene"], "")
    data["e3_names"] = data.apply(strip_self, axis=1)
    data["tier"] = data.apply(tier, axis=1)
    data["e3_status"] = data.apply(e3_status, axis=1)
    data["unstable"] = ~data["evidence"].isin(["", "Tables disagree"])
    data["granule"] = np.where(
        (data["pbody"] != "") & (data["sg"] != ""), "P-body + stress granule",
        np.where(data["pbody"] != "", "P-body", np.where(data["sg"] != "", "Stress granule",
                 np.where(data["hpa_bodies"], "Cytoplasmic bodies (HPA imaging)", ""))))
    data["granule_evidence"] = data.apply(
        lambda r: " / ".join(f"{k}: {r[k]}" for k in ("pbody", "sg") if r[k])
        or ("HPA: cytoplasmic bodies" if r["hpa_bodies"] else ""), axis=1)
    data["top20"] = np.where((data["t1_pct"] <= TOP_PERCENTILE) | (data["t2_pct"] <= TOP_PERCENTILE), "yes", "")

    shared_head = [
        ("primary_gene", "Gene", 12, None),
        ("canonical", "UniProt", 11, None),
        ("Protein names", "Protein", 34, "text"),
    ]
    decay = decay_block(len(shared_head))
    e3_block = [
        ("e3_status", "Is the E3 known?", 40, "text"),
        ("e3_names", "Known E3 ligase(s)", 26, "text"),
        ("e3_refs", "E3 evidence (database, PMID)", 36, "text"),
        ("self_e3", "Protein is itself an E3 / adaptor", 12, None),
        ("self_ub", "Self-ubiquitination reported", 12, None),
        ("ptm_note", "UniProt ubiquitination note", 40, "text"),
        ("pubmed_e3", "E3 named in PubMed (not in databases)", 22, "text"),
        ("pubmed_refs", "PubMed evidence (PMID)", 32, "text"),
        ("pubmed_quote", "Sentence from that abstract", 52, "text"),
        ("lab_e3", "Lab-reported E3", 13, "text"),
        ("lab_note", "Provenance of the lab-reported E3", 44, "text"),
        ("c_degron", "C-degron motif", 30, "text"),
        ("c_degron_e3", "E3 that reads that C-degron", 24, "text"),
        ("pubmed_weak", "Weak co-mentions (judge yourself)", 40, "text"),
        ("pubmed_hits", "Papers searched", 9, "0"),
    ]
    location = [
        ("nuclear", "Nuclear call", 30, "text"),
        ("uniprot_loc", "UniProt subcellular location", 40, "text"),
        ("hpa_loc", "HPA imaging location", 30, "text"),
        ("Reliability", "HPA reliability", 11, None),
        ("go_outside", "Non-nuclear GO terms (should be empty)", 34, "text"),
    ]

    book = openpyxl.Workbook()
    book.remove(book.active)

    unstable = data[data["unstable"]].copy()
    tier_a = unstable[unstable["tier"] == "A. Nuclear only"].sort_values("best_halflife")
    tier_b = unstable[unstable["tier"].str.startswith("B.")].sort_values("best_halflife")
    granule = data[data["granule"] != ""].sort_values(["top20", "best_halflife"], ascending=[False, True])

    head = [
        "Nuclear degradation candidates: unstable proteins that live only in the nucleus",
        "Built from your two degradomics tables. Table 1 (T1) = Yi et al. Supplementary Table 1, WT untreated, "
        "fraction remaining at 5/10/15 h. Table 2 (T2) = AT-0-2B, fraction remaining at 6 h, with Bortezomib "
        "(proteasome) and MLN7243 (E1 / ubiquitin-activating enzyme) rescue.",
        f"Filter: half-life <= {HALF_LIFE_CUTOFF_H:.0f} h in either table (both replicates below 0.5 at 10 h in T1; "
        f"FDR < 0.05 in T2), and not contradicted by the other table when it was measured there.",
        "Localization: nuclear only in UniProt (first location block) and in Human Protein Atlas imaging, "
        "where each source has data. Half-life columns are live Excel formulas over the ratio columns.",
    ]
    write_sheet(book, "A. Nuclear only", tier_a, shared_head + decay + e3_block + location,
                head + ["", "Tier A: every annotated location is nuclear. These are the clean candidates."],
                hot="best_halflife")
    write_sheet(book, "B. Nuclear-enriched", tier_b, shared_head + decay + e3_block + location,
                head + ["", "Tier B: nuclear-only in one source but with cytoplasmic signal in the other. "
                            "Worth checking by fractionation before you commit to one."], hot="best_halflife")

    granule_columns = shared_head + [
        ("granule", "Granule compartment", 20, "text"),
        ("granule_evidence", "Granule evidence", 26, "text"),
        ("top20", f"Top {int(TOP_PERCENTILE)}% unstable", 10, None),
    ] + decay_block(len(shared_head) + 3) + e3_block + [("uniprot_loc", "UniProt subcellular location", 40, "text"),
                            ("hpa_loc", "HPA imaging location", 30, "text")]
    write_sheet(book, "C. P-body + stress granule", granule, granule_columns,
                head[:1] + [
                    "P-body and stress granule proteins found in your tables, most unstable first.",
                    "Membership: UniProt subcellular location and GO:0000932 (P-body) / GO:0010494 (stress granule); "
                    "'GO (curated)' means experimental evidence, 'GO (automatic)' is electronic only. "
                    "HPA 'Cytoplasmic bodies' imaging is listed separately as it is not granule-specific.",
                    f"'Top {int(TOP_PERCENTILE)}% unstable' marks proteins in the fastest-decaying fifth of either table; "
                    "the instability filter used for the nuclear sheets is in the 'Instability evidence' column.",
                ], hot="best_halflife")

    all_columns = shared_head + decay + [("tier", "Nuclear tier", 22, "text"), ("granule", "Granule", 18, "text")] \
        + e3_block[:4] + location[:4]
    write_sheet(book, "D. All unstable proteins", unstable.sort_values("best_halflife"), all_columns,
                head[:1] + ["Every protein passing the instability filter, whatever its localization "
                            f"({len(unstable)} proteins), so you can re-filter yourself."], hot="best_halflife")

    legend = book.create_sheet("E. Method and sources", 0)
    rows = [
        ("Nuclear degradation candidates - method", ""),
        ("", ""),
        ("Input table 1 (T1)", "Supplementary Table 1 (3) (1).xlsx, sheet 'Degradomics' (Yi et al. 2023): "
                              "9,361 proteins, WT / ATG7 KO / RB1CC1 KO, ratio to WT_UT, 5/10/15 h."),
        ("Input table 2 (T2)", "AT-0-2B - Degredomics.xlsx, sheet 'AT-0-2B (NormLL)': 8,176 proteins, "
                               "6 h chase, +Bortezomib, +MLN7243."),
        ("Rows matched", "By UniProt accession; isoform accessions were mapped to the reviewed canonical entry and "
                         "the entry with most peptides kept, giving 9,735 distinct proteins."),
        ("", ""),
        ("Instability filter", f"Half-life <= {HALF_LIFE_CUTOFF_H:.0f} h. T1: log-linear fit through the 0 h point over "
                               "the 5/10/15 h replicate means, and both 10 h replicates below 0.5. "
                               "T2: from the 6 h fraction, Welch t-test of 0 h vs 6 h replicates, BH FDR < 0.05."),
        ("Cross-check", "A protein flagged in one table must not sit outside the fastest-decaying quarter of the other "
                        "table when it was measured there; 7 such disagreements are excluded and named nowhere else."),
        ("Degradation route", "From T2 drug rescue: Bortezomib must raise the 6 h fraction by >= 0.15 (FDR < 0.05). "
                              "MLN7243 rescue as a fraction of Bortezomib rescue: < 0.25 = E1-independent "
                              "(candidate ubiquitin-independent), 0.25-0.6 = partly E1-dependent, "
                              "> 0.6 = E1/ubiquitin-dependent."),
        ("Positive control", "AKIRIN2, the known ubiquitin-independent nuclear proteasome substrate, scores as "
                             "'E1-independent' here; JUN, JUNB, WEE1, E2F3 and MYC score as ubiquitin-dependent "
                             "with their published E3s. That is the check that the route column behaves."),
        ("", ""),
        ("Localization", "UniProt reviewed human entries (first location block, isoform-specific blocks and Note= "
                         "text excluded) and Human Protein Atlas subcellular_location.tsv (Uncertain reliability "
                         "dropped; 'Mitotic chromosome' and 'Kinetochore' ignored as cell-cycle states)."),
        ("Granules", "UniProt location text plus GO:0000932 (P-body) and GO:0010494 (stress granule) annotations from "
                     "QuickGO, NOT-qualified annotations removed, curated and electronic evidence shown separately."),
        ("Known E3s", "UbiBrowser 2.0 manually curated literature set (H.sapiens rows) and SIGNOR human "
                      "ubiquitination records where the enzyme is a protein, complex or family. E2 enzymes are "
                      "excluded. Each hit carries its source database and PMID."),
        ("PubMed screen", "For every candidate with no database E3, PubMed (E-utilities) was searched for the gene "
                          "together with ubiquitin / ubiquitylation / degron / proteasome / cullin / CRL2 / CRL4 / "
                          "substrate receptor / degradation / protein stability / half-life / turnover vocabulary. "
                          "Up to 30 abstracts per gene were read and scanned for any of 609 human E3 ligase and "
                          "substrate-receptor symbols."),
        ("Grading", "'E3 named in PubMed' holds only pairs where one sentence names the ligase, the substrate and a "
                    "degradation verb. Every such sentence is quoted in the sheet so you can judge it. Sentences that "
                    "deny the link (HEY1/FBXO45) or run the other way (PUM2 degrades NEDD4 mRNA; NRIP1 drives PIAS1 "
                    "ubiquitination) were read and dropped, with the reason recorded in curation.py. Weaker "
                    "same-abstract co-mentions are kept in a separate column, unjudged."),
        ("Found this way", "SCAND1 <- KLHDC3 (PMID 43003308), SOX12 <- TRAF7 (40623321), MORF4L1 <- FBXO16 (42343215), "
                           "RBPMS <- SH3RF2 (38195842), MRFAP1 <- FBXW8 (29228602), KCTD13 <- KCTD10 (38489388). "
                           "RBM23 <- DCAF15 is drug-induced (aryl-sulfonamide neo-substrate), not a native pair."),
        ("C-degron", "C-terminal degron classes from Koren et al. Cell 2018 (PMID 29779948), Rusnac et al. 2018 "
                     "(30146315), Zhao et al. PNAS 2023 (37844242, the R-x-x-G / APPBP2 rule) and PMID 43003308. "
                     "A motif is a hypothesis about which E3 could read the tail, not evidence of degradation."),
        ("Lab-reported", "TSPYL1 <- APPBP2 is recorded as reported by the lab, with its provenance in the sheet. "
                         "PubMed has no abstract linking TSPYL1 to APPBP2; the characterised CRL2-APPBP2 substrate "
                         "is TSPYL2 (PMID 38170390). TSPYL1 does carry an R-x-x-G at positions -8 to -5."),
        ("", ""),
        ("Sources", "UniProt (release downloaded 2026-12-26) https://rest.uniprot.org | "
                    "Human Protein Atlas https://www.proteinatlas.org/download/tsv/subcellular_location.tsv.zip | "
                    "QuickGO https://www.ebi.ac.uk/QuickGO | "
                    "UbiBrowser 2.0 http://ubibrowser.bio-it.cn | SIGNOR https://signor.uniroma2.it | "
                    "Europe PMC https://www.ebi.ac.uk/europepmc"),
        ("Caveat", "Both tables measure whole-cell lysate turnover, so a short half-life plus nuclear annotation is a "
                   "candidate, not proof of nuclear degradation. Confirm by nuclear fractionation and by testing "
                   "proteasome dependence in the nucleus."),
        ("Built", "26 December 2026, from the two files as supplied."),
    ]
    legend.column_dimensions["A"].width = 22
    legend.column_dimensions["B"].width = 118
    for index, (label, text) in enumerate(rows, start=1):
        first = legend.cell(index, 1, label)
        first.font = Font(FONT, size=11 if index > 1 else 14, bold=True)
        first.alignment = Alignment(vertical="top")
        second = legend.cell(index, 2, text)
        second.font = Font(FONT, size=10)
        second.alignment = Alignment(wrap_text=True, vertical="top")
        if text:
            legend.row_dimensions[index].height = max(14, 12 * (len(text) // 105 + 1))
    for sheet in book:
        sheet.sheet_view.showGridLines = False
    book.save(OUT)
    print("wrote", OUT, "tiers", len(tier_a), len(tier_b), "granule", len(granule), "unstable", len(unstable))
    print(tier_a.groupby("e3_status").size().sort_values(ascending=False).head(8).to_string())


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
