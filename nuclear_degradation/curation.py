"""Hand-checked calls on the PubMed screen, plus C-degron motif annotation.

Every entry in VERIFIED and REJECTED was decided by reading the quoted sentence from the abstract
named; they are not automatic. REJECTED records why a sentence-level match is not an E3 assignment.
"""
import re

# gene -> (E3, PMID, note). Read and confirmed from the abstract sentence.
VERIFIED = {
    "SCAND1": ("KLHDC3", "43003308", "CRL2-KLHDC3 degrades SCAND1; Hsp90-regulated (2026). Not yet in UbiBrowser/SIGNOR."),
    "SOX12": ("TRAF7", "40623321", "TRAF7 ubiquitinates SOX12 for degradation in ESCC (2025)."),
    "MORF4L1": ("FBXO16", "42343215", "FBXO16 mediates ubiquitination and degradation of MORF4L1 (2026)."),
    "RBPMS": ("SH3RF2", "38195842", "SH3RF2 drives K48-linked ubiquitination of RBPMS (2024)."),
    "MRFAP1": ("FBXW8", "29228602", "FBXW8-dependent degradation of MRFAP1 in anaphase (2017)."),
    "KCTD13": ("KCTD10", "38489388", "KCTD10 destabilises KCTD13 (2024); both are CUL3 adaptors."),
    "RBM23": ("DCAF15", "31686031", "Degraded via CRL4-DCAF15 only when an aryl-sulfonamide is present "
                                    "(neo-substrate, not a native E3 pair)."),
    "APPBP2": ("KLHDC3", "43003308", "APPBP2 itself turns over; named alongside KLHDC3 in the SCAND1 study."),
}

# (gene, E3) -> why the sentence-level match is not an assignment.
REJECTED = {
    ("HEY1", "FBXO45"): "The sentence is negative: 'no evidence for FBXO45-dependent ubiquitination of Hey1'.",
    ("PUM2", "NEDD4"): "PUM2 degrades NEDD4 mRNA; PUM2 is not the substrate.",
    ("PUM2", "NEDD4L"): "NEDD4L is downstream of PUM2, not its ligase.",
    ("NRIP1", "UBE2I"): "NRIP1 promotes PIAS1 ubiquitination by UBE2I; NRIP1 is not the substrate.",
    ("CTSH", "CDC27"): "Both appear in a transcript list; no mechanistic link.",
    ("MSX1", "PIAS1"): "PIAS1 negatively regulates MSX1 ubiquitination, i.e. it protects MSX1.",
    ("KCTD13", "CUL3"): "CUL3 acts on AR with KCTD13 as adaptor; KCTD13 is the adaptor, not the substrate.",
    ("KCTD13", "STUB1"): "STUB1 acts on AR, not on KCTD13.",
    ("SLU7", "UHRF1"): "SLU7 preserves DNMT1 stability; UHRF1 is not its ligase.",
    ("RERE", "UHRF1"): "From a circRNA/mRNA-decay study, not protein ubiquitination of RERE.",
    ("PMS2", "BRCA1"): "Co-mentioned as cancer-predisposition genes.",
    ("PMS2", "BARD1"): "Co-mentioned as cancer-predisposition genes.",
    ("PMS2", "RNF43"): "Co-mentioned in Lynch-syndrome genetics.",
    ("TBX3", "CRBN"): "From a BRD4-degrader study; TBX3 is a downstream transcriptional target.",
    ("TBX3", "WDR86"): "Co-mentioned in an epigenome-wide association study.",
    ("RBAK", "MDM2"): "Co-mentioned in a transcriptome-wide association study.",
    ("RBAK", "BRCA1"): "Co-mentioned in a transcriptome-wide association study.",
    ("ZNF623", "MDM2"): "Co-mentioned in a bioinformatics screen.",
    ("ZNF623", "ASB9"): "Co-mentioned in a bioinformatics screen.",
    ("PTMA", "MDM2"): "Co-mentioned; the paper is about SHMT2.",
    ("PPARD", "MYLIP"): "Genetic-polymorphism paper, no degradation link.",
}

# E3s the lab reported from their own reading. Provenance is recorded, not asserted as published.
LAB_SUPPLIED = {
    "TSPYL1": ("APPBP2", "Reported by the lab (26 Dec 2026). No PubMed abstract links TSPYL1 to APPBP2: "
                         "the characterised CRL2-APPBP2 substrate is TSPYL2 (PMID 38170390), and both genes are "
                         "text-mined from the C-degron screen PMID 29779948, whose full text is not open access. "
                         "TSPYL1 does carry an R-x-x-G at positions -8 to -5, the APPBP2 degron class."),
}

NEGATION = re.compile(r"\b(no evidence|independent of|fails? to|did not|does not|is not|was not|"
                      r"not required|rather than)\b", re.I)

# C-degron classes with the E3 that reads them. Sources: Koren et al. Cell 2018 (PMID 29779948);
# Rusnac et al. Mol Cell 2018 (PMID 30146315); Zhao et al. PNAS 2023 (PMID 37844242, APPBP2 R-x-x-G);
# Yan et al. 2026 (PMID 43003308, KLHDC3).
C_DEGRON_RULES = [
    (re.compile(r"GG$"), "-GG (Gly/C-degron)", "KLHDC2 (also KLHDC3)"),
    (re.compile(r"RG$"), "-RG (Gly/C-degron)", "KLHDC3"),
    (re.compile(r"R$"), "-R (Arg/C-degron)", "FEM1A / FEM1B / FEM1C"),
    (re.compile(r"EE$"), "-EE (Glu/C-degron)", "TRPC4AP"),
    (re.compile(r"A$"), "-A (Ala/C-degron)", "CRL2 (receptor not settled)"),
]


def c_degron(sequence):
    """Name the C-degron class of a sequence, if its last residues match a published one."""
    if not isinstance(sequence, str) or len(sequence) < 10:
        return "", ""
    tail = sequence[-12:]
    calls = []
    for pattern, label, ligase in C_DEGRON_RULES:
        if pattern.search(tail):
            calls.append((label, ligase))
    match = re.search(r"R..G", tail)
    if match:
        from_end = len(tail) - match.end()
        where = "at the C-terminus" if from_end == 0 else f"ending {from_end} residue(s) inside the C-terminus"
        calls.append((f"R-x-x-G {where}", "CRL2-APPBP2 (KLHDC3 reads the same class)"))
    if not calls:
        return "", ""
    return " | ".join(label for label, _ in calls), " | ".join(ligase for _, ligase in calls)


def grade_of(gene, symbol, papers):
    """Final grade for one gene/E3 pair after hand checking and negation screening."""
    if (gene, symbol) in REJECTED:
        return "rejected", REJECTED[(gene, symbol)]
    top = papers[0]
    if gene in VERIFIED and VERIFIED[gene][0] == symbol:
        return "verified", VERIFIED[gene][2]
    if top["grade"] == "direct" and NEGATION.search(top.get("quote", "")):
        return "negated", "The matching sentence states the opposite or denies the link."
    return top["grade"], top.get("quote", "")
