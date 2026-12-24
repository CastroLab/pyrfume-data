#!/usr/bin/env python
"""Processing workflow for fryer_2024.

Fryer E et al. (2024) "A high-throughput behavioral screening platform for measuring chemotaxis
by C. elegans", PLOS Biology 22(6): e3002672, doi:10.1371/journal.pbio.3002672 (PMC11210793).

Regenerates every [processed] file in manifest.toml from the [raw] article supplements:
  S1 Table (pbio.3002672.s003.pdf)  screening library: CAS, name, vendor, catalogue no., "(p)" flag
  S2 Table (pbio.3002672.s004.pdf)  N2 mean difference vs DMSO:DMSO and DMSO:water references
  S3 Table (pbio.3002672.s005.pdf)  mutant mean difference vs DMSO:DMSO
  S4 Table (pbio.3002672.s006.pdf)  genotype delta-delta
  S2 Data  (pbio.3002672.s008.xlsx) per-assay summary of the N2 screen (Fig 3)
  S4 Data  (pbio.3002672.s010.xlsx) per-worm positions per strain and compound (Figs 5-7)
The Stanford Digital Repository deposit of the same study (CC BY-NC) is deliberately NOT used.

Deterministic; runs offline: molecules.csv is built from cids_cache.json alone (STANDARDS §5, §10).
PDF text is read with pdfplumber (pure Python, deterministic); the parsed rows are checked
against the row counts stated in the article and cross-checked against the xlsx data.
"""
import json
import re
from pathlib import Path

import pandas as pd
import pdfplumber

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

S1_PDF = HERE / "pbio.3002672.s003.pdf"
S2_PDF = HERE / "pbio.3002672.s004.pdf"
S3_PDF = HERE / "pbio.3002672.s005.pdf"
S4_PDF = HERE / "pbio.3002672.s006.pdf"
S2_DATA = HERE / "pbio.3002672.s008.xlsx"
S4_DATA = HERE / "pbio.3002672.s010.xlsx"

STRAINS = ["N2", "PR678", "CX10", "GN1077"]

# Reference set (article, Methods "Chemical gradient setup" and Results): attractants isoamyl
# alcohol and diacetyl diluted 1:1,000 in DMSO; repellent 2-nonanone diluted 1:10; 1-octanol and
# DMSO added neat. Water is the second null condition (DMSO:water); its preparation is not stated.
# All other library compounds: 20 mM in DMSO. 3.5 uL of each compound was dispensed per arena.
REFERENCES = {
    "isoamyl alcohol": ("reference_attractant", 1000, "dmso"),
    "diacetyl": ("reference_attractant", 1000, "dmso"),
    "2-nonanone": ("reference_repellent", 10, "dmso"),
    "1-octanol": ("reference_repellent", 1, None),
    "dmso": ("null_reference", 1, None),
    "water": ("null_reference", None, None),
}

# Spelling variants between the supplements that refer to the same S1 Table entry.
ALIASES = {
    "4-methoxybenzaldehyde": "p-anisaldehyde",  # S2/S3 Tables, S2/S4 Data; S1 Table: p-anisaldehyde, CAS 123-11-5
    "huperzinea": "(-)-huperzine a",            # S4 Data N2 sheet column header
    "h2o": "water",                             # S2 Table reference column and S2/S4 Data
}


def fix_mojibake(s):
    """S2/S4 Data headers contain UTF-8 read as Latin-1 ('Î±' for 'α'); undo that."""
    try:
        return s.encode("latin-1").decode("utf-8")
    except (UnicodeEncodeError, UnicodeDecodeError):
        return s


def key(name):
    """Normalised compound key used only to join the supplements to S1 Table rows."""
    s = fix_mojibake(str(name)).strip()
    s = s.lstrip("*^†")                      # S2 Table footnote markers (nominally identical pairs)
    s = re.sub(r"\s*\(p\)\s*$", "", s)       # "(p)" = visible precipitate flag
    s = s.replace("α", "alpha-").replace("β", "beta-").replace("--", "-")
    s = re.sub(r"\s+", " ", s).lower()
    return ALIASES.get(s, s)


def pdf_lines(path):
    with pdfplumber.open(path) as pdf:
        return [ln.strip() for page in pdf.pages for ln in (page.extract_text() or "").split("\n")
                if ln.strip()]


def cas_check_ok(cas):
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    return sum((i + 1) * int(d) for i, d in enumerate(reversed(body))) % 10 == check


def normalise_cas(raw):
    """S1 Table prints some CAS numbers zero-padded ('0431-03-08' for diacetyl 431-03-8,
    '508-02-01' for oleanolic acid 508-02-1). Strip the padding; verify the check digit."""
    a, b, c = raw.split("-")
    cas = f"{int(a)}-{int(b):02d}-{int(c)}"
    assert cas_check_ok(cas), f"CAS check digit fails: {raw} -> {cas}"
    return cas


CAS_RE = re.compile(r"^(\d{2,7}-\d{2}-\d{1,2})\s+(.*)$")
S1_TAIL = re.compile(r"^(?P<name>.*?)(?P<p>\s+\(p\))?\s+(?P<vendor>\S+)\s+(?P<cat>\S+)$")


def parse_s1():
    lines = pdf_lines(S1_PDF)
    lines = [ln for ln in lines if ln != "S1 Table" and not ln.startswith("CAS ID")]
    rows, i = [], 0
    while i < len(lines):
        ln = lines[i]
        m = CAS_RE.match(ln)
        prefix = ""
        if not m and i + 1 < len(lines):
            m2 = CAS_RE.match(lines[i + 1])
            if m2 and m2.group(2).startswith("("):
                # Compound name wrapped over two lines in the PDF:
                # "5-Aminolevulinic acid" / "5451-09-2 (hydrochloride) MCE HY-W000450"
                prefix, m, i = ln + " ", m2, i + 1
        if m:
            cas_raw, rest = m.group(1), prefix + m.group(2)
        else:
            cas_raw, rest = None, ln  # Water has no CAS ("Water NA NA")
        t = S1_TAIL.match(rest)
        assert t, f"unparsed S1 line: {ln!r}"
        rows.append({
            "name": t["name"].strip(),
            "CAS": normalise_cas(cas_raw) if cas_raw else None,
            "CAS_as_printed": cas_raw,
            "vendor": None if t["vendor"] == "NA" else t["vendor"],
            "catalog_number": None if t["cat"] == "NA" else t["cat"],
            "precipitate_in_assay": bool(t["p"]),
        })
        i += 1
    s1 = pd.DataFrame(rows)
    # Article: 96 conditions (90 library compounds + 6 reference conditions); 17 with "(p)".
    assert len(s1) == 96, len(s1)
    assert s1["precipitate_in_assay"].sum() == 17
    assert s1["name"].map(key).is_unique
    return s1


NUM = r"(-?\d+(?:\.\d+)?(?:E[+-]?\d+)?)"


def parse_s2():
    pat = re.compile(rf"^(?P<name>.+?)\s+(?P<ref>DMSO|H2O)\s+(?P<n>\d+)\s+{NUM}\s+{NUM}\s+{NUM}\s+{NUM}\s+{NUM}$")
    rows = []
    for ln in pdf_lines(S2_PDF):
        if ln.startswith("Test_compound"):
            continue
        m = pat.match(ln)
        assert m, f"unparsed S2 line: {ln!r}"
        g = m.groups()
        rows.append(dict(raw_name=g[0], reference=g[1], n=int(g[2]), md=float(g[3]), lo=float(g[4]),
                         hi=float(g[5]), p=float(g[6]), bh=float(g[7])))
    s2 = pd.DataFrame(rows)
    # 95 conditions vs DMSO:DMSO (94 compounds + water) and 94 compounds vs DMSO:water.
    assert (s2["reference"] == "DMSO").sum() == 95 and (s2["reference"] == "H2O").sum() == 94
    return s2


def parse_s3():
    pat = re.compile(rf"^(?P<name>.+?)\s+DMSO\s+(?P<n>\d+)\s+{NUM}\s+{NUM}\s+{NUM}\s+(?P<s>PR678|CX10|GN1077)$")
    rows = []
    for ln in pdf_lines(S3_PDF):
        if ln.startswith("Test compound"):
            continue
        m = pat.match(ln)
        assert m, f"unparsed S3 line: {ln!r}"
        g = m.groups()
        rows.append(dict(raw_name=g[0], reference="DMSO", n=int(g[1]), md=float(g[2]), lo=float(g[3]),
                         hi=float(g[4]), strain=g[5]))
    s3 = pd.DataFrame(rows)
    assert len(s3) == 3 * 42  # 41 chemoactive compounds + water, x 3 mutant strains
    return s3


def parse_s4():
    strain = "|".join(STRAINS)
    pat = re.compile(rf"^(?P<name>.+?)\s+{NUM}\s+{NUM}\s+{NUM}\s+({strain})\s+({strain})$")
    rows = []
    for ln in pdf_lines(S4_PDF):
        if ln.startswith("Test compound"):
            continue
        m = pat.match(ln)
        assert m, f"unparsed S4 line: {ln!r}"
        g = m.groups()
        # Column order in S4 Table is CI_5, CI_95, Delta-delta, Strain 1, Strain 2.
        rows.append(dict(raw_name=g[0], lo=float(g[1]), hi=float(g[2]), dd=float(g[3]), s1=g[4], s2=g[5]))
    s4 = pd.DataFrame(rows)
    assert len(s4) == 6 * 42  # 6 strain pairs x 42 conditions
    return s4


def worm_positions():
    """S4 Data: one sheet per strain, one column per condition, one row per worm (mm)."""
    out = []
    for strain in STRAINS:
        df = pd.read_excel(S4_DATA, sheet_name=f"{strain} Positions")
        for col in df.columns:
            v = df[col].dropna()
            assert v.map(lambda x: isinstance(x, (int, float))).all()
            out.append(pd.DataFrame({"raw_name": col, "Subject": strain,
                                     "worm": range(1, len(v) + 1), "position_mm": v.astype(float).values}))
    return pd.concat(out, ignore_index=True)


def subjects_table():
    """Strain table from the 'Key' sheet of S4 Data (RRID, strain, genotype, phenotype)."""
    k = pd.read_excel(S4_DATA, sheet_name="Key", header=None)
    rows = []
    for r in k.itertuples(index=False):
        vals = [str(x).strip() for x in r if pd.notna(x)]
        if not vals:
            continue
        if vals[0].startswith("RRID:"):
            rrid, rest = vals[0], vals[1:]
        elif vals[0] in STRAINS:
            rrid, rest = None, vals
        else:
            continue
        strain = rest[0].split()[0]  # "N2 (Bristol)" -> "N2"
        rows.append({"Subject": strain, "strain_as_printed": rest[0], "species": "Caenorhabditis elegans",
                     "genotype": rest[1] if len(rest) > 1 else None,
                     "phenotype": rest[2] if len(rest) > 2 else None, "rrid": rrid})
    sb = pd.DataFrame(rows).set_index("Subject").loc[STRAINS]
    return sb


def main():
    cache = json.loads(CACHE.read_text())

    # 1. Stimuli: one per S1 Table row (96), IDs 1..96 in S1 Table order.
    s1 = parse_s1()
    s1.insert(0, "Stimulus", range(1, len(s1) + 1))
    s1["CID"] = [cache["lookups"][c]["cid"] if pd.notna(c) else None for c in s1["CAS"]]
    s1["CID"] = s1["CID"].astype("Int64")
    keys = s1["name"].map(key)
    s1["role"] = [REFERENCES.get(k, ("test",))[0] for k in keys]
    s1["concentration_mM"] = [None if k in REFERENCES else 20 for k in keys]
    s1["concentration_mM"] = s1["concentration_mM"].astype("Int64")
    s1["dilution_fold"] = pd.array([REFERENCES[k][1] if k in REFERENCES else None for k in keys], dtype="Int64")
    s1["solvent"] = [REFERENCES[k][2] if k in REFERENCES else "dmso" for k in keys]
    s1["volume_uL"] = 3.5
    stim_of = dict(zip(keys, s1["Stimulus"]))
    assert len(s1[s1["role"] != "test"]) == 6
    stimuli = s1.set_index("Stimulus")[["CID", "name", "CAS", "CAS_as_printed", "vendor", "catalog_number",
                                       "precipitate_in_assay", "role", "concentration_mM", "dilution_fold",
                                       "solvent", "volume_uL"]]

    def stim(raw):
        k = key(raw)
        assert k in stim_of, f"name not in S1 Table: {raw!r}"
        return stim_of[k]

    # 2. Molecules, from the frozen cache only.
    cids = sorted({int(c) for c in stimuli["CID"].dropna()})
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    # The bulk resolver's first synonym is occasionally a registry ID (lapachol -> "refchem:1092886");
    # use the S1 Table name (lowercased) instead whenever the PubChem name looks like "<registry>:<id>".
    paper_name = stimuli.dropna(subset=["CID"]).drop_duplicates("CID").set_index("CID")["name"]
    registry = molecules["name"].str.contains(r"^[a-z]+:\S+$", regex=True)
    molecules.loc[registry, "name"] = [paper_name[c].lower() for c in molecules.index[registry]]

    # 3. Per-worm positions (S4 Data).
    worms = worm_positions()
    worms.insert(0, "Stimulus", worms["raw_name"].map(stim))
    n_worms = worms.groupby(["Stimulus", "Subject"]).size()

    # 4. Mean differences vs reference (S2 Table: N2; S3 Table: mutants).
    s2 = parse_s2()
    s2["Subject"] = "N2"
    s2["source_table"] = "S2 Table"
    s3 = parse_s3().rename(columns={"strain": "Subject"})
    s3["source_table"] = "S3 Table"
    md = pd.concat([s2, s3], ignore_index=True)
    md.insert(0, "Stimulus", md["raw_name"].map(stim))
    md["reference_stimulus"] = md["reference"].map(stim)
    md["n_test_worms_as_printed"] = md["n"]
    # Correction: in the DMSO:water half of S2 Table the Test_n column is shifted down by one row
    # from "Curcumenol" onward (e.g. Curcumenol is printed 1068, which is the DMSO:DMSO control n;
    # Phytol 867, 1-Octanol 625), while the mean differences are not shifted (every DMSO:water mean
    # difference is the DMSO:DMSO one minus 0.418, the water-vs-DMSO offset). The test group is the
    # same worms in both comparisons, so n is taken from the DMSO:DMSO half. That half is checked
    # below to equal the worm counts in S4 Data, as are the S3 Table n values.
    dmso_n = md[(md["Subject"] == "N2") & (md["reference"] == "DMSO")].set_index("Stimulus")["n"]
    is_h2o = md["reference"] == "H2O"
    md.loc[is_h2o, "n"] = md.loc[is_h2o, "Stimulus"].map(dmso_n)
    check = md[md["reference"] == "DMSO"]
    counted = [n_worms.get((s, sub)) for s, sub in zip(check["Stimulus"], check["Subject"])]
    assert list(check["n"]) == counted, "S2/S3 Table n does not match S4 Data worm counts"
    behavior_1 = md.rename(columns={"n": "n_test_worms", "md": "mean_difference_mm", "lo": "ci_low_mm",
                                    "hi": "ci_high_mm", "p": "p_value", "bh": "bh_critical_value_fdr_0_05",
                                    "raw_name": "raw_name"})
    behavior_1 = behavior_1[["Stimulus", "Subject", "reference_stimulus", "n_test_worms", "n_test_worms_as_printed",
                             "mean_difference_mm", "ci_low_mm", "ci_high_mm", "p_value",
                             "bh_critical_value_fdr_0_05", "source_table", "raw_name"]]
    behavior_1 = behavior_1.sort_values(["Stimulus", "Subject", "reference_stimulus"]).set_index("Stimulus")

    # 5. Genotype delta-delta (S4 Table). The caption calls the values |delta-delta| but they are signed,
    # and the subtraction order differs between strain pairs: for the four pairs with N2 or CX10 as
    # Strain 2 the printed value is delta(Strain 1) - delta(Strain 2); for the two pairs with GN1077 as
    # Strain 2 (CX10-GN1077, PR678-GN1077) it is delta(Strain 2) - delta(Strain 1). Verified row by row
    # against the S2/S3 Table mean differences (vs DMSO:DMSO) below. delta_delta_mm is put on one
    # convention, delta(strain_1) - delta(strain_2); the printed value is kept in delta_delta_mm_as_printed.
    s4 = parse_s4()
    s4.insert(0, "Stimulus", s4["raw_name"].map(stim))
    md_dmso = md[md["reference"] == "DMSO"].set_index(["Stimulus", "Subject"])["md"]
    calc = [md_dmso[(x.Stimulus, x.s1)] - md_dmso[(x.Stimulus, x.s2)] for x in s4.itertuples()]
    sign = pd.Series(1, index=s4.index)
    sign[s4["s2"] == "GN1077"] = -1
    assert ((s4["dd"] * sign - pd.Series(calc)).abs() <= 0.0021).all(), "S4 Table sign convention check failed"
    s4["dd_norm"] = s4["dd"] * sign
    s4.loc[sign == -1, ["lo", "hi"]] = (-s4.loc[sign == -1, ["hi", "lo"]]).values
    behavior_2 = s4.rename(columns={"s1": "strain_1", "s2": "strain_2", "dd_norm": "delta_delta_mm",
                                    "dd": "delta_delta_mm_as_printed", "lo": "ci_low_mm", "hi": "ci_high_mm"})
    behavior_2 = behavior_2[["Stimulus", "strain_1", "strain_2", "delta_delta_mm", "ci_low_mm", "ci_high_mm",
                             "delta_delta_mm_as_printed", "raw_name"]]
    behavior_2 = behavior_2.sort_values(["Stimulus", "strain_1", "strain_2"]).set_index("Stimulus")

    # 6. Per-assay (arena) summary of the N2 screen (S2 Data, Fig 3): 96 conditions x 3 replicates.
    a = pd.read_excel(S2_DATA, sheet_name="Fig3 Bootstrapped Mean Position")
    a.insert(0, "Stimulus", a["Compound"].map(stim))
    a["Subject"] = "N2"
    behavior_3 = a.rename(columns={"Plate ID": "plate_id", "Image file": "image_id", "Well": "well",
                                   "Total worms": "total_worms", "Chemotaxis index": "chemotaxis_index",
                                   "Mean Position (mm)": "mean_position_mm", "Well width": "arena_width_px",
                                   "Compound": "raw_name"})
    behavior_3["raw_name"] = behavior_3["raw_name"].map(fix_mojibake)
    behavior_3 = behavior_3[["Stimulus", "Subject", "plate_id", "image_id", "well", "total_worms",
                             "chemotaxis_index", "mean_position_mm", "arena_width_px", "raw_name"]]
    assert len(behavior_3) == 288 and behavior_3.groupby("Stimulus").size().eq(3).all()
    behavior_3 = behavior_3.sort_values(["Stimulus", "plate_id", "image_id", "well"]).set_index("Stimulus")

    behavior_4 = worms[["Stimulus", "Subject", "worm", "position_mm", "raw_name"]]
    behavior_4 = behavior_4.sort_values(["Stimulus", "Subject", "worm"]).set_index("Stimulus")

    subjects = subjects_table()

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior_1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    behavior_2.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    behavior_3.to_csv(HERE / "behavior_3.csv", **CSV_KW)
    behavior_4.to_csv(HERE / "behavior_4.csv", **CSV_KW)


if __name__ == "__main__":
    main()
