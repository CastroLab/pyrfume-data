#!/usr/bin/env python
"""Processing workflow for baiocchi_2020.

Baiocchi T et al. (2020) Genetics 216(1):145-157, doi:10.1534/genetics.120.303280.
Supplement: GSA Figshare doi:10.25386/genetics.12616691 (CC BY 4.0).

Regenerates every [processed] file in manifest.toml from the [raw] files.
Deterministic; runs offline (cids_cache.json is built by build_cids_cache.py).

Data used
- S25 xlsx, sheet "Key and Reference": mean quadrant chemotaxis index (QCI) to 20 mM prenol for
  each of the 66 C. elegans wild isolates (CeNDR strains) in Figure 3A. One value per strain.
- S21 xlsx (resources table): which CeNDR panel each strain belongs to (divergent set, mapping
  set 1, alternative strains), used only for subjects.csv metadata.
The per-gene sheets of S25 repeat the same strain means grouped by REF/ALT genotype; they are not
new observations, so they are used only as a consistency check below.
"""
import json
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
S25 = HERE / "S25_phenotype_by_genotype.xlsx"
S21 = HERE / "S21_resources_summary.xlsx"

STIMULUS = "prenol_20mM"
CAS = "556-82-1"  # paper, Materials and Methods: "Prenol (3-methyl-2-buten-1-ol) ... CAS 556-82-1"

# S21 section headers (column A) that open a list of CeNDR wild isolates, and the label we use.
S21_SETS = {
    "Divergent Set": "divergent_set",
    "Mapping Set 1": "mapping_set_1",
    "Alt CeNDR strains": "alternative_strains",
}
S21_END = "Various loss-of-funtion (lf) mutants from varying sources"  # sic, source spelling


def norm_strain(s):
    """CeNDR strain names are upper-case letters + digits. S21 writes 'My23' once (strain MY23,
    as in its own source-reference column 'CeNDR-MY23' and in S25); upper-casing fixes that."""
    return str(s).strip().upper()


def read_key_table():
    ws = openpyxl.load_workbook(S25, read_only=True, data_only=True)["Key and Reference"]
    rows = list(ws.iter_rows(values_only=True))
    # Skip leading blank rows; the table starts at the "List of Tested Strains" header.
    start = next(i for i, r in enumerate(rows) if r[1] == "List of Tested Strains")
    rows = rows[start:]
    out = []
    for r in rows[2:]:
        strain, val = r[1], r[2]
        if strain is None and val is None:
            break
        assert isinstance(val, (int, float)), (strain, val)
        out.append((str(strain).strip(), float(val)))
    # The same sheet lists the tested strains as one comma-separated cell (H2); must agree.
    listed = [s.strip() for s in rows[1][7].split(",")]
    assert listed == [s for s, _ in out], "strain list in H2 disagrees with column B"
    return out


def check_variant_sheets(means):
    """Every (strain, avg CI) pair in the per-gene REF/ALT sheets must equal the Key value."""
    wb = openpyxl.load_workbook(S25, read_only=True, data_only=True)
    n = 0
    for ws in wb.worksheets:
        if ws.title in ("Key and Reference", "Sheet1"):
            continue
        for r in ws.iter_rows(values_only=True):
            for a, b in zip(r, r[1:]):
                if isinstance(a, str) and a.strip() in means and isinstance(b, (int, float)):
                    assert abs(means[a.strip()] - b) < 1e-9, (ws.title, a, b)
                    n += 1
    return n


def read_strain_sets():
    ws = openpyxl.load_workbook(S21, read_only=True, data_only=True).worksheets[0]
    sets, current = {}, None
    for r in ws.iter_rows(values_only=True):
        head = str(r[0]).strip() if r[0] is not None else ""
        if head in S21_SETS:
            current = S21_SETS[head]
            continue
        if head == S21_END:
            break
        if current and head == "Strain (C. elegans)" and r[1]:
            s = norm_strain(r[1])
            # JU2519 is listed twice in "Mapping Set 1"; identical label, so set semantics suffice.
            assert sets.get(s, current) == current, f"{s} in two panels"
            sets[s] = current
    return sets


def main():
    key = read_key_table()
    means = dict(key)
    assert len(means) == len(key) == 66, "paper: 'We evaluated 66 natural isolates'"
    n_checked = check_variant_sheets(means)
    assert n_checked == 6909, n_checked  # count recorded in manifest extra and qc_report.json

    cache = json.loads(CACHE.read_text())
    cid = cache["lookups"][CAS]["cid"]
    assert cid is not None

    # Molecules
    p = cache["properties"][str(cid)]
    molecules = pd.DataFrame([p]).set_index("CID")[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # Stimuli: one stimulus. 6 cm quadrant assay; paper: "Prenol was diluted to a concentration of
    # 20 mM in 0.5M sodium azide" (sodium azide in MQ water; it paralyses worms at the odor spot).
    stimuli = pd.DataFrame([{
        "Stimulus": STIMULUS, "CID": cid, "name": "prenol", "CAS": CAS,
        "concentration_mM": 20, "solvent": "water", "additive": "0.5 M sodium azide",
    }]).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # Subjects: CeNDR wild isolates, names as given by the source.
    sets = read_strain_sets()
    subjects = pd.DataFrame({"Subject": sorted(means)})
    subjects["species"] = "Caenorhabditis elegans"
    subjects["strain_type"] = "wild isolate"
    subjects["strain_source"] = "CeNDR"
    subjects["cendr_panel"] = subjects["Subject"].map(sets)  # blank when S21 does not list the strain
    subjects = subjects.set_index("Subject")

    # Measurements, long form: one row per strain.
    behavior = pd.DataFrame({
        "Stimulus": STIMULUS,
        "Subject": [s for s, _ in key],
        "qci_mean_neg1_pos1": [v for _, v in key],
    }).sort_values("Subject").set_index("Stimulus")
    assert behavior["qci_mean_neg1_pos1"].between(-1, 1).all()

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
