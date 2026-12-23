#!/usr/bin/env python
"""Processing workflow for hou_2026.

Hou X et al. (2026) npj Science of Food, doi:10.1038/s41538-026-01125-7. Aqueous odor
detection thresholds (ODTs) measured in the authors' laboratory: 30 trained panelists, 3-AFC,
ISO 13301:2018, best-estimate threshold (BET) per panelist, geometric mean across panelists.

Only Table S2 (189 laboratory-measured compounds: 177 "External Validation" + 12 "Screening
Verification") is ingested. Table S1 (1003-compound modelling set) is deliberately NOT ingested:
the paper's Methods state it was compiled primarily from the monograph "Odor Thresholds"
(Van Gemert, 2011 edition), a commercial compilation whose redistribution terms are not open.
Model predictions (Predicted_pT, Predicted_ODT_mg_L, Absolute_error_pT) are not measurements and
are kept only in the committed raw file.

Regenerates every [processed] file in manifest.toml from raw/ and cids_cache.json, offline,
deterministically. See STANDARDS.md §10.
"""
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw" / "Table_S2_external_validation.csv"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
MOL_COLS = ["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]

# Source rows whose compound NAME names a different molecule than their CAS number (CAS and the
# source SMILES agree with each other, but the SMILES were probably derived from the CAS). We
# cannot tell which compound was actually tested, so these stimuli are left unresolved (CID
# blank, STANDARDS.md §5: never guess). Found by comparing every source name with the PubChem
# name/IUPAC name of the CAS-resolved CID (QC step, see qc_report.json).
NAME_CAS_CONFLICTS = {
    "103-09-3": "name '2-Octyl acetate' (CAS 2051-50-5) but CAS 103-09-3 is 2-ethylhexyl acetate",
    "105-30-6": "name '2-Methyl-1-propanol' (CAS 78-83-1) but CAS 105-30-6 is 2-methyl-1-pentanol",
    "123-54-6": "name 'Pentane-2,3-dione' (CAS 600-14-6, also a separate row) but CAS 123-54-6 is pentane-2,4-dione",
    "21948-70-9": "name '2-Ethyl-3-(methylthio)pyrazine' but CAS 21948-70-9 is 2-(methylthio)pyrazine",
    "28588-75-2": "name is methyl jasmonate isomer '(1R,2R)-(-)-Methyl 3-oxo-2-(2-(Z)-pentenyl)cyclopentaneacetate' but CAS 28588-75-2 is bis(2-methyl-3-furyl) disulfide",
    "3658-77-3": "name '2,5-Dimethyl-4-methoxy-3(2H)-furanone' (mesifurane, CAS 4077-47-8) but CAS 3658-77-3 is 4-hydroxy-2,5-dimethyl-3(2H)-furanone (furaneol)",
    "58632-95-4": "name 'Phenylacetonitrile' (CAS 140-29-4) but CAS 58632-95-4 is BOC-ON (tert-butyl cyano(phenyl)methylideneamino carbonate)",
}


def parse_purity(s):
    """Source purity is mixed: fractions ('0.98') and percents with qualifiers ('>=98%', '>99.5%').

    Returns the stated purity as a percentage (lower bound when qualified). The original string is
    kept in purity_raw.
    """
    s = str(s).strip()
    m = re.fullmatch(r"([>≥]?)\s*([0-9.]+)\s*(%?)", s)
    if not m:
        return None
    v = float(m.group(2))
    if not m.group(3):  # bare fraction, e.g. 0.98 -> 98 %
        v = round(v * 100, 6)
    return v


def main():
    raw = pd.read_csv(RAW, encoding="utf-8-sig")
    for col in ["Compound_name", "CAS_number", "Canonical_SMILES", "Supplier", "Purity", "Dataset_type"]:
        raw[col] = raw[col].astype(str).str.strip()
    assert raw["CAS_number"].is_unique and len(raw) == 189

    cache = json.loads(CACHE.read_text())
    lookups = cache["lookups"]

    # 1. Stimuli: one dilution series (in water) per compound; Stimulus = CAS number as given.
    stimuli = pd.DataFrame({
        "Stimulus": raw["CAS_number"],
        "CID": raw["CAS_number"].map(
            lambda c: None if c in NAME_CAS_CONFLICTS else lookups[c]["cid"]).astype("Int64"),
        "name": raw["Compound_name"],
        "CAS": raw["CAS_number"],
        "SMILES_source": raw["Canonical_SMILES"],
        "solvent": "water",
        "concentration_start_mg_L": raw["Starting_concentration_mg_L"],
        "dilution_fold": raw["Dilution_factor"],
        "supplier": raw["Supplier"],
        "purity_pct": raw["Purity"].map(parse_purity),
        "purity_raw": raw["Purity"],
        "unresolved_reason": raw["CAS_number"].map(NAME_CAS_CONFLICTS),
    }).set_index("Stimulus").sort_index()

    # 2. Molecules, from the frozen cache only.
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()[MOL_COLS]

    # 3. Group thresholds per compound (one row per stimulus, aggregated over 30 panelists).
    behavior = pd.DataFrame({
        "Stimulus": raw["CAS_number"],
        "dataset_type": raw["Dataset_type"].str.lower().str.replace(" ", "_"),
        "threshold_mg_L": raw["Experimental_ODT_mg_L"],
        "threshold_pT": raw["Experimental_pT"],
        "threshold_log10_sd": raw["log10_ODT_SD"],
        "threshold_ci95_lower_mg_L": raw["CI95_lower_mg_L"],
        "threshold_ci95_upper_mg_L": raw["CI95_upper_mg_L"],
    }).set_index("Stimulus").sort_index()

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
