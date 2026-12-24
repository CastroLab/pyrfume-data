#!/usr/bin/env python
"""Processing workflow for oliferenko_2013.

Oliferenko PV et al. (2013) PLOS ONE 8(9):e64547. Aedes aegypti repellency (minimum effective
dosage, MED) for a QSAR training set (Tables 1-2), the docking comparison subset (Table 4) and
the hit-expansion test set (Table 5).

Raw input: the JATS article XML from the PMC Open Access S3 bucket (PMC3765160.1.xml).
Regenerates every [processed] file in manifest.toml. Deterministic; offline (cids_cache.json is
complete and was produced by build_cids_cache.py with tools/pubchem_bulk.py). See STANDARDS.md §10.
"""
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_XML = HERE / "PMC3765160.1.xml"
RAW_SHA256 = "efc7fa4caecc355d2d7fc3410f834ae5a6f05a88bc703bf5a53d73b7b63d55b6"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
MOL_COLS = ["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]

# Typographical corrections applied ONLY to the PubChem lookup key; the printed name is kept in
# `name` in stimuli.csv. Each entry cites why.
LOOKUP_NAME_FIXES = {
    # Table 1, compound 5j: "butanimide" is a misprint for the amide "butanamide" (every other
    # compound in Table 1 is a carboxamide; the 5-series are N,N-disubstituted amides).
    "N,2-diethyl-N-(2-methyl-2-propenyl)butanimide": "N,2-diethyl-N-(2-methyl-2-propenyl)butanamide",
    # Hyphenation only: the printed names insert a hyphen before the parent name, which is not
    # how the same name is written in PubChem synonyms. Same name, same structure.
    "2-phenyl-cyclohexanol": "2-phenylcyclohexanol",
    "2-cyclohexyl-cyclohexanol": "2-cyclohexylcyclohexanol",
    "2-(N-ethylanilino)-ethanol": "2-(N-ethylanilino)ethanol",
    "2-(p-chlorophenoxy)-ethanol": "2-(p-chlorophenoxy)ethanol",
    "N-butyl-N-methyl-hexanamide": "N-butyl-N-methylhexanamide",
    "N-butyl-N-ethyl-cinnamamide": "N-butyl-N-ethylcinnamamide",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cell_text(el):
    """Flatten a JATS <td>/<th> to text: drop markup (italic N, bold IDs), collapse whitespace."""
    return " ".join("".join(el.itertext()).split())


def table_rows(root, table_id):
    for tw in root.iter("table-wrap"):
        if tw.get("id") == table_id:
            rows = []
            for tr in tw.iter("tr"):
                cells = [cell_text(c) for c in tr if c.tag in ("td", "th")]
                if cells and all(c.tag == "td" for c in tr):
                    rows.append(cells)
            return rows
    raise KeyError(table_id)


def num(s):
    """Parse a printed number; '-' (not computed) -> None."""
    s = s.strip()
    return None if s in ("-", "") else float(s)


def parse_tables():
    """Return the source tables as tidy lists of dicts, in the order printed."""
    assert sha256(RAW_XML) == RAW_SHA256, "raw XML checksum mismatch"
    root = ET.parse(RAW_XML).getroot()

    # Tables 1 and 2: two side-by-side blocks of (ID, Name, MEDobs, MEDpred); MED in umol/cm2
    # (Table 1 footnote a; Methods "Dataset"). Left block first, then right block, as printed.
    train = []
    for tid, tab, group in (("pone-0064547-t001", "Table 1", "carboxamide"),
                            ("pone-0064547-t002", "Table 2", "assorted")):
        rows = table_rows(root, tid)
        for block in (0, 4):
            for r in rows:
                if len(r) >= block + 4 and r[block]:
                    train.append(dict(Stimulus=r[block], name=r[block + 1], source_table=tab,
                                      compound_set=group, med_obs=num(r[block + 2]),
                                      med_pred=num(r[block + 3])))

    # Table 4: Compound, MEDobs (umol/cm2), Glide SP score; one block.
    t4 = [dict(Stimulus=r[0], med_obs=num(r[1]), glide=num(r[2]))
          for r in table_rows(root, "pone-0064547-t004")]

    # Table 5: Compound, Glide score, MEDpred, MEDobs. ">2.5a" = no repellency at the highest
    # dosage tested (footnote a: "2.5 µg/cm2"). Structures exist only in Figure 8 (image).
    t5 = []
    for r in table_rows(root, "pone-0064547-t005"):
        obs = r[3]
        m = re.fullmatch(r"(>)?\s*([0-9.]+)\s*a?", obs)
        assert m, obs
        t5.append(dict(Stimulus=r[0], glide=num(r[1]), med_pred=num(r[2]),
                       censored=bool(m.group(1)), med_obs=float(m.group(2))))
    return train, t4, t5


def lookup_key(name):
    return LOOKUP_NAME_FIXES.get(name, name)


def main():
    train, t4, t5 = parse_tables()
    cache = json.loads(CACHE.read_text())
    lookups, props = cache["lookups"], cache["properties"]

    # 1. Stimuli: source compound IDs. Tables 1-2 give names; Table 5 compounds (X-series) have
    #    only codes, structures are in Figure 8 (image) -> CID blank, no name.
    stim = []
    for t in train:
        hit = lookups[t["name"]]  # keyed by the name as printed
        stim.append(dict(Stimulus=t["Stimulus"], CID=hit["cid"], name=t["name"],
                         compound_set=t["compound_set"], source_table=t["source_table"]))
    for t in t5:
        stim.append(dict(Stimulus=t["Stimulus"], CID=None, name=None,
                         compound_set="hit_expansion", source_table="Table 5"))
    stimuli = pd.DataFrame(stim)
    assert stimuli["Stimulus"].is_unique
    assert set(r["Stimulus"] for r in t4) <= set(stimuli["Stimulus"])
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    stimuli = stimuli.set_index("Stimulus")

    # 2. Molecules, from the frozen bulk-resolver properties only.
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([props[str(c)] for c in cids])
    molecules["CID"] = molecules["CID"].astype(int)
    molecules = molecules.set_index("CID")[MOL_COLS].sort_index()

    # 3. behavior_1: Tables 1-2, observed MED and MFTA-model predicted MED, umol/cm2.
    b1 = pd.DataFrame([dict(Stimulus=t["Stimulus"], source_table=t["source_table"],
                            med_obs_umol_cm2=t["med_obs"], med_pred_mfta_umol_cm2=t["med_pred"])
                       for t in train]).set_index("Stimulus")

    # 4. behavior_2: Table 5. MEDobs kept in the unit printed in the paper (µg/cm2, footnote a and
    #    Results text); not converted because structures/MW are unavailable. Censored values
    #    (">2.5") are stored as the bound with med_obs_censored=True.
    b2 = pd.DataFrame([dict(Stimulus=t["Stimulus"], med_obs_ug_cm2=t["med_obs"],
                            med_obs_censored=t["censored"],
                            med_pred_mfta_umol_cm2=t["med_pred"], glide_sp_score=t["glide"])
                       for t in t5]).set_index("Stimulus")

    # 5. behavior_3: Table 4 as printed (docking subset). Some MEDobs differ from Tables 1-2
    #    (YF19, YF21, YF23, YF24, YF25); both are kept as published, see manifest extra.
    b3 = pd.DataFrame([dict(Stimulus=t["Stimulus"], med_obs_umol_cm2=t["med_obs"],
                            glide_sp_score=t["glide"]) for t in t4]).set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    b3.to_csv(HERE / "behavior_3.csv", **CSV_KW)


if __name__ == "__main__":
    main()
