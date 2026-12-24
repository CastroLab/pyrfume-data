#!/usr/bin/env python
"""Processing workflow for shukla_2023 (iOBPdb, Shukla et al. 2023, Sci Data 10:295).

Regenerates every [processed] file in manifest.toml from the three Zenodo CSVs
(record 7860280). Deterministic; runs offline from cids_cache.json (see STANDARDS.md §10).

Raw layout
- Compound_OBP_binding.csv: wide, one row per compound (621), one column per binding protein
  (437); cells are 1-NPN competitive-binding dissociation constants Ki in µM, either a number
  ("12.42") or right-censored (">50", "> 50", ">\\xa050"); empty = not tested/not reported.
- Compound_info.csv: same 621 rows in the same order (asserted): CAS, name, formula, SMILES,
  functional-group and VOC-source flags.
- OBP_info.csv: one row per binding protein: type, species, source paper, assay, units,
  sequences, GenBank/UniProt/PDB ids.

Outputs
- stimuli.csv     Stimulus = 1-based row number in the source compound tables.
- molecules.csv   PubChem properties for the resolved CIDs (from cids_cache.json).
- subjects.csv    one row per binding protein (OBP, PBP, GOBP, CSP, NPC2 and point mutants).
- physiology_1.csv long form: Stimulus, Subject, ki_qualifier ("=" | ">"), ki_uM, raw_value.
"""
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"  # verbatim Zenodo files (kept in a subfolder: they are not pyrfume tables)
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Column headers in Compound_OBP_binding.csv that differ from "Binding Protein Name" in
# OBP_info.csv. Evidence (recorded in qc_report.json):
#  - CpunGOP1/CpunGOP2/OachPBP2: the authors' app repo (github.com/sshuklz/iobpdb_app,
#    OBP_info_new.csv) lists these names with the same accession (APG32536, AMY16433,
#    AEZ52491) and identical amino-acid sequence as CpunGOBP1/CpunGOBP2/OachGOBP2 in the
#    Zenodo OBP_info.csv, i.e. the Zenodo release renamed them in OBP_info only.
#  - SexiOPB2: letter transposition of SexiOBP2; it is the only unmatched header for
#    S. exigua and SexiOBP2 is the only unmatched OBP_info row. (The older app file gives a
#    different accession/sequence for it; we follow the Zenodo release. Flagged in the PR.)
HEADER_FIX = {
    "CpunGOP1": "CpunGOBP1",
    "CpunGOP2": "CpunGOBP2",
    "OachPBP2": "OachGOBP2",
    "SexiOPB2": "SexiOBP2",
}

# Per-stimulus decisions where the source's own identifiers conflict (STANDARDS §10: every
# manual correction is in code with its reason). These choose WHICH SOURCE IDENTIFIER to trust,
# using the source compound name as the deciding second identifier; the CID then comes from
# that identifier's unique PubChem lookup in cids_cache.json. None = leave unresolved.
# Candidate names quoted below are PubChem names stored in cids_cache.json "properties".
IDENTIFIER_OVERRIDE = {
    # CAS and SMILES describe different constitutions:
    134: ("cas", "name 'Phlorizin dihydrate' = CAS record 'phloridzin dihydrate'; source SMILES is an unrelated thiazolidinone"),
    138: ("smiles", "name '(Z)-8-Dodecenyl acetate' = SMILES record '(z)-8-dodecenyl acetate'; PubChem files the CAS under the 2-component product 'isomate-m'"),
    387: ("cas", "name says hydrochloride = CAS record 'isoleucine methyl ester hydrochloride'; source SMILES is the free base"),
    394: ("cas", "name 'Glycine ethyl ester' = CAS record 'ethyl glycinate'; source SMILES is a hydrochloride salt matching 3 CIDs"),
    419: (None, "name 'undecanol' does not decide between CAS (1-undecanol) and SMILES (2-undecanol)"),
    453: ("cas", "name 'Z7-14:OH' (alcohol) = CAS record '(z)-tetradec-7-en-1-ol'; source SMILES is the aldehyde"),
    555: ("cas", "name '3-(4-Isopropylphenyl)-2-methylpropanal' = CAS record 'cyclamen aldehyde'; source SMILES is the 3-aryl-butanal isomer"),
    576: (None, "CAS (1:1) and SMILES (2:1) are both berberine sulfate records with different stoichiometry"),
    604: ("cas", "name 'Limonene 1,2-epoxide' = CAS record 'limonene-1,2-epoxide'; source SMILES lacks the isopropenyl C=C"),
    # SMILES-only fallback that does not match the name:
    434: (None, "CAS not in PubChem; source SMILES is acetic acid + tetradec-3-en-1-ol as two components, not the ester named"),
    # CAS ambiguous and the SMILES-selected isomer contradicts the stereo given in the name:
    136: (None, "name 'Z9,E12' but the SMILES-selected CAS candidate is (9E,12Z)"),
    311: (None, "name itself gives both '(9E,12Z)' and 'Z9,E12'"),
}

_DASHES =dict.fromkeys(map(ord, "\u2010\u2011\u2012\u2013\u2014\u2212"), "-")


def cas_checksum_ok(cas):
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    return sum((i + 1) * int(d) for i, d in enumerate(reversed(body))) % 10 == check


def clean_cas(raw):
    """Normalise a source CAS string; return None if it is not a valid CAS RN.

    Fixes only typography (Unicode hyphens/minus signs -> '-', whitespace). '-' means no CAS.
    Strings that are not CAS-shaped or fail the CAS check digit (e.g. '214-807-2', an EC
    number given for (S)-(-)-verbenone) are treated as absent; the SMILES is used instead.
    """
    s = str(raw).translate(_DASHES).strip()
    if not re.fullmatch(r"\d{2,7}-\d{2}-\d", s) or not cas_checksum_ok(s):
        return None
    return s


def fix_mojibake(s):
    """Repair UTF-8 text that the source mis-decoded as Latin-1 ('GonzÃ¡lez' -> 'González').

    Found in OBP_info.csv citations (9 places); only 2-byte sequences starting with 'Ã' are
    re-decoded, so correctly encoded characters (µ, en dashes) are left alone.
    """
    if s is None:
        return None
    return re.sub("\u00c3[\u0080-\u00bf]", lambda m: m.group().encode("latin-1").decode("utf-8"), s)


def parse_ki(raw):
    """'12.42' -> ('=', 12.42); '> 50' / '>\\xa050' -> ('>', 50.0)."""
    s = raw.replace("\xa0", " ").strip()
    m = re.fullmatch(r"(>?)\s*(\d+(?:\.\d+)?)", s)
    if not m:
        raise ValueError(f"unparseable Ki cell: {raw!r}")
    return (">" if m.group(1) else "="), float(m.group(2))


def choose_cid(cas, smiles, lookups):
    """Apply the CID rule. Returns (cid|None, via, note).

    1. CAS with exactly one PubChem candidate: accepted if its InChIKey connectivity block
       (first 14 chars) equals that of the source SMILES (stereo may differ: the CAS record is
       the stereo-specific one, the source SMILES often omits stereo). A connectivity mismatch
       is a source conflict -> unresolved.
    2. CAS with several candidates: the one whose full InChIKey equals the source SMILES'
       InChIKey, else the single one with the same connectivity; otherwise unresolved.
    3. No usable CAS (absent, invalid, or no PubChem hit): the source SMILES' InChIKey with
       exactly one CID; otherwise unresolved.
    CAS is primary because the paper states the SMILES were retrieved from PubChem by CAS, and
    the source SMILES' E/Z descriptors often contradict the compound name (e.g. 'Oleate' and
    'Methyl oleate' have trans SMILES) while the CAS record agrees with the name. Exceptions
    where the source identifiers conflict are in IDENTIFIER_OVERRIDE.
    """
    s = lookups.get(smiles, {})
    skey = s.get("inchikey")
    if cas and lookups.get(cas, {}).get("candidates"):
        c = lookups[cas]
        keys = {int(k): v for k, v in c["candidate_inchikeys"].items()}
        if skey is None:
            if len(keys) == 1:
                return next(iter(keys)), "cas", "source SMILES unparseable; CAS only"
            return None, "", "CAS ambiguous and SMILES unparseable"
        full = [k for k, v in keys.items() if v == skey]
        conn = [k for k, v in keys.items() if v and v[:14] == skey[:14]]
        if len(keys) == 1:
            if conn:
                return conn[0], "cas", ""
            return None, "", "CAS and SMILES disagree on structure"
        if len(full) == 1:
            return full[0], "cas+smiles", "CAS ambiguous; disambiguated by SMILES"
        if len(conn) == 1:
            return conn[0], "cas+smiles", "CAS ambiguous; disambiguated by SMILES connectivity"
        return None, "", "CAS ambiguous; SMILES does not single out one candidate"
    if len(s.get("candidates", [])) == 1:
        note = "no valid CAS in source" if not cas else "CAS not found in PubChem"
        return s["candidates"][0], "smiles", note
    if len(s.get("candidates", [])) > 1:
        return None, "", "SMILES matches several CIDs"
    return None, "", "no PubChem match for CAS or SMILES"


def main():
    binding = pd.read_csv(RAW / "Compound_OBP_binding.csv", dtype=str, keep_default_na=False)
    info = pd.read_csv(RAW / "Compound_info.csv", dtype=str, keep_default_na=False)
    obp = pd.read_csv(RAW / "OBP_info.csv", dtype=str, keep_default_na=False)
    cache = json.loads((HERE / "cids_cache.json").read_text())
    lookups, props = cache["lookups"], cache["properties"]

    # The two compound tables are row-aligned (same CAS and name on every row).
    assert len(binding) == len(info) == 621
    assert (binding["CAS-number"] == info["CAS-number"]).all()
    assert (binding["Compound name"] == info["Compound name"]).all()

    # ---- stimuli -------------------------------------------------------------------------
    rows = []
    for i, r in info.iterrows():
        cas = clean_cas(r["CAS-number"])
        smi = r["Smiles"].strip()
        cid, via, note = choose_cid(cas, smi, lookups)
        if i + 1 in IDENTIFIER_OVERRIDE:
            use, why = IDENTIFIER_OVERRIDE[i + 1]
            if use is None:
                cid, via = None, ""
            else:
                cand = lookups[cas if use == "cas" else smi]["candidates"]
                assert len(cand) == 1, (i + 1, cand)
                cid, via = cand[0], f"{use} (identifier override)"
            note = why
        raw_cas = r["CAS-number"].strip()
        rows.append({
            "Stimulus": i + 1,
            "CID": cid,
            "name": " ".join(r["Compound name"].split()),
            "CAS": cas,
            "raw_CAS": raw_cas if raw_cas != cas else None,
            "SMILES": smi,
            "molecular_formula": r["Molecular formula"].strip() or None,
            "cid_via": via or None,
            "cid_note": note or None,
        })
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # ---- molecules -----------------------------------------------------------------------
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- subjects ------------------------------------------------------------------------
    def blank(x):
        x = " ".join(str(x).split())
        return None if x in ("", "-") else x

    subj = pd.DataFrame({"Subject": obp["Binding Protein Name"].str.strip()})
    split = subj["Subject"].str.split(" ", n=1, expand=True)
    subj["protein_name"] = split[0]
    subj["variant"] = split[1] if 1 in split else None   # point mutants / variants, verbatim
    subj["target_type"] = obp["Binding Protein Type"].map(blank)
    subj["species"] = obp["Species"].map(blank)
    subj["accession"] = obp["Accession number / ID"].map(blank)       # GenBank/RefSeq protein
    subj["uniprot"] = obp["UniProtID"].map(blank)
    subj["pdb"] = obp["RCSB entry"].map(blank)
    subj["n_cysteines"] = obp["Cystine count"].map(blank)
    subj["assay"] = obp["Binding Assay"].map(blank)
    # Several source papers are delimited with " | " in the source; kept as "|"-joined lists.
    def refs(x):  # DOI URLs -> bare DOIs; other URLs (e.g. insect.org.cn) kept as given
        return "|".join(re.sub(r"^https?://(dx\.)?doi\.org/", "", p.strip()) for p in x.split("|"))

    def dates(x):  # M/D/Y -> ISO, per source paper
        return "|".join(pd.to_datetime(p.strip(), format="%m/%d/%Y").strftime("%Y-%m-%d") for p in x.split("|"))

    subj["source_ref"] = obp["Source(s)"].map(blank).map(refs)
    subj["source_date"] = obp["Date of Publication (M/D/Y)"].map(blank).map(dates)
    subj["citation"] = obp["Citation"].map(blank).map(fix_mojibake)
    subj["sequence"] = obp["AA Sequence"].map(blank)
    subj["sequence_mature"] = obp["AA Sequence W/O signal peptide"].map(blank)
    inv = {v: k for k, v in HEADER_FIX.items()}
    subj["binding_table_header"] = subj["Subject"].map(inv)
    assert (obp["Binding Value: Units"] == "Ki:(μM)").all()  # every value is Ki in µM
    subj = subj.set_index("Subject").sort_index()
    assert subj.index.is_unique

    # ---- physiology (long form) ----------------------------------------------------------
    long = binding.drop(columns=["CAS-number", "Compound name"]).rename(columns=HEADER_FIX)
    assert set(long.columns) == set(subj.index)
    long.index = range(1, len(long) + 1)
    long.index.name = "Stimulus"
    long = long.stack().rename("raw_value").reset_index().rename(columns={"level_1": "Subject"})
    long = long[long["raw_value"].str.strip() != ""].copy()
    parsed = long["raw_value"].map(parse_ki)
    long["ki_qualifier"] = parsed.str[0]
    long["ki_uM"] = parsed.str[1]
    long["raw_value"] = long["raw_value"].str.replace("\xa0", " ")  # keep text, make it ASCII-safe
    phys = (long[["Stimulus", "Subject", "ki_qualifier", "ki_uM", "raw_value"]]
            .sort_values(["Stimulus", "Subject"]).set_index("Stimulus"))

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    subj.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
