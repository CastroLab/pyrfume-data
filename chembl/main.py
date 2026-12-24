#!/usr/bin/env python
"""Processing workflow for chembl: ChEMBL 37 bioactivities for olfaction-related targets.

Reads the ChEMBL REST API responses saved byte-for-byte in raw/ (fetch_raw.py) and writes:
  subjects.csv     targets (receptor / OBP), split by assay variant mutation where present
  stimuli.csv      parent molecules (ChEMBL ID) -> PubChem CID via standard InChIKey
  molecules.csv    PubChem properties of resolved CIDs (from cids_cache.json, offline)
  physiology_1.csv activities on ORs, TAAR2-9 and OBPs (olfactory targets)
  physiology_2.csv activities on TAAR1 (mostly drug pharmacology; drop this file to exclude it)
  assays.csv       assay metadata for every assay referenced
  documents.csv    document metadata (DOI, PubMed, patent) for every document referenced
Deterministic and offline. See STANDARDS.md §10.
"""
import glob
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8", index=False)
RELEASE = "ChEMBL_37"
TAAR1 = {"CHEMBL3833", "CHEMBL4908", "CHEMBL5857", "CHEMBL1926495"}
MOJIBAKE = [("\u00c2\u00b0", "\u00b0"), ("\u00c3\u00bf", "x"), ("\u00e2\u00bf\u00bf", "-")]
ACT_COLS = [
    "activity_id", "molecule_chembl_id", "target_chembl_id", "assay_chembl_id", "assay_type",
    "document_chembl_id", "doi", "standard_type", "standard_relation", "standard_value",
    "standard_units", "pchembl_value", "standard_text_value", "standard_flag", "activity_comment",
    "data_validity_comment", "potential_duplicate", "type", "relation", "value", "units",
    "text_value", "upper_value", "standard_upper_value", "src_id",
]


def load(prefix, key):
    return [r for f in sorted(glob.glob(str(RAW / f"{prefix}_*.json")))
            for r in json.loads(Path(f).read_text(encoding="utf-8"))[key]]


def clean(x):
    """ChEMBL value -> CSV cell: None/'' -> blank; strings trimmed; numbers kept as given."""
    if x is None:
        return None
    if isinstance(x, str):
        # Source mojibake in a few ChEMBL 37 Roche TAAR1 patent assay descriptions (free text only).
        # Repaired to the spelling ChEMBL uses for the same protocol text in other records
        # (e.g. assay of CHEMBL3639217: '37 C.', '48,000xg', '-80 C.', '3[H]-(S)', '3.3xKd');
        # the raw JSON keeps the original bytes.
        for bad, good in MOJIBAKE:
            x = x.replace(bad, good)
        x = x.strip()
        return x or None
    return x


def target_type(pref_name):
    if pref_name.startswith("Olfactory receptor"):
        return "olfactory receptor"
    if pref_name.startswith("Trace amine-associated receptor"):
        return "trace amine-associated receptor"
    if pref_name.startswith("Odorant-binding protein"):
        return "odorant-binding protein"
    raise ValueError(pref_name)


def main():
    status = json.loads((RAW / "status.json").read_text())
    assert status["chembl_db_version"] == RELEASE, status

    targets = {t["target_chembl_id"]: t for t in json.loads((RAW / "targets.json").read_text())["targets"]}
    acts = load("activities", "activities")
    # completeness: every target's pages add up to the API's total_count
    for t in targets:
        pages = [json.loads(Path(f).read_text()) for f in sorted(glob.glob(str(RAW / f"activities_{t}_*.json")))]
        assert sum(len(p["activities"]) for p in pages) == pages[0]["page_meta"]["total_count"], t
    assert len({a["activity_id"] for a in acts}) == len(acts)
    assert {a["target_chembl_id"] for a in acts} == set(targets)
    mols = {m["molecule_chembl_id"]: m for m in load("molecules", "molecules")}
    docs = {d["document_chembl_id"]: d for d in load("documents", "documents")}
    assays = {a["assay_chembl_id"]: a for a in load("assays", "assays")}
    cache = json.loads(CACHE.read_text())

    # 1. Subjects: one per target, plus one per (target, assay variant mutation)
    def subject(a):
        m = clean(a["assay_variant_mutation"])
        return a["target_chembl_id"] if m is None else f"{a['target_chembl_id']}_{m}"

    srows = {}
    for a in acts:
        s = subject(a)
        if s in srows:
            continue
        t = targets[a["target_chembl_id"]]
        (comp,) = t["target_components"]  # all 18 targets are SINGLE PROTEIN
        genes = sorted({x["component_synonym"] for x in comp["target_component_synonyms"]
                        if x["syn_type"] == "GENE_SYMBOL"})
        srows[s] = {
            "Subject": s, "target_chembl_id": t["target_chembl_id"], "pref_name": t["pref_name"],
            "gene_symbol": ";".join(genes), "species": t["organism"], "tax_id": t["tax_id"],
            "accession": comp["accession"], "variant": clean(a["assay_variant_mutation"]),
            "variant_accession": clean(a["assay_variant_accession"]),
            "target_type": target_type(t["pref_name"]),
        }
    subjects = pd.DataFrame(sorted(srows.values(), key=lambda r: r["Subject"]))

    # 2. Stimuli: parent molecules (salts/forms tested are kept per row as molecule_chembl_id)
    lk = cache["lookups"]
    strows = []
    for p in sorted({a["parent_molecule_chembl_id"] for a in acts}, key=lambda s: int(s[6:])):
        m = mols[p]
        ms = m.get("molecule_structures") or {}
        key = ms.get("standard_inchi_key")
        cid = lk[key]["cid"] if key else None
        strows.append({
            "Stimulus": p, "CID": cid, "name": clean(m["pref_name"]),
            "standard_inchi_key": key, "canonical_smiles": ms.get("canonical_smiles"),
            "molecule_type": m["molecule_type"],
            "n_pubchem_candidates": len(lk[key]["candidates"]) if key else None,
        })
    stimuli = pd.DataFrame(strows)
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    stimuli["n_pubchem_candidates"] = stimuli["n_pubchem_candidates"].astype("Int64")

    # 3. Molecules: properties of resolved CIDs, from the frozen cache
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # 4. Activities, long form; one row per ChEMBL activity, sorted by activity_id.
    # Values are kept exactly as ChEMBL gives them (strings); units are in standard_units.
    rows = []
    for a in sorted(acts, key=lambda a: a["activity_id"]):
        r = {"Stimulus": a["parent_molecule_chembl_id"], "Subject": subject(a)}
        for c in ACT_COLS:
            if c == "doi":
                r[c] = clean(docs[a["document_chembl_id"]]["doi"])
            elif c == "potential_duplicate":
                r[c] = bool(a[c])
            elif c == "standard_flag":
                r[c] = bool(a[c])
            else:
                r[c] = clean(a[c])
        rows.append(r)
    phys = pd.DataFrame(rows)
    for c in ["activity_id", "src_id"]:
        phys[c] = phys[c].astype("Int64")
    phys = phys.dropna(axis=1, how="all")  # no fully empty columns (STANDARDS §8)
    is_t1 = phys["target_chembl_id"].isin(TAAR1)
    phys1 = phys[~is_t1].dropna(axis=1, how="all")
    phys2 = phys[is_t1].dropna(axis=1, how="all")

    # 5. Assays and documents referenced
    acount = phys["assay_chembl_id"].value_counts()
    arows = []
    for aid in sorted(assays, key=lambda s: int(s[6:])):
        a = assays[aid]
        arows.append({
            "assay_chembl_id": aid, "target_chembl_id": a["target_chembl_id"],
            "document_chembl_id": a["document_chembl_id"], "assay_type": a["assay_type"],
            "assay_type_description": a["assay_type_description"],
            "assay_test_type": clean(a["assay_test_type"]), "assay_organism": clean(a["assay_organism"]),
            "assay_tax_id": a["assay_tax_id"], "assay_cell_type": clean(a["assay_cell_type"]),
            "assay_tissue": clean(a["assay_tissue"]), "bao_label": clean(a["bao_label"]),
            "confidence_score": a["confidence_score"], "relationship_type": a["relationship_type"],
            "src_id": a["src_id"], "n_activities": int(acount[aid]), "description": clean(a["description"]),
        })
    assays_df = pd.DataFrame(arows)
    for c in ["assay_tax_id", "confidence_score", "src_id"]:
        assays_df[c] = assays_df[c].astype("Int64")
    assays_df = assays_df.dropna(axis=1, how="all")
    dcount = phys["document_chembl_id"].value_counts()
    drows = []
    for did in sorted(docs, key=lambda s: int(s[6:])):
        d = docs[did]
        drows.append({
            "document_chembl_id": did, "doc_type": d["doc_type"], "doi": clean(d["doi"]),
            "pubmed_id": d["pubmed_id"], "patent_id": clean(d["patent_id"]), "journal": clean(d["journal"]),
            "year": d["year"], "volume": clean(d["volume"]), "first_page": clean(d["first_page"]),
            "title": clean(d["title"]), "authors": clean(d["authors"]), "src_id": d["src_id"],
            "n_activities": int(dcount[did]),
            "n_activities_taar1": int((phys2["document_chembl_id"] == did).sum()),
        })
    docs_df = pd.DataFrame(drows)
    for c in ["pubmed_id", "year", "src_id"]:
        docs_df[c] = docs_df[c].astype("Int64")
    docs_df = docs_df.dropna(axis=1, how="all")

    subjects.dropna(axis=1, how="all").to_csv(HERE / "subjects.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)
    assays_df.to_csv(HERE / "assays.csv", **CSV_KW)
    docs_df.to_csv(HERE / "documents.csv", **CSV_KW)


if __name__ == "__main__":
    main()
