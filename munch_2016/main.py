#!/usr/bin/env python
"""Processing workflow for munch_2016 (DoOR 2.0, Muench & Galizia 2016, Sci Rep 6:21841).

Regenerates every [processed] file in manifest.toml from the committed raw file
DoOR.data-v2.0.1.zip (the Zenodo release of the DoOR.data R package, v2.0.1). Deterministic;
runs offline from cids_cache.json (built by build_cids_cache.py). See STANDARDS.md §10.

The R package stores every table as a ';'-separated text file written by R's write.table with
row names, so each data row has one more field than the header; pandas then uses the first
field (the R row name) as the index, which is discarded here.
"""
import io
import json
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ZIP = HERE / "DoOR.data-v2.0.1.zip"
PREFIX = "Dahaniel-DoOR.data-eea72d6/data/"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
META = ["Class", "Name", "InChIKey", "CID", "CAS"]  # odorant columns in every responding-unit table
PSEUDO = {  # DoOR rows that are not odorant molecules (kept: they carry measurements)
    "SFR": "spontaneous firing rate (no stimulus)",
    "solvent": "solvent control",
}
# door_dataset_info.csv names the two Muench et al. 2016 GC-imaging datasets "Muench.2015.*",
# while the responding-unit tables (where the data are) call them "Muench.2016.*". Same datasets
# (DoOR.data v2.0.1; the publication is Muench & Galizia 2016); harmonised to the data's name.
STUDY_RENAME = {"Muench.2015.AntGC1": "Muench.2016.AntGC1", "Muench.2015.AntGC3": "Muench.2016.AntGC3"}


def read(name, **kw):
    with zipfile.ZipFile(ZIP) as z:
        txt = z.read(PREFIX + name).decode("utf-8")
    return pd.read_csv(io.StringIO(txt), sep=";", keep_default_na=False, na_values=["NA"],
                       float_precision="round_trip", **kw)


def clean_text(s):
    s = s.astype("string").str.strip()
    return s.mask(s == "")


def main():
    cache = json.loads(CACHE.read_text())
    lookups, props = cache["lookups"], cache["properties"]

    # --- Stimuli: DoOR odor.csv, keyed by DoOR's InChIKey ------------------------------------
    odor = read("odor.csv", dtype=str)
    odor["InChIKey"] = odor["InChIKey"].str.strip()
    assert odor["InChIKey"].is_unique
    stim = pd.DataFrame({"Stimulus": odor["InChIKey"].values})
    stim["CID"] = pd.array([lookups.get(k, {}).get("cid") for k in stim["Stimulus"]], dtype="Int64")
    is_pseudo = odor["InChIKey"].isin(list(PSEUDO)).values
    stim["name"] = clean_text(odor["Name"]).values
    stim.loc[is_pseudo, "name"] = stim.loc[is_pseudo, "Stimulus"].map(PSEUDO)
    stim["CAS"] = clean_text(odor["CAS"]).where(~is_pseudo).values
    stim["door_class"] = clean_text(odor["Class"]).values
    stim["door_cid"] = pd.array(
        [int(c) if isinstance(c, str) and c.strip().isdigit() else None for c in odor["CID"]], dtype="Int64")
    stim["SMILES_source"] = clean_text(odor["SMILES"]).where(~is_pseudo).values
    stim["is_odorant"] = ~is_pseudo
    stim = stim.set_index("Stimulus").sort_index()

    # --- Molecules: from the frozen bulk-resolver properties ---------------------------------
    used = sorted(int(c) for c in stim["CID"].dropna().unique())
    molecules = pd.DataFrame([props[str(c)] for c in used]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    # tools/pubchem_bulk.py (snapshot 2026-12-23) picks a "refchem:<n>" registry id as the first
    # synonym of a few CIDs; such an id is not a name, so use DoOR's odorant name instead (STANDARDS §5:
    # "name used in the paper"). Reported upstream for the resolver.
    door_name = stim.dropna(subset=["CID"]).reset_index().sort_values("Stimulus").drop_duplicates("CID")
    door_name = door_name.set_index("CID")["name"]
    bad = molecules["name"].str.match(r"^refchem:\d+$")
    molecules.loc[bad, "name"] = door_name.reindex(molecules.index[bad]).values

    # --- Subjects: the 78 DoOR responding units ----------------------------------------------
    units = read("ORs.csv", dtype=str)["OR"].str.strip().tolist()
    maps = read("door_mappings.csv", dtype=str)
    maps["receptor"] = maps["receptor"].str.strip()
    maps = maps[maps["receptor"].isin(units)]
    # ac3A has two mapping rows that differ only in `code` (glomerulus DL2d vs DL2v); DoOR notes
    # "mapping to DL2d&v, separation unclear". Keep one row per unit, joining the differing codes.
    code = maps.groupby("receptor")["code"].agg(lambda s: ";".join(sorted(s.dropna().unique())) or None)
    maps = maps.drop_duplicates("receptor").set_index("receptor")
    maps["code"] = code
    sub = pd.DataFrame(index=pd.Index(sorted(units), name="Subject"))
    gene, variant, utype = {}, {}, {}
    for u in sub.index:
        if u.startswith(("Or", "Ir", "Gr")):
            base, _, var = u.partition(".")
            if u == "Gr21a.Gr63a":  # heteromeric CO2 receptor, both genes
                gene[u], variant[u] = "Gr21a;Gr63a", None
            else:
                gene[u], variant[u] = base, (var or None)  # Ir64a.DC4 / Ir64a.DP1m: glomerulus
            utype[u] = "receptor"
        else:  # OSN / sensillum recordings not mapped to a single receptor gene
            gene[u], variant[u] = None, None
            utype[u] = "neuron"
    sub["unit_type"] = pd.Series(utype)
    sub["gene_symbol"] = pd.Series(gene, dtype="string")
    sub["variant"] = pd.Series(variant, dtype="string")
    sub["species"] = "Drosophila melanogaster"
    for src, dst in [("sensillum", "sensillum"), ("OSN", "osn"), ("glomerulus", "glomerulus"),
                     ("code", "door_glomerulus_code"), ("co.receptor", "co_receptor"),
                     ("Ors", "expressed_receptors"), ("sensillum.type", "sensillum_type"),
                     ("adult", "adult"), ("larva", "larva"), ("comment", "door_comment")]:
        sub[dst] = clean_text(maps[src].reindex(sub.index))
    for c in ["adult", "larva"]:  # R logicals TRUE/FALSE -> True/False, NA -> blank
        sub[c] = sub[c].map({"TRUE": True, "FALSE": False}).astype("boolean")
    sub["door_comment"] = sub["door_comment"].str.replace(r"\s*\n\s*", " ", regex=True)

    # --- Study metadata ----------------------------------------------------------------------
    info = read("door_dataset_info.csv", dtype=str)
    info["dataset"] = info["dataset"].str.strip().replace(STUDY_RENAME)
    rng = read("door_response_range.csv", dtype={"study": str})
    rng["study"] = rng["study"].replace(STUDY_RENAME)
    studies = info.rename(columns={"dataset": "study", "study": "citation"}).set_index("study")
    for c in studies.columns:
        studies[c] = clean_text(studies[c])
    studies.columns = [c.replace(".", "_").replace("substracted", "subtracted") for c in studies.columns]
    studies = studies.join(rng.set_index("study").rename(columns={
        "min": "door_range_min", "max": "door_range_max", "n_odors": "door_range_n_odors"}))
    studies["door_range_n_odors"] = studies["door_range_n_odors"].astype("Int64")
    # DoOR's data_type is kept exactly as given (it is also physiology_1.response_unit), but some
    # entries are inconsistent with the dataset name/technique/values; flagged here, not changed.
    studies["data_type_note"] = pd.Series({
        "Nissler.2007.EC50": "suspect: dataset named EC50 but data_type says normalized mean deltaF/F "
                             "(values 0-5.47, EC50-like); data_type looks swapped with Nissler.2007.nmr",
        "Nissler.2007.nmr": "suspect: dataset named nmr (normalized) but data_type says EC50 "
                            "(values -0.13-1.34, normalized-response-like); looks swapped with Nissler.2007.EC50",
        "Silbering.2011.AL": "suspect: technique is calcium imaging but data_type says spikes",
        "Silbering.2011.AL_8a": "suspect: technique is calcium imaging but data_type says spikes",
    }, dtype="string")
    studies = studies.sort_index()

    # --- physiology_1: original per-study responses, long form -------------------------------
    excl = read("door_excluded_data.csv", dtype=str)
    excluded = set()
    for _, r in excl.iterrows():
        for s in str(r["excluded"]).split(","):
            if s.strip() and s.strip() != "nan":
                excluded.add((r["OR"].strip(), s.strip()))
    parts = []
    for u in units:
        d = read(f"{u}.csv", dtype={c: str for c in META})
        assert list(d.columns[:5]) == META, u
        d["InChIKey"] = d["InChIKey"].str.strip()
        long = d.melt(id_vars=["InChIKey"], value_vars=list(d.columns[5:]), var_name="study",
                      value_name="response").dropna(subset=["response"])
        long["Subject"] = u
        parts.append(long)
    p1 = pd.concat(parts, ignore_index=True).rename(columns={"InChIKey": "Stimulus"})
    assert set(p1["study"]) <= set(studies.index), set(p1["study"]) - set(studies.index)
    p1["response_unit"] = p1["study"].map(studies["data_type"])
    p1["excluded_from_consensus"] = [(s, st) in excluded for s, st in zip(p1["Subject"], p1["study"])]
    p1 = p1[["Stimulus", "Subject", "study", "response", "response_unit", "excluded_from_consensus"]]
    p1 = p1.sort_values(["Stimulus", "Subject", "study"]).set_index("Stimulus")

    # --- physiology_2: DoOR consensus response matrix, long form -----------------------------
    def melt_matrix(fname, col):
        m = read(fname)
        m.index = m.index.str.strip()
        m.index.name = "Stimulus"
        m.columns.name = "Subject"
        return m.stack(future_stack=True).dropna().rename(col)

    glob_ = melt_matrix("door_response_matrix.csv", "response_door_consensus_global_0_1")
    nonn = melt_matrix("door_response_matrix_non_normalized.csv", "response_door_consensus_unit_0_1")
    p2 = pd.concat([glob_, nonn], axis=1).reset_index()
    p2 = p2.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    # --- write ----------------------------------------------------------------------------
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    sub.to_csv(HERE / "subjects.csv", **CSV_KW)
    studies.to_csv(HERE / "studies.csv", **CSV_KW)
    p1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    p2.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
