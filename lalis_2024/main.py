#!/usr/bin/env python
"""Processing workflow for lalis_2024 (M2OR, Lalis et al. 2024, Nucleic Acids Research).

Regenerates every [processed] file in manifest.toml from the raw M2OR release file
M2OR_20230428.csv, read from the committed Zenodo zip M2OR-v1.0.0.zip (GitHub chemosim-lab/M2OR v1.0.0 = Zenodo 10.5281/zenodo.8385484).
Deterministic; runs offline from cids_cache.json (built by build_cids_cache.py with the PubChem
bulk resolver). See STANDARDS.md §10.

Model
- One row of the source = one bioassay experiment = one row of physiology_1.csv (75,050 rows),
  keyed by M2OR's own experiment `id` (column m2or_id).
- Stimulus = M2OR's molecule identifier: the InChIKey (single molecules), the space-separated
  InChIKey list (mixtures, mapped to M1..M17 in mixtures.csv), or the canonical SMILES for the
  one molecule M2OR gives only by SMILES. The concentration varies per experiment, so it lives in
  physiology_1.csv, not stimuli.csv.
- Subject = receptor construct as released: distinct (species, Uniprot ID, Sequence, Mutation).
  The author gene names (`Gene ID`) are kept per experiment (raw_gene_id) and listed per subject.
"""
import hashlib
import io
import json
import math
import re
from pathlib import Path
import zipfile
from urllib.parse import unquote

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "M2OR-v1.0.0.zip"  # exact Zenodo download
RAW_ZIP_SHA256 = "53f9fa246c5ef8d125f36f0cbfa6a66541f24ed28d9005be8436c71f81a324bc"
RAW_MEMBER = "chemosim-lab-M2OR-d616a44/M2OR_20230428.csv"
RAW_MEMBER_SHA256 = "f1ede01047060651631c5689452b881db4c2399254c46ba47f440b689f740f87"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
MAINLAND_2015_DOI = "10.1038/sdata.2015.2"  # = pyrfume archive mainland_2015


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_raw():
    """M2OR_20230428.csv from the committed Zenodo zip, both checksums verified."""
    assert sha256(RAW_ZIP) == RAW_ZIP_SHA256, "M2OR-v1.0.0.zip does not match the Zenodo file"
    with zipfile.ZipFile(RAW_ZIP) as z:
        data = z.read(RAW_MEMBER)
    assert hashlib.sha256(data).hexdigest() == RAW_MEMBER_SHA256
    return pd.read_csv(io.BytesIO(data), sep=";", dtype=str, keep_default_na=False)


def norm_doi(s):
    """'https://doi.org/10.x/y' or 'https://dx.doi.org/10.1126%2Fscisignal.2000016' -> bare DOI."""
    s = unquote(s.strip())
    return re.sub(r"^https?://(dx\.)?doi\.org/", "", s)


NUM = r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?"


def parse_value(s):
    """M2OR Value -> (relation, number).

    '1.5' -> ('=', 1.5); '>1500' -> ('>', 1500.0) (censored EC50: above the highest tested
    concentration); '<1000' -> ('<', 1000.0). Ranges ('0.3-1', Saito 2004 binned responses) and
    space-separated per-component lists (mixture EC50s, Pfister/pone.0267356) have no single
    number -> (None, None); they are kept verbatim in raw_value. Blank / 'n.d' -> (None, None).
    Anything else raises, so a new format in the raw file cannot slip through silently.
    """
    s = s.strip()
    if s in ("", "n.d"):
        return None, None
    m = re.fullmatch(f"([<>]?)({NUM})", s)
    if m:
        return (m.group(1) or "="), float(m.group(2))
    if re.fullmatch(f"{NUM}-{NUM}", s) or re.fullmatch(f">?{NUM}( {NUM})+", s):
        return None, None
    raise ValueError(f"unexpected M2OR Value {s!r}")


def ec50_log10_m(value, unit):
    """EC50 to log10(M). Only for units with an unambiguous molar meaning."""
    if value is None:
        return None
    if unit == "Log(M)":
        return value
    if unit == "uM":
        return math.log10(value * 1e-6) if value > 0 else None
    if unit == "M":
        return math.log10(value) if value > 0 else None
    return None  # 'Fold' (dilution of a mixture recombinate): no molar EC50


def conc_um(value, unit):
    """Single screening/max concentration in uM; multi-value strings (mixtures) stay raw only."""
    v = value.strip()
    if not v or " " in v:
        return None
    x = float(v)
    if unit == "uM":
        return x
    if unit == "mM":
        return x * 1000.0
    return None  # 'Fold' (4 rows, a mixture dilution): no molar concentration


def most_common(series):
    """Most frequent value; ties broken alphabetically (deterministic)."""
    vc = series.value_counts()
    top = vc[vc == vc.max()].index
    return sorted(top)[0]


def main():
    d = read_raw()
    d = d.apply(lambda c: c.str.strip())
    assert len(d) == 75050 and d["id"].is_unique
    # 'Unnamed' first column is the pandas row index of the release (0..n-1): redundant, dropped.
    # 'Norm_Foreign_Key' is empty in every row of the release: dropped.
    assert (d["Norm_Foreign_Key"] == "").all()

    cache = json.loads(CACHE.read_text())
    look = cache["lookups"]
    props = cache["properties"]

    # ---------------- stimuli & mixtures ----------------
    d["Stimulus"] = d["InChI Key"].where(d["InChI Key"] != "", d["canonicalSMILES"])
    assert (d["Stimulus"] != "").all()
    # M2OR compound class is a property of the molecule identifier (one class per key)
    assert (d.groupby("Stimulus")["Mixture"].nunique() == 1).all()

    mix_keys = sorted(d.loc[d["Mixture"] == "mixture", "Stimulus"].unique())
    mix_id = {k: f"M{i + 1}" for i, k in enumerate(mix_keys)}
    mix_rows = []
    for k in mix_keys:
        for j, ik in enumerate(k.split()):
            mix_rows.append({"Mixture": mix_id[k], "component": j + 1, "CID": look[ik]["cid"], "InChIKey": ik})
    mixtures = pd.DataFrame(mix_rows)
    mixtures["CID"] = mixtures["CID"].astype("Int64")
    mixtures = mixtures.set_index("Mixture")

    def joined(s):
        return ";".join(sorted({x for x in s if x}))

    g = d.groupby("Stimulus", sort=True)
    stimuli = pd.DataFrame({
        "name": g["Name"].agg(most_common),
        "compound_class": g["Mixture"].first(),  # M2OR: mono | sum of isomers | mixture
        "InChIKey": g["InChI Key"].first(),
        "SMILES": g["canonicalSMILES"].first(),
        "CAS": g["CAS"].agg(joined),
        "source_cid": g["CID"].agg(lambda s: ";".join(str(c) for c in sorted({int(float(x)) for x in s if x}))),
        "names_as_released": g["Name"].agg(lambda s: " | ".join(sorted(set(s)))),
        "n_experiments": g.size(),
    })
    stimuli.index.name = "Stimulus"
    cid = []
    for k, cls in zip(stimuli.index, stimuli["compound_class"]):
        cid.append(None if cls == "mixture" else look[k]["cid"])
    stimuli.insert(0, "CID", pd.array(cid, dtype="Int64"))
    stimuli.insert(1, "Mixture", [mix_id.get(k) for k in stimuli.index])
    stimuli.loc[stimuli["compound_class"] == "mixture", "InChIKey"] = ""  # list lives in mixtures.csv
    stimuli = stimuli.replace("", None)

    # ---------------- molecules ----------------
    used = sorted(set(stimuli["CID"].dropna().astype(int)) | set(mixtures["CID"].dropna().astype(int)))
    molecules = pd.DataFrame([props[str(c)] for c in used]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---------------- subjects (receptors) ----------------
    rcols = ["species", "Uniprot ID", "Sequence", "Mutation"]
    rec = d[rcols].drop_duplicates().sort_values(rcols).reset_index(drop=True)
    width = len(str(len(rec)))
    rec["Subject"] = [f"rec{i + 1:0{width}d}" for i in range(len(rec))]
    d = d.merge(rec, on=rcols, how="left", validate="many_to_one")
    gs = d.groupby("Subject", sort=True)
    subjects = pd.DataFrame({
        "gene_symbol": gs["Gene ID"].agg(most_common),
        "species": gs["species"].first(),
        "accession": gs["Uniprot ID"].first(),
        "variant": gs["Mutation"].first(),
        "sequence": gs["Sequence"].first(),
        "gene_ids_as_released": gs["Gene ID"].agg(lambda s: " | ".join(sorted(set(s)))),
        "n_experiments": gs.size(),
    })
    subjects.insert(3, "accession_db", subjects["accession"].map(lambda a: "UniProt" if a else ""))
    subjects = subjects.replace("", None)

    # ---------------- references ----------------
    d["reference_doi"] = d["DOI"].map(norm_doi)
    refs = d[["reference_doi", "Reference"]].drop_duplicates().sort_values(["reference_doi", "Reference"])
    refs = refs.reset_index(drop=True)
    refs.insert(0, "reference_id", [f"ref{i + 1:02d}" for i in range(len(refs))])
    d = d.merge(refs, on=["reference_doi", "Reference"], how="left", validate="many_to_one")
    references = refs.rename(columns={"Reference": "reference_as_released"}).set_index("reference_id")
    references["raw_doi"] = d.groupby("reference_id")["DOI"].agg(lambda s: " | ".join(sorted(set(s))))
    references["n_experiments"] = d.groupby("reference_id").size()
    references["in_mainland_2015"] = references["reference_doi"] == MAINLAND_2015_DOI

    # ---------------- measurements ----------------
    nd = d["Value"] == "n.d"
    assert (nd == (d["Unit"] == "n.d")).all()  # 'n.d' value always comes with 'n.d' unit
    parsed = [parse_value(v) for v in d["Value"]]
    relation = [r for r, _ in parsed]
    value = [v for _, v in parsed]
    unit = d["Unit"].where(~nd, "")
    ec50 = [ec50_log10_m(v, u) if p == "ec50" else None for v, u, p in zip(value, unit, d["Parameter"])]
    conc = [conc_um(v, u) for v, u in zip(d["Value_Screen"], d["Unit_Screen"])]

    phys = pd.DataFrame({
        "Stimulus": d["Stimulus"],
        "Subject": d["Subject"],
        "m2or_id": d["id"].astype(int),
        "responsive": d["Responsive"].map({"1": True, "0": False}),
        "parameter": d["Parameter"],
        "raw_value": d["Value"].where(~nd, ""),
        "value_relation": relation,
        "value": pd.array(value, dtype="Float64"),
        "value_unit": unit,
        "value_not_determined": nd,
        "ec50_log10_M": pd.array(ec50, dtype="Float64"),
        "concentration_uM": pd.array(conc, dtype="Float64"),
        "raw_concentration": d["Value_Screen"],
        "raw_concentration_unit": d["Unit_Screen"],
        "n_measurements": d["nbr_measurements"].astype(int),
        "measured_quantity": d["Type"],
        "cell_line": d["Cell_line"],
        "delivery": d["Delivery"],
        "assay": d["Assay"],
        "g_protein": d["Gprotein"],
        "co_transfection": d["Co_transfection"],
        "assay_system": d["Assay System"],
        "tag": d["Tag"],
        "reference_id": d["reference_id"],
        "reference_doi": d["reference_doi"],
        "reference_position": d["Reference Position"],
        "in_mainland_2015": d["reference_doi"] == MAINLAND_2015_DOI,
        "raw_name": d["Name"],
        "raw_cas": d["CAS"],
        "raw_cid": d["CID"].map(lambda c: str(int(float(c))) if c else ""),
        "raw_gene_id": d["Gene ID"],
    })
    assert phys["responsive"].notna().all()
    phys = phys.replace("", None).sort_values("m2or_id").set_index("Stimulus")

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    references.to_csv(HERE / "references.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
