#!/usr/bin/env python
"""Processing workflow for morlein_2016.

Mörlein D, Trautmann (now Mörlein) J, Gertheiss J, Meier-Dinkel L, Fischer J, Eynck HJ, Heres L,
Looft C, Tholen E (2016). Interaction of skatole and androstenone in the olfactory perception of
boar taint. J Agric Food Chem 64:4556-4565. Data: Zenodo 10.5281/zenodo.4869352 (CC-BY-4.0).

Back-fat samples from 1,031 entire male pig carcasses, each sniffed by trained assessors and scored
for deviation from normal smell (0 = untainted ... 5 = strongly tainted); androstenone and skatole
contents (ppm) measured by GC-MS. Regenerates every [processed] file from dtR.csv / dtM.csv.
Deterministic and offline (CIDs from cids_cache.json, built with tools/pubchem_bulk.py).
"""
import hashlib
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = {
    "dtR.csv": "cc5dd0a6c6bfbdf684d01c96c643bdd5a7e8a41f0fc07f00900957f5395d7865",
    "dtM.csv": "42f7de768b7af0330f18b23745ebe826fffeada2455603d81249e4f5e8097b60",
}
# Source compound names (Zenodo description: "androstenone content (in ppm)", "skatole content (in ppm)")
COMPOUNDS = {"andro": "androstenone", "skatol": "skatole"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    for name, digest in RAW.items():
        assert sha256(HERE / name) == digest, f"sha256 mismatch for {name}"
    r = pd.read_csv(HERE / "dtR.csv")
    m = pd.read_csv(HERE / "dtM.csv")
    cache = json.loads((HERE / "cids_cache.json").read_text())
    cid = {}
    for col, nm in COMPOUNDS.items():
        hit = cache["lookups"][nm]
        assert hit["cid"] is not None and len(hit["candidates"]) == 1, nm
        cid[col] = hit["cid"]

    # Compound contents are per product; they must agree between dtR rows and dtM.
    per_prod = r.groupby("product")[["andro", "skatol"]].agg(["min", "max"])
    for col in ("andro", "skatol"):
        assert (per_prod[(col, "min")] == per_prod[(col, "max")]).all()
    chk = r.groupby("product")[["andro", "skatol"]].first().join(m.set_index("product"), rsuffix="_m")
    assert ((chk.andro - chk.andro_m).abs() < 1e-12).all() and ((chk.skatol - chk.skatol_m).abs() < 1e-12).all()

    # molecules.csv: the two quantified compounds
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in sorted(cid.values())]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # stimuli.csv: one row per fat sample (source product id); each sample is also a mixture whose
    # *partial* composition (the two quantified compounds) is in mixtures.csv.
    st = m[["product"]].rename(columns={"product": "Stimulus"}).copy()
    st["Mixture"] = st["Stimulus"]
    st["name"] = "boar fat sample " + st["Stimulus"].astype(str)
    st["stimulus_type"] = "pig fat sample (entire male carcass)"
    st["composition"] = "partial: only androstenone and skatole quantified (GC-MS); matrix = pig fat"
    st = st.sort_values("Stimulus").set_index("Stimulus")

    mix = []
    for col, nm in COMPOUNDS.items():
        mix.append(pd.DataFrame({"Mixture": m["product"], "CID": cid[col], "name": nm,
                                 "concentration_ppm": m[col], "solvent": "pig fat"}))
    mix = pd.concat(mix).sort_values(["Mixture", "CID"]).set_index("Mixture")

    # behavior_1.csv: individual ratings. Some assessors rated some samples twice (139 samples have
    # 20 ratings); rep numbers repeated ratings of the same assessor x sample in file order (the
    # source does not give presentation order).
    b = r.rename(columns={"product": "Stimulus", "rater": "Subject", "dev": "deviation_score_0_5"})
    b["rep"] = b.groupby(["Stimulus", "Subject"]).cumcount() + 1
    b = b[["Stimulus", "Subject", "rep", "deviation_score_0_5"]]
    b = b.sort_values(["Stimulus", "Subject", "rep"], kind="mergesort").set_index("Stimulus")

    # behavior_2.csv: panel mean per sample as released (dtM.csv mdev)
    b2 = m[["product", "mdev"]].rename(columns={"product": "Stimulus", "mdev": "mean_deviation_score_0_5"})
    b2 = b2.sort_values("Stimulus").set_index("Stimulus")

    subjects = pd.DataFrame({"Subject": sorted(r["rater"].unique())})
    subjects["role"] = "trained sensory assessor"
    subjects = subjects.set_index("Subject")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mix.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
