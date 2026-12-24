#!/usr/bin/env python
"""Processing workflow for lobmaier_2018 (Lobmaier, Fischbacher, Wirthmüller & Knoch 2018,
"The scent of attractiveness: levels of reproductive hormones explain individual differences in
women's body odour", Proc R Soc B 285:20181520; data Zenodo 4965736, CC0).

Regenerates every [processed] file in manifest.toml from Lobmaier_Data.xlsb. The xlsb is NOT
committed (it holds HLA genotypes of all participants; see Privacy): main.py downloads it from
Zenodo into a cache outside the repository ($PYRFUME_RAW_CACHE/lobmaier_2018, default
~/.cache/pyrfume-raw/lobmaier_2018) if absent and verifies size + sha256. Deterministic; no molecules.

Extra dependency: pyxlsb (justified: the only released file is an Excel binary workbook, which pandas
reads only with engine="pyxlsb").

Design (paper §2): 28 women (odour donors) wore cotton axillary pads at peak fertility; 55 men
(after 2 exclusions) rated all 28 body odours (left-arm pads for half of the raters, right-arm pads
for the other half) for attractiveness on a 0-100 visual analogue scale, 14 women per session, two
sessions a week apart; 'I cannot smell the sample' -> no rating (Not_perceivable = 1). Saliva hormones:
donors oestradiol, progesterone, testosterone (pg/ml) and cortisol (nmol/l); raters testosterone
(pg/ml), one value per rater x session in the file.

Privacy: the 24 raw HLA allele columns (Donor_HLA_*, Rater_HLA_*: genotypes) are dropped. Kept: the
per-pair HLA similarity scores and the donor homozygosity count (derived, not genotypes). log_*
columns are dropped (log10 of the kept hormone columns; verified).
"""
import hashlib
import os
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = {"name": "Lobmaier_Data.xlsb",
       "url": "https://zenodo.org/records/4965736/files/Lobmaier_Data.xlsb?download=1",
       "sha256": "67720bd9ae3751af57171e3cf0fb23cef5ac460f35046bdcaa3b18ff0af3cb61", "size_bytes": 89920}
HLA_SIM = {"HLA_Similarity_A": "hla_similarity_a", "HLA_Similarity_B": "hla_similarity_b",
           "HLA_Similarity_C": "hla_similarity_c", "HLA_Similarity_DRB1": "hla_similarity_drb1",
           "HLA_Similarity_DQA1": "hla_similarity_dqa1", "HLA_Similarity_DQB1": "hla_similarity_dqb1",
           "SUM_HLA-Similarity": "hla_similarity_sum"}


def fetch():
    cache = Path(os.environ.get("PYRFUME_RAW_CACHE", Path.home() / ".cache" / "pyrfume-raw")) / HERE.name
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / RAW["name"]
    if not path.exists():
        print(f"downloading {RAW['url']}", file=sys.stderr)
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(RAW["url"], timeout=120) as r:
            tmp.write_bytes(r.read())
        tmp.replace(path)
    data = path.read_bytes()
    if len(data) != RAW["size_bytes"] or hashlib.sha256(data).hexdigest() != RAW["sha256"]:
        raise SystemExit(f"{path}: size/sha256 mismatch with manifest; delete it and re-run")
    return path


def main():
    x = pd.read_excel(fetch(), engine="pyxlsb", sheet_name="BodyOdour&Homrones_Data")
    assert len(x) == 1540 and not x.duplicated(["Subject_ID", "Donor"]).any()
    for h in ["C", "T", "P", "E"]:  # log_* columns are log10 of the raw ones: dropped as redundant
        assert np.allclose(np.log10(x[f"Donor_{h}"]), x[f"log_Donor_{h}"])
    assert np.allclose(np.log10(x["Rater_T"]), x["log_Rater_T"])
    # no rating whenever the rater chose 'I cannot smell the sample'
    assert x.loc[x.Not_perceivable == 1, "Attractiveness Rating"].isna().all()
    assert x.loc[x.Not_perceivable == 0, "Attractiveness Rating"].notna().all()

    donor_cols = ["Donor_Age", "Donor_E", "Donor_P", "Donor_T", "Donor_C", "Donor_homozygosity"]
    d = x.groupby("Donor")[donor_cols]
    assert (d.nunique(dropna=False) == 1).all().all()
    st = d.first().reset_index().rename(columns={
        "Donor": "Stimulus", "Donor_Age": "donor_age_years", "Donor_E": "donor_oestradiol_pg_ml",
        "Donor_P": "donor_progesterone_pg_ml", "Donor_T": "donor_testosterone_pg_ml",
        "Donor_C": "donor_cortisol_nmol_l", "Donor_homozygosity": "donor_hla_homozygous_loci"})
    st.insert(1, "name", "axillary body odour pad (woman, peak fertility)")
    st.insert(2, "stimulus_type", "human body odour (axillary pad)")
    st["donor_age_years"] = st["donor_age_years"].astype(int)
    st["donor_hla_homozygous_loci"] = st["donor_hla_homozygous_loci"].astype(int)
    st.sort_values("Stimulus").set_index("Stimulus").to_csv(HERE / "stimuli.csv", **CSV_KW)

    r = x.groupby("Subject_ID")[["Rater_Age", "Pad_left_right"]]
    assert (r.nunique() == 1).all().all()
    sj = r.first().reset_index().rename(columns={"Subject_ID": "Subject", "Rater_Age": "age_years",
                                                  "Pad_left_right": "pad_side_rated"})
    sj["age_years"] = sj["age_years"].astype(int)
    sj["sex"] = "male"  # paper §2(a): all raters were men
    sj.sort_values("Subject").set_index("Subject").to_csv(HERE / "subjects.csv", **CSV_KW)

    b = pd.DataFrame({
        "Stimulus": x["Donor"], "Subject": x["Subject_ID"], "pad_side": x["Pad_left_right"],
        "attractiveness_0_100": x["Attractiveness Rating"].astype("Int64"),
        "not_perceivable": x["Not_perceivable"].astype(int).astype(bool),
        "rater_testosterone_pg_ml": x["Rater_T"],
    })
    for src, col in HLA_SIM.items():
        b[col] = x[src].astype("Int64")
    b.sort_values(["Stimulus", "Subject"]).set_index("Stimulus").to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
