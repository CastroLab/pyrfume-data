#!/usr/bin/env python
"""QC for hsu_2020: counts, ranges, v1 (paper) reconciliation, spot checks, privacy -> qc_report.json."""
import glob
import json
import os
import urllib.request
from pathlib import Path

import pandas as pd

import main as M

HERE = Path(__file__).resolve().parent
V1_URL = ("https://raw.githubusercontent.com/CMU-CREATE-Lab/smell-pittsburgh-prediction/"
          "417b289f7db0e3f9ad9359e95b606bf487c91aef/dataset/v1/smell_raw.csv")
V1_SHA256 = "b3df7dc047ea3ab5037af8b1aa2e7a955105d3189536b9e911b33bc46279683f"
V1_ZIPS = [15221, 15218, 15222, 15219, 15201, 15224, 15213, 15232, 15206, 15208, 15217, 15207, 15260, 15104]
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


def fetch_v1():
    cache = Path(os.environ.get("PYRFUME_RAW_CACHE",
                                Path.home() / ".cache" / "pyrfume-data" / "hsu_2020"))
    path = cache / "v1_smell_raw.csv"
    if not path.exists():
        urllib.request.urlretrieve(V1_URL, path)
    assert M.sha256(path) == V1_SHA256
    return path


def main():
    raw = pd.read_csv(M.fetch_raw())
    st = pd.read_csv(HERE / "stimuli.csv")
    files = sorted(glob.glob(str(HERE / "behavior_*.csv")))
    b = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)

    check("n_stimuli_1", len(st) == 1)
    check("n_reports_116100", len(b) == len(raw) == 116100, f"{len(b)} vs raw {len(raw)}")
    check("report_ids_unique_sequential", b["report"].tolist() == list(range(1, len(b) + 1)))
    check("files_le_50MB", all(os.path.getsize(f) <= 50 * 2**20 for f in files),
          {Path(f).name: os.path.getsize(f) for f in files})
    check("range_smell_value_1_5", b["smell_value_1_5"].between(1, 5).all(),
          b["smell_value_1_5"].value_counts().sort_index().to_dict())
    check("smell_value_dist_equals_raw", (b["smell_value_1_5"].value_counts().sort_index()
                                         == raw["smell_value"].value_counts().sort_index()).all())
    check("time_range", True, f"{b.time_utc.min()} to {b.time_utc.max()}")
    check("has_desc_equals_raw", b["has_smell_description"].sum() ==
          (raw["smell_description"].fillna("").str.strip() != "").sum(), int(b["has_smell_description"].sum()))
    blank_ok = b.loc[~b.has_smell_description, [c for c in b if c.startswith("desc_")]].isna().all().all()
    check("desc_flags_blank_without_text", blank_ok)

    # v1 (the paper's dataset) reconciliation
    v1 = pd.read_csv(fetch_v1())
    win = (raw.EpochTime >= v1.EpochTime.min()) & (raw.EpochTime <= v1.EpochTime.max())
    n = int((win & raw.zipcode.isin(V1_ZIPS)).sum())
    check("paper_v1_reports", abs(n - len(v1)) <= 10,
          f"v2.2 reports in v1 window and v1 zipcodes: {n}; v1 file (paper): {len(v1)}")
    mm = raw[win].merge(v1[["EpochTime", "zipcode", "smell_value"]], on=["EpochTime", "zipcode"], suffixes=("", "_v1"))
    check("info_v1_value_agreement", True,
          f"{len(mm)} reports match v1 on (EpochTime, zipcode); smell_value agrees for {(mm.smell_value == mm.smell_value_v1).mean():.4f}")

    # Spot checks: 5 random reports vs raw
    ok, det = True, []
    for _, r in b.sample(5, random_state=0).iterrows():
        s = raw.iloc[r.report - 1]
        t = pd.to_datetime(s.EpochTime, unit="s", utc=True).strftime("%Y-%m-%dT%H:%M:%SZ")
        g = f"{round(s.skewed_latitude * 10) / 10:.1f}"
        sulf = (pd.notna(s.smell_description) and
                bool(pd.Series([s.smell_description]).str.contains(M.DESC_KEYWORDS["sulfur_rotten_egg"], case=False).iloc[0]))
        ok &= (t == r.time_utc and s.smell_value == r.smell_value_1_5
               and (pd.isna(r.grid_lat_0p1deg) or f"{r.grid_lat_0p1deg:.1f}" == g)
               and (pd.isna(r.desc_sulfur_rotten_egg) or bool(r.desc_sulfur_rotten_egg) == sulf))
        det.append(f"report {r.report}: {r.time_utc}/{t} value {r.smell_value_1_5}/{s.smell_value} "
                   f"lat {r.grid_lat_0p1deg}/{s.skewed_latitude:.6f} sulfur {r.desc_sulfur_rotten_egg}/{sulf}")
    check("spot_behavior", ok, "; ".join(det))
    # Keyword sanity: most frequent descriptions map to the expected category
    for text, col in [("industrial", "desc_industrial"), ("rotten eggs", "desc_sulfur_rotten_egg"),
                      ("woodsmoke", "desc_woodsmoke"), ("sewage", "desc_sewage"), ("diesel exhaust", "desc_exhaust_diesel")]:
        idx = raw.index[raw.smell_description.fillna("").str.strip().str.lower() == text]
        check(f"keyword_{col}", b.loc[idx, col].all() and len(idx) > 0, f"{len(idx)} reports '{text}'")

    # Privacy
    check("privacy_no_zipcode_or_text_columns",
          not {"zipcode", "smell_description", "feelings_symptoms", "additional_comments",
               "skewed_latitude", "skewed_longitude"} & set(b.columns))
    texts = set(pd.concat([raw.smell_description, raw.feelings_symptoms, raw.additional_comments]).dropna().str.strip())
    texts -= set(M.SMELL_VALUE_TEXT.values()) | {"True", "False", "ambient_odor_report"}
    obj = [c for c in b.columns if b[c].dtype == object or str(b[c].dtype) == "str"]
    hits = {c: int(b[c].astype(str).isin(texts).sum()) for c in obj}
    check("privacy_no_free_text_values", sum(hits.values()) == 0, hits)
    cells = (b.grid_lat_0p1deg.astype(str) + "," + b.grid_lon_0p1deg.astype(str))[b.grid_lat_0p1deg.notna()]
    check("privacy_grid_k_min_10", cells.value_counts().min() >= M.K_MIN,
          f"{cells.nunique()} cells, min {cells.value_counts().min()} reports; blanked {int(b.grid_lat_0p1deg.isna().sum())}")

    rep = {"archive": "hsu_2020", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks),
           "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({k: rep[k] for k in ("n_checks", "n_pass")}))
    for c in checks:
        if not c["pass"]:
            print("FAIL", c)


if __name__ == "__main__":
    main()
