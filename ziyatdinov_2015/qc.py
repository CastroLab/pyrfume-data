#!/usr/bin/env python
"""QC for ziyatdinov_2015: reconcile processed tables with the raw UCI zip and the UCI page.

Writes qc_report.json next to this file. Run after main.py. Uses an independent parsing path
(csv text + Decimal) for the spot checks, not the pandas path used in main.py.
"""
import csv
import gzip
import hashlib
import io
import json
import random
import zipfile
from decimal import Decimal
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci308_gas_sensor_array_under_flow_modulation.zip"
SEED = 308

# Values quoted from https://archive.ics.uci.edu/dataset/308 (accessed 2026-12-23)
UCI_CLASS_COUNTS = {"eth-0.1": 6, "eth-0.3": 4, "eth-1": 5, "ace-0.1": 6, "ace-0.3": 6, "ace-1": 3,
                    "ace-0.1-eth-0.1": 4, "ace-0.1-eth-0.3": 5, "ace-0.3-eth-0.1": 5,
                    "ace-0.1-eth-1": 3, "ace-1-eth-0.1": 3, "air": 8}
UCI_BATCH_COUNTS = {"day-1-morning": 19, "day-2-afternoon": 10, "day-2-morning": 10,
                    "day-3-morning": 11, "day-4-afternoon": 8}

checks = []


def check(name, expected, observed, ok=None, note=""):
    ok = (expected == observed) if ok is None else bool(ok)
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": ok,
                   "note": note})


def main():
    h = hashlib.sha256(RAW_ZIP.read_bytes()).hexdigest()
    check("raw zip sha256", "7b062960dbef1a9e8aefc62bc7dbac09bdadb8cbb40793cf2b8e122da1862f90", h)

    z = zipfile.ZipFile(RAW_ZIP)
    feat_rows = list(csv.DictReader(io.TextIOWrapper(io.BytesIO(z.read("features.csv")), "utf-8")))
    with gzip.open(io.BytesIO(z.read("rawdata.csv.gz")), "rt", encoding="utf-8") as fh:
        raw_rows = list(csv.reader(fh))
    hdr, raw_rows = raw_rows[0], raw_rows[1:]

    st = pd.read_csv(HERE / "stimuli.csv")
    mx = pd.read_csv(HERE / "mixtures.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    sub = pd.read_csv(HERE / "subjects.csv")
    smp = pd.read_csv(HERE / "samples.csv")
    p1 = pd.read_csv(HERE / "physiology_1.csv", dtype={"value_dR_over_R0": str})
    p2 = pd.read_csv(HERE / "physiology_2.csv", dtype={"dR_over_R0_mean_1s": str})

    # --- counts vs UCI page
    check("samples (UCI '# Instances')", 58, len(smp))
    check("samples in features.csv", 58, len(feat_rows))
    check("raw lines = samples x sensors", 58 * 16, len(raw_rows))
    check("sensors (UCI: 16 MOX sensors)", 16, len(sub))
    check("time points per series (UCI: 7500 = 5 min x 25 Hz)", 7500, len(hdr) - 9)
    check("features per sample (UCI: 432)", 432, len(feat_rows[0]) - 7)
    check("UCI '# Features' 120432 = 120000 raw + 432", 120432, 16 * (len(hdr) - 9) + len(feat_rows[0]) - 7)
    check("stimuli = gas classes (UCI: 12)", 12, len(st))
    check("per-class sample counts (UCI table)", UCI_CLASS_COUNTS,
          smp["Stimulus"].value_counts().to_dict(),
          ok=smp["Stimulus"].value_counts().to_dict() == UCI_CLASS_COUNTS)
    check("per-batch sample counts (UCI table)", UCI_BATCH_COUNTS,
          smp["batch"].value_counts().to_dict(),
          ok=smp["batch"].value_counts().to_dict() == UCI_BATCH_COUNTS)
    check("exp range (UCI: 100-181)", [100, 181], [int(smp.exp.min()), int(smp.exp.max())])
    check("physiology_1 rows = 58 x 16 x 27", 58 * 16 * 27, len(p1))
    check("physiology_2 rows = 58 x 16 x 300", 58 * 16 * 300, len(p2))
    check("mixtures: 5 binary mixtures, 2 components each", {"n": 5, "sizes": [2]},
          {"n": int(mx.Mixture.nunique()), "sizes": sorted(set(mx.groupby("Mixture").size()))})
    conc = sorted(set(st.acetone_pct_v_v) | set(st.ethanol_pct_v_v))
    check("concentration levels vol.% (UCI: 0.1, 0.3, 1; 0 = absent)", [0.0, 0.1, 0.3, 1.0], conc)

    # --- normalisation: (R(t)-R0)/R0 with R0 = R(t1) implies dR_t1 == 0 everywhere
    t1 = {Decimal(r[9]) for r in raw_rows}
    check("dR_t1 == 0 for all 928 series (baseline normalisation)", [0], sorted(int(v) for v in t1))
    allv = np.array([float(v) for r in raw_rows for v in r[9:]])
    check("raw dR/R0 range", "within [-1, 10] (resistance ratio change)",
          [float(allv.min()), float(allv.max())], ok=allv.min() > -1 and allv.max() < 10)
    check("no missing values in raw (UCI: no missing values)", 0, int(np.isnan(allv).sum()))

    # --- spot checks, independent parsing path
    rng = random.Random(SEED)
    exp2sample = dict(zip(smp.exp.astype(str), smp["sample"]))
    p1i = p1.set_index(["sample", "raw_column"])["value_dR_over_R0"]
    bad = []
    for _ in range(25):
        r = rng.choice(feat_rows)
        col = rng.choice([c for c in r if c.startswith("S")])
        got = p1i[(exp2sample[r["exp"]], col)]
        if Decimal(got) != Decimal(r[col]):
            bad.append((r["exp"], col, r[col], got))
    check("physiology_1: 25 random cells == features.csv (Decimal)", [], bad)

    p2i = p2.set_index(["sample", "Subject", "t_start_s"])["dR_over_R0_mean_1s"]
    bad = []
    for _ in range(25):
        r = rng.choice(raw_rows)
        k = rng.randrange(300)
        mean = sum(Decimal(v) for v in r[9 + 25 * k: 9 + 25 * (k + 1)]) / 25
        got = Decimal(p2i[(int(r[1]), int(r[0]), k)])
        if got != mean:
            bad.append((r[1], r[0], k, str(mean), str(got)))
    check("physiology_2: 25 random 1-s bin means recomputed from rawdata (Decimal)", [], bad)

    # 5 random full rows of stimuli/samples vs raw attributes
    bad = []
    for r in rng.sample(feat_rows, 5):
        s = smp[smp.exp == int(r["exp"])].iloc[0]
        t = st[st.Stimulus == r["lab"]].iloc[0]
        if not (s.batch == r["batch"] and s.Stimulus == r["lab"] and s.gas_class == r["gas"]
                and float(t.acetone_pct_v_v) == float(r["ace_conc"])
                and float(t.ethanol_pct_v_v) == float(r["eth_conc"])):
            bad.append(r["exp"])
    check("samples/stimuli: 5 random samples match raw attributes", [], bad)

    # --- sensor index consistency between files: S<j>_max should track the raw maximum of sensor j
    rawmax = np.zeros((58, 16))
    smp_order = {int(s): i for i, s in enumerate(smp["sample"])}
    for r in raw_rows:
        rawmax[smp_order[int(r[1])], int(r[0]) - 1] = max(float(v) for v in r[9:])
    fmax = np.array([[float(fr[f"S{j}_max"]) for j in range(1, 17)] for fr in feat_rows])
    c = np.corrcoef(fmax.T, rawmax.T)[:16, 16:]
    diag = [float(round(c[j, j], 4)) for j in range(16)]
    check("S<j>_max vs raw max of sensor j: Pearson r across 58 samples (all >= 0.99)", ">= 0.99",
          min(diag), ok=min(diag) >= 0.99,
          note="max of low-pass filtered signal (features.csv) vs max of unfiltered series (rawdata)")
    mad = np.abs(fmax[:, :, None] - rawmax[:, None, :]).mean(axis=0)  # [j, k]
    check("for every j, raw sensor k=j is the closest match to S<j>_max (mean abs diff)",
          list(range(1, 17)), [int(k) + 1 for k in mad.argmin(axis=1)])
    rel = np.abs(fmax - rawmax) / np.maximum(np.abs(rawmax), 1e-3)
    check("S<j>_max within 10% of raw max for samples with raw max > 0.05", "<= 0.10",
          float(round(rel[rawmax > 0.05].max(), 4)), ok=rel[rawmax > 0.05].max() <= 0.10)

    # --- molecules
    expect = {180: ("CC(=O)C", "acetone"), 702: ("CCO", "ethanol")}
    obs = {int(r.CID): (r.IsomericSMILES, r.name) for r in mol.itertuples()}
    check("molecules: CIDs and SMILES (acetone 180 CC(=O)C, ethanol 702 CCO)",
          {str(k): list(v) for k, v in expect.items()}, {str(k): list(v) for k, v in obs.items()})
    pure = st.dropna(subset=["CID"])
    check("pure stimuli map to the named analyte", True,
          bool(all(obs[int(r.CID)][1] == r.name for r in pure.itertuples())))

    report = {"archive": "ziyatdinov_2015", "seed": SEED,
              "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"], "->", c["observed"])
    print(f"{report['n_pass']}/{report['n_checks']} checks pass")


if __name__ == "__main__":
    main()
