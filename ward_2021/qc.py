#!/usr/bin/env python
"""QC for ward_2021 (STANDARDS §13): counts, ranges, raw spot checks; writes qc_report.json. Offline."""
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
z = zipfile.ZipFile(HERE / "perceptual_data_zenodo5512006.zip")
raw = {n.split("/")[-1]: pd.read_csv(io.BytesIO(z.read(n)), header=None) for n in z.namelist() if n.endswith(".csv")}

check("n_stimuli_10", len(st) == 10, "README: 10 different essential oils")
check("n_participants_68", b1["Subject"].nunique() == 68, "README/Heliyon: sixty-eight participants")
check("n_pitch_participants_60", b2["Subject"].nunique() == 60, "README: pitch ratings only from sixty participants")
check("behavior_1_rows", len(b1) == 680, f"{len(b1)} = 68 x 10")
check("behavior_2_rows", len(b2) == 600, f"{len(b2)} = 60 x 10")
check("no_missing", not b1.isna().any().any() and not b2.isna().any().any(), "")
for c in ["shape_angularity_1_9", "texture_1_9", "pleasantness_1_9"]:
    v = b1[c]
    check(f"range_{c}", v.between(1, 9).all() and (v == v.round()).all(), f"integers {v.min()}-{v.max()}")
check("range_colour_L_star_0_100", b1["colour_L_star"].between(0, 100).all(), f"{b1.colour_L_star.min()}-{b1.colour_L_star.max()}")
check("range_colour_ab_star", b1[["colour_a_star", "colour_b_star"]].abs().le(128).all().all(),
      f"a* {b1.colour_a_star.min()}..{b1.colour_a_star.max()}, b* {b1.colour_b_star.min()}..{b1.colour_b_star.max()}")
check("range_pitch_20Hz_20kHz", b2["pitch_Hz"].between(20, 20000).all(), f"{b2.pitch_Hz.min()}-{b2.pitch_Hz.max()} Hz (slider 20 Hz - 20 kHz)")

# Scale-direction plausibility (informational; documented in manifest extra)
mean = b1.groupby("Stimulus")[["shape_angularity_1_9", "texture_1_9", "pleasantness_1_9"]].mean().round(2)
check("info_means_by_odour", True, mean.to_dict())

# Random spot checks: 10 cells per raw file vs processed tables
rng = np.random.default_rng(20261223)
order = st.sort_values("column_order_in_source")["Stimulus"].tolist()
files = {"shape.csv": "shape_angularity_1_9", "texture.csv": "texture_1_9", "pleasentness.csv": "pleasantness_1_9",
         "L.csv": "colour_L_star", "a.csv": "colour_a_star", "b.csv": "colour_b_star"}
ok = []
for f, col in files.items():
    for _ in range(10):
        i, j = rng.integers(0, 68), rng.integers(0, 10)
        v = b1[(b1.Stimulus == order[j]) & (b1.Subject == f"s{i + 1:02d}")][col].iloc[0]
        ok.append(np.isclose(v, raw[f].iat[i, j]))
check("spot_behavior_1", all(ok), f"{sum(ok)}/{len(ok)} cells (10 per raw file)")
ok = []
for _ in range(10):
    i, j = rng.integers(0, 60), rng.integers(0, 10)
    v = b2[(b2.Stimulus == order[j]) & (b2.Subject == f"p{i + 1:02d}")]["pitch_Hz"].iloc[0]
    ok.append(np.isclose(v, raw["pitch.csv"].iat[i, j]))
check("spot_behavior_2", all(ok), f"{sum(ok)}/10 cells")
check("column_means_match_raw", all(np.allclose(b1.groupby("Stimulus")[col].mean()[order].values, raw[f].mean().values)
                                    for f, col in files.items()), "per-odour means of every raw file reproduced")

report = {"archive": "ward_2021", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")
for c in checks:
    print(("PASS " if c["pass"] else "FAIL ") + c["check"], c["detail"])
