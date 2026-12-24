#!/usr/bin/env python
"""Processing workflow for fonollosa_2016 (UCI #361 "Twin gas sensor arrays").

Regenerates every [processed] file in manifest.toml from the UCI zip, deterministically and
offline (molecules.csv comes from the frozen cids_cache.json; build it with build_cids_cache.py).

The raw zip (204 MB, 640 x ~4.3 MB text files, 2.77 GB unpacked) is too large to commit. It is read
from $FONOLLOSA_2016_RAW_DIR (default: ~/.cache/pyrfume/fonollosa_2016, outside the repo). If absent it is downloaded from UCI, and its
sha256 is always verified before use.

All arithmetic on sensor values is exact integer arithmetic on the source's two-decimal strings
(units of 0.01 kOhm and 0.01 s). Means are then rounded half-to-even to a fixed number of decimals
(documented in manifest.toml), so outputs do not depend on float summation order or platform.
"""
import hashlib
import json
import os
import re
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_NAME = "uci361_twin_gas_sensor_arrays.zip"
RAW_URL = "https://archive.ics.uci.edu/static/public/361/twin+gas+sensor+arrays.zip"
RAW_SHA256 = "e8801de3a98d3db2b48fccf0be4d681879a1441f5732ac6fbee1c48a05b49167"
RAW_SIZE = 204012393

# Gas codes in UCI file names (UCI #361 "Variable Information").
GASES = {"Ea": "ethanol", "CO": "carbon monoxide", "Ey": "ethylene", "Me": "methane"}
# Concentration step per level (ppm), UCI #361 page and paper Table 2: ethanol and ethylene
# 12.5-125 ppm, CO and methane 25-250 ppm, 10 levels each. File code F010..F100 = level 1..10
# (UCI example: B1_GEa_F040_R2 = ethanol 50 ppm, i.e. level 4 x 12.5).
STEP_PPM = {"Ea": 12.5, "Ey": 12.5, "CO": 25.0, "Me": 25.0}
# Gas cylinder strengths (paper Sec. 2.2): 1000 ppm CO and methane, 500 ppm ethylene and ethanol.
CYLINDER_PPM = {"Ea": 500, "Ey": 500, "CO": 1000, "Me": 1000}

# Sensors (UCI #361 page and paper Table 1): channel -> (Figaro model, mean heater voltage V).
CHANNELS = {0: ("TGS2611", 5.65), 1: ("TGS2612", 5.65), 2: ("TGS2610", 5.65), 3: ("TGS2602", 5.65),
            4: ("TGS2611", 5.00), 5: ("TGS2612", 5.00), 6: ("TGS2610", 5.00), 7: ("TGS2602", 5.00)}
# Days on which each unit (board) was tested (UCI #361 page; paper Table 3).
BOARD_DAYS = {1: "4;10;15;21", 2: "1;7;11;16", 3: "2;8;14;17", 4: "3;9", 5: "18;22"}

# Protocol (paper Sec. 2.3): 50 s baseline in air, 100 s gas exposure, 450 s purge = 600 s.
# Feature windows in units of 0.01 s, half-open [start, end).
WIN = {"baseline": (0, 5000), "exposure": (5000, 15000), "steady": (14000, 15000), "end": (59000, 60000)}

FNAME = re.compile(r"^data1/B([1-5])_G(Ea|CO|Ey|Me)_F(010|020|030|040|050|060|070|080|090|100)_R([1-4])\.txt$")
VAL = re.compile(r"^\d+\.\d\d$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def raw_zip():
    default = Path.home() / ".cache" / "pyrfume" / "fonollosa_2016"  # keep the 204 MB zip out of the repo
    if (HERE / RAW_NAME).exists():  # a copy placed here by hand is still used
        default = HERE
    path = Path(os.environ.get("FONOLLOSA_2016_RAW_DIR", default)) / RAW_NAME
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        print(f"downloading {RAW_URL} -> {path}")
        tmp = path.with_suffix(".part")
        urllib.request.urlretrieve(RAW_URL, tmp)
        tmp.rename(path)
    assert path.stat().st_size == RAW_SIZE, f"{path}: size {path.stat().st_size} != {RAW_SIZE}"
    assert sha256(path) == RAW_SHA256, f"{path}: sha256 mismatch"
    return path


def round_div(num, den, decimals):
    """Exact num/den (int arrays) rounded half-to-even to `decimals`, as fixed-point strings.

    Sensor sums are in units of 0.01 kOhm, so callers pass den = n_samples * 100 for kOhm means."""
    scale = 10 ** decimals
    num = np.asarray(num, dtype=object) * scale
    den = np.asarray(den, dtype=object)
    out = []
    for a, b in zip(np.ravel(num), np.ravel(np.broadcast_to(den, np.shape(num)))):
        q, r = divmod(int(a), int(b))
        if 2 * r > b or (2 * r == b and q % 2 == 1):
            q += 1
        sign = "-" if q < 0 else ""
        q = abs(q)
        out.append(f"{sign}{q // scale}.{q % scale:0{decimals}d}")
    return np.array(out, dtype=object).reshape(np.shape(num))


def fixed(v_hundredths):
    """Exact source value (int, units of 0.01) back to its two-decimal string."""
    return f"{v_hundredths // 100}.{v_hundredths % 100:02d}"


def parse(text):
    """Source text -> (t, R) int64 arrays in units of 0.01 s / 0.01 kOhm. Checks every field."""
    rows = [ln.split() for ln in text.splitlines() if ln.strip()]
    assert all(len(r) == 9 for r in rows), "expected 9 columns (time + 8 channels)"
    flat = [x for r in rows for x in r]
    assert all(VAL.match(x) for x in flat), "non two-decimal value"
    a = np.array([int(x.replace(".", "")) for x in flat], dtype=np.int64).reshape(-1, 9)
    return a[:, 0], a[:, 1:]


def window_sum(t, R, lo, hi):
    m = (t >= lo) & (t < hi)
    return R[m].sum(axis=0), int(m.sum()), m


def process(zpath):
    z = zipfile.ZipFile(zpath)
    names = sorted(n for n in z.namelist() if n.endswith(".txt"))
    assert len(names) == 640 and all(FNAME.match(n) for n in names), "unexpected file list"
    trials, feats, series = [], [], []
    for n in names:
        board, gas, fcode, rep = FNAME.match(n).groups()
        board, rep, level = int(board), int(rep), int(fcode) // 10
        stim = f"G{gas}_F{fcode}"
        trial = Path(n).stem
        t, R = parse(z.read(n).decode("ascii"))
        dt = np.diff(t)
        win = {k: window_sum(t, R, *v) for k, v in WIN.items()}
        assert all(w[1] > 0 for w in win.values()), f"{n}: empty feature window"
        exp_mask = win["exposure"][2]
        # Paper Sec. 4.3: "Methane data from Unit 5 were discarded" (acquisition issues, corrupted
        # signals). Kept here, flagged, not removed.
        excluded = board == 5 and gas == "Me"
        trials.append(dict(Trial=trial, Stimulus=stim, board=board, repetition=rep,
                           source_file=n, n_samples=len(t), t_first_s=fixed(int(t[0])),
                           t_last_s=fixed(int(t[-1])), n_nonincreasing_timestamps=int((dt <= 0).sum()),
                           n_steps_gt_0p01s=int((dt > 1).sum()),
                           n_baseline_samples=win["baseline"][1], n_exposure_samples=win["exposure"][1],
                           n_steady_samples=win["steady"][1], n_end_samples=win["end"][1],
                           paper_excluded_corrupted=excluded))
        b0, n0, _ = win["baseline"]
        bs, ns, _ = win["steady"]
        be, ne, _ = win["end"]
        rmin = R[exp_mask].min(axis=0)
        r0 = round_div(b0, n0 * 100, 4)
        rss = round_div(bs, ns * 100, 4)
        rend = round_div(be, ne * 100, 4)
        # ratios from exact sums: (bs/ns)/(b0/n0) = bs*n0/(b0*ns)
        ratio_ss = round_div(bs * n0, b0 * ns, 6)
        ratio_min = round_div(rmin * n0, b0, 6)
        for ch in range(8):
            feats.append(dict(Stimulus=stim, Subject=f"B{board}_CH{ch}", Trial=trial, board=board,
                              channel=ch, repetition=rep,
                              R0_baseline_kOhm=r0[ch], Rss_exposure_kOhm=rss[ch],
                              Rmin_exposure_kOhm=fixed(int(rmin[ch])), Rend_kOhm=rend[ch],
                              Rss_over_R0=ratio_ss[ch], Rmin_over_R0=ratio_min[ch],
                              paper_excluded_corrupted=excluded))
        # 1 Hz series: mean of all samples with k <= t < k+1 s, k = 0..599 (samples at t >= 600 s
        # are not binned; count in trials.csv via n_samples minus the bin counts).
        keep = t < 60000
        k = t[keep] // 100
        cnt = np.bincount(k, minlength=600)
        assert len(cnt) == 600 and (cnt > 0).all(), f"{n}: empty 1 s bin"
        # Exact integer sums per bin and channel (np.add.at on int64).
        sums = np.zeros((600, 8), dtype=np.int64)
        np.add.at(sums, k, R[keep])
        ser = pd.DataFrame(round_div(sums, cnt[:, None] * 100, 3),
                           columns=[f"R_kOhm_ch{ch}" for ch in range(8)])
        ser.insert(0, "n_samples", cnt)
        ser.insert(0, "time_s", np.arange(600))
        ser.insert(0, "Trial", trial)
        ser.insert(0, "Stimulus", stim)
        series.append(ser)
    trials = pd.DataFrame(trials).set_index("Trial")
    feats = pd.DataFrame(feats).set_index("Stimulus")
    series = pd.concat(series, ignore_index=True).set_index("Stimulus")
    return trials, feats, series


def stimuli_table():
    rows = []
    for gas in sorted(GASES):
        for level in range(1, 11):
            rows.append(dict(Stimulus=f"G{gas}_F{level * 10:03d}", name=GASES[gas],
                             concentration_ppmv=STEP_PPM[gas] * level, level=level,
                             diluent="dry air", cylinder_concentration_ppmv=CYLINDER_PPM[gas],
                             source_gas_code=gas, source_concentration_code=f"F{level * 10:03d}"))
    return pd.DataFrame(rows)


def main():
    cache = json.loads(CACHE.read_text())
    stimuli = stimuli_table()
    cid = {name: cache["lookups"][name]["cid"] for name in GASES.values()}
    stimuli.insert(1, "CID", stimuli["name"].map(cid).astype("Int64"))
    stimuli = stimuli.set_index("Stimulus").sort_index()

    used = sorted({int(c) for c in stimuli["CID"].dropna()})
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in used]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    subjects = pd.DataFrame([dict(Subject=f"B{b}_CH{ch}", board=b, channel=ch, model=m,
                                  manufacturer="Figaro", technology="MOX", heater_voltage_V=f"{v:.2f}",
                                  board_test_days=BOARD_DAYS[b])
                             for b in range(1, 6) for ch, (m, v) in CHANNELS.items()]).set_index("Subject")

    trials, feats, series = process(raw_zip())
    assert set(trials["Stimulus"]) == set(stimuli.index)
    assert len(trials) == 640 and len(feats) == 5120 and len(series) == 384000

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    trials.to_csv(HERE / "trials.csv", **CSV_KW)
    feats.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    series.to_csv(HERE / "physiology_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
