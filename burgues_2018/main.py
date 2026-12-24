#!/usr/bin/env python
"""Processing workflow for burgues_2018 (UCI #487 "Gas sensor array temperature modulation").

14 temperature-modulated MOX sensors (7 Figaro TGS 3870-A04, 7 FIS SB-500-12) exposed to
carbon monoxide (0-20 ppm) in humid synthetic air; 13 experiments ("measurement days") of
101 x 15-min steps each (1 cleaning step + 100 CO/humidity steps), sampled at ~3.5 Hz.

Raw data (UCI zip, 183 MB) are NOT committed (> 50 MB, STANDARDS §11). They are read from
$BURGUES_2018_RAW_DIR (default ~/.cache/pyrfume/burgues_2018); if the zip is absent it is
downloaded from UCI, and its sha256 is verified in every case. The zip contains README.txt and an
inner zip with 13 CSV files (one per experiment, named by start time yyyymmdd_HHMMSS), each with
20 columns: Time (s), CO (ppm), Humidity (%r.h.), Temperature (C), Flow rate (mL/min),
Heater voltage (V), R1..R14 (MOhm).

Derived tables (all deterministic, numpy reductions only, no randomness):
  experiments.csv   one row per raw file
  steps.csv         one row per 15-min step (step 0 = initial cleaning, steps 1-100 = CO set points)
  cycles.csv        one row per heater-modulation cycle (rising edge of the heater pulse to the next)
  physiology_1/2    per cycle x sensor resistance features (1 = Figaro R1-R7, 2 = FIS R8-R14)
  physiology_3/4    every 10th raw sample of every file, all 20 raw columns (3 = experiments
                    1-7, 4 = experiments 8-13), documented deterministic downsample

Runs offline when the raw zip is present (CO properties come from cids_cache.json).
"""
import hashlib
import io
import json
import os
import sys
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_DIR = Path(os.environ.get("BURGUES_2018_RAW_DIR", "~/.cache/pyrfume/burgues_2018")).expanduser()
RAW_NAME = "gas+sensor+array+temperature+modulation.zip"
RAW_URL = "https://archive.ics.uci.edu/static/public/487/gas+sensor+array+temperature+modulation.zip"
RAW_SHA256 = "cb5ce4a6af1a51b933d1979952d7845f0e9baac54e15a81a1e3599e8b85905d4"
RAW_SIZE = 183298753
INNER_ZIP = "gas-sensor-array-temperature-modulation.zip"

RAW_COLS = ["Time (s)", "CO (ppm)", "Humidity (%r.h.)", "Temperature (C)", "Flow rate (mL/min)",
            "Heater voltage (V)"] + [f"R{i} (MOhm)" for i in range(1, 15)]
COLS = ["t_s", "co_ppm", "rh_pct", "temp_C", "flow_mL_min", "heater_V"] + [f"R{i}_MOhm" for i in range(1, 15)]
R_COLS = COLS[6:]

# UCI/README: "10 experimental concentrations uniformly distributed in the range 0-20 ppm".
# The CO column holds the set point (2 decimals) with 3-4 linearly interpolated samples at each
# change; these are the 10 steady-state values found in every file (asserted below).
CO_LEVELS = [0.0, 2.22, 4.44, 6.67, 8.89, 11.11, 13.33, 15.56, 17.78, 20.0]
STEP_S = 900.0          # README: "released in random order ... for 15 min each"
N_STEPS = 100           # README: "Each experiment consisted on 100 measurements"
CHANGE_GROUP_S = 10.0   # CO changes closer than this belong to one set-point transition
POST_MAX_S = 60.0       # a transition this close to the end of a file starts the "post" segment
HEATER_THRESHOLD_V = 0.55  # midpoint of the 0.2 V / 0.9 V heater levels
DOWNSAMPLE = 10         # physiology_3/4 keep raw rows with (row index within file) % 10 == 0

# Sensors: README "Resistance values R1-R7 correspond to FIGARO TGS 3870 A-04 sensors, whereas
# R8-R14 correspond to FIS SB-500-12 units."
SENSORS = ([("Figaro Engineering", "TGS 3870-A04")] * 7) + ([("FIS", "SB-500-12")] * 7)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_raw():
    path = RAW_DIR / RAW_NAME
    if not path.exists():
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        print(f"downloading {RAW_URL} ({RAW_SIZE / 1e6:.0f} MB) -> {path}", file=sys.stderr)
        tmp = path.with_suffix(".part")
        urllib.request.urlretrieve(RAW_URL, tmp)
        tmp.rename(path)
    if path.stat().st_size != RAW_SIZE or sha256(path) != RAW_SHA256:
        raise RuntimeError(f"{path}: size/sha256 mismatch with manifest")
    return path


def read_experiments(path):
    """Yield (experiment number, file name, DataFrame) in file-name (chronological) order."""
    with zipfile.ZipFile(path) as outer:
        inner = zipfile.ZipFile(io.BytesIO(outer.read(INNER_ZIP)))
    names = sorted(n for n in inner.namelist() if n.endswith(".csv"))
    assert len(names) == 13, names
    for k, name in enumerate(names, start=1):
        with inner.open(name) as fh:
            df = pd.read_csv(fh, float_precision="round_trip")
        assert list(df.columns) == RAW_COLS, (name, list(df.columns))
        df.columns = COLS
        assert not df.isna().any().any(), name
        yield k, name, df


def segment_steps(t, co):
    """Return step start indices for one file: step 0 = cleaning, 1..100 = CO steps, and, when
    the file ends with a final set-point change (every file does: CO -> 0 ppm a few seconds before
    the end), step 101 = the short "post" segment after it (len 102).

    Boundaries are the first sample of each CO set-point transition. Consecutive steps with the
    same set point produce no transition; such gaps (~n x 900 s) are split into n equal-duration
    steps on the running-maximum time axis (robust to the one backward time jump in the data).
    """
    tm = np.maximum.accumulate(t)
    ch = np.flatnonzero(np.diff(co) != 0) + 1
    starts = [ch[0]] + [c for p, c in zip(ch[:-1], ch[1:]) if tm[c] - tm[p] > CHANGE_GROUP_S]
    t_end = tm[-1] + np.median(np.diff(t))
    post = None
    if t_end - tm[starts[-1]] < POST_MAX_S:  # final transition at the very end of the file
        post = starts.pop()
        t_end = tm[post]
    bounds = [0, starts[0]]  # step 0 = cleaning, until the first transition
    edges = list(starts) + [None]
    for a, b in zip(edges[:-1], edges[1:]):
        tb = tm[b] if b is not None else t_end
        n = int(round((tb - tm[a]) / STEP_S))
        assert n >= 1 and abs((tb - tm[a]) - n * STEP_S) < 15 * n, (a, b, tb - tm[a])
        for j in range(1, n):
            bounds.append(int(np.searchsorted(tm, tm[a] + j * (tb - tm[a]) / n)))
        if b is not None:
            bounds.append(b)
    assert len(bounds) == N_STEPS + 1, len(bounds)
    if post is not None:
        bounds.append(post)
    assert all(x < y for x, y in zip(bounds[:-1], bounds[1:]))
    return np.array(bounds)


def process_file(k, name, df, stim_of_level):
    n = len(df)
    t = df["t_s"].to_numpy()
    co = df["co_ppm"].to_numpy()
    hv = df["heater_V"].to_numpy()
    R = df[R_COLS].to_numpy()
    dt = np.diff(t)

    # ---- steps
    b = segment_steps(t, co)
    ends = np.r_[b[1:], n]
    step_of = np.repeat(np.arange(len(b)), ends - b)
    steps = []
    for s, (i0, i1) in enumerate(zip(b, ends)):
        # set point = the most frequent CO value in the step (transition samples are a handful)
        # (the short "post" segment, mostly transition samples, takes its final value)
        vals, cnt = np.unique(co[i0:i1], return_counts=True)
        level = float(vals[np.argmax(cnt)]) if s <= N_STEPS else float(co[i1 - 1])
        assert level in stim_of_level, (name, s, level)
        assert s > N_STEPS or cnt.max() > 0.95 * (i1 - i0), (name, s)
        steps.append(dict(experiment=k, step=s, phase="cleaning" if s == 0 else ("post" if s > N_STEPS else "co_exposure"),
                          Stimulus=stim_of_level[level], co_ppm=level, first_sample=int(i0),
                          n_samples=int(i1 - i0), t_start_s=t[i0], t_end_s=t[i1 - 1],
                          rh_pct_mean=round(float(df["rh_pct"].iloc[i0:i1].mean()), 4),
                          rh_pct_min=df["rh_pct"].iloc[i0:i1].min(), rh_pct_max=df["rh_pct"].iloc[i0:i1].max(),
                          temp_C_mean=round(float(df["temp_C"].iloc[i0:i1].mean()), 4),
                          flow_mL_min_mean=round(float(df["flow_mL_min"].iloc[i0:i1].mean()), 4)))
    steps = pd.DataFrame(steps)

    # ---- heater cycles: rising edge of the 0.9 V pulse to the next rising edge
    hi = hv > HEATER_THRESHOLD_V
    on = np.flatnonzero(hi[1:] & ~hi[:-1]) + 1
    c0, c1 = on[:-1], on[1:]
    nc = len(c0)
    lens = c1 - c0
    n_high = np.add.reduceat(hi.astype(np.int64), on)[:nc]
    # a regular cycle has a single contiguous high run at its start
    contiguous = np.array([hi[a:a + h].all() and not hi[a + h:e].any() for a, h, e in zip(c0, n_high, c1)])
    first_low = c0 + n_high
    duration = t[c1] - t[c0]
    high_dur = t[first_low] - t[c0]
    bad_dt = (dt <= 0) | (dt > 1.0)          # backward time jump or sampling gap
    bad_cum = np.r_[0, np.cumsum(bad_dt)]
    time_ok = (bad_cum[c1] - bad_cum[c0]) == 0
    co_const = np.array([(co[a:e] == co[a]).all() for a, e in zip(c0, c1)])

    # reduceat over the full edge list `on` gives segments [on[i], on[i+1]) = [c0[i], c1[i]);
    # the trailing segment (after the last edge, an incomplete cycle) is dropped by [:nc].
    def seg_mean(x, idx_a, idx_b):
        s = np.add.reduceat(x, on, axis=0)[:nc]
        cnt = (idx_b - idx_a).reshape((-1,) + (1,) * (x.ndim - 1))
        return s / cnt

    hv_high = np.array([hv[a:a + h].mean() for a, h in zip(c0, n_high)])
    hv_low = np.array([hv[a + h:e].mean() if e > a + h else np.nan for a, h, e in zip(c0, n_high, c1)])
    cyc = pd.DataFrame(dict(
        experiment=k,
        step=step_of[c0],
        Stimulus=steps["Stimulus"].to_numpy()[step_of[c0]],
        first_sample=c0,
        n_samples=lens,
        n_samples_high=n_high,
        t_start_s=t[c0],
        duration_s=np.round(duration, 4),
        high_duration_s=np.round(high_dur, 4),
        cycle_type=np.where(duration < 22.5, "20s", "25s"),
        heater_V_high_mean=np.round(hv_high, 5),
        heater_V_low_mean=np.round(hv_low, 5),
        co_ppm_start=co[c0],
        co_constant=co_const,
        rh_pct_mean=np.round(seg_mean(df["rh_pct"].to_numpy(), c0, c1), 4),
        temp_C_mean=np.round(seg_mean(df["temp_C"].to_numpy(), c0, c1), 4),
        flow_mL_min_mean=np.round(seg_mean(df["flow_mL_min"].to_numpy(), c0, c1), 4),
        flow_mL_min_min=np.minimum.reduceat(df["flow_mL_min"].to_numpy(), on)[:nc],
        time_ok=time_ok,
    ))
    cyc["regular"] = (contiguous & time_ok & (duration >= 19.5) & (duration <= 25.5)
                      & (high_dur >= 4.5) & (high_dur <= 5.5))

    # per cycle x sensor resistance features
    feats = dict(
        r_mean_MOhm=np.round(seg_mean(R, c0, c1), 5),
        r_min_MOhm=np.minimum.reduceat(R, on, axis=0)[:nc],
        r_max_MOhm=np.maximum.reduceat(R, on, axis=0)[:nc],
        r_end_high_MOhm=R[first_low - 1],   # last sample of the 0.9 V pulse
        r_end_low_MOhm=R[c1 - 1],           # last sample of the 0.2 V phase (end of cycle)
    )

    # downsampled series
    ds = df.iloc[::DOWNSAMPLE].copy()
    ds.insert(0, "sample", ds.index.to_numpy())
    ds.insert(0, "step", step_of[ds.index.to_numpy()])
    ds.insert(0, "experiment", k)
    ds.insert(0, "Stimulus", steps["Stimulus"].to_numpy()[step_of[ds.index.to_numpy()]])

    exp = dict(experiment=k, file=name, start_local=pd.to_datetime(name[:15], format="%Y%m%d_%H%M%S").isoformat(),
               n_samples=n, t_last_s=t[-1], n_steps=len(steps), n_cycles=nc,
               n_cycles_regular=int(cyc["regular"].sum()),
               n_backward_time_steps=int((dt <= 0).sum()), n_gaps_over_1s=int((dt > 1.0).sum()),
               n_samples_downsampled=len(ds))
    return exp, steps, cyc, feats, ds


def main():
    cache = json.loads(CACHE.read_text())
    co_cid = cache["lookups"]["carbon monoxide"]["cid"]
    assert co_cid is not None

    stimuli = pd.DataFrame(dict(
        Stimulus=range(1, len(CO_LEVELS) + 1),
        CID=pd.array([pd.NA if c == 0 else co_cid for c in CO_LEVELS], dtype="Int64"),
        name=["synthetic air (blank, 0 ppm carbon monoxide)" if c == 0 else "carbon monoxide" for c in CO_LEVELS],
        concentration_ppm=CO_LEVELS,
        solvent="humid synthetic air",
        is_blank=[c == 0 for c in CO_LEVELS],
    )).set_index("Stimulus")
    stim_of_level = {c: i for i, c in enumerate(CO_LEVELS, start=1)}

    molecules = pd.DataFrame([cache["properties"][str(co_cid)]]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    subjects = pd.DataFrame(dict(
        Subject=range(1, 15), channel=[f"R{i}" for i in range(1, 15)],
        manufacturer=[m for m, _ in SENSORS], sensor_model=[s for _, s in SENSORS],
        sensor_type="metal oxide (MOX), temperature-modulated",
        load_resistor_MOhm=1.0,
    )).set_index("Subject")

    exps, steps, cycles, feats, ds = [], [], [], [], []
    cyc_offset = 0
    for k, name, df in read_experiments(get_raw()):
        e, s, c, f, d = process_file(k, name, df, stim_of_level)
        c.insert(0, "cycle", np.arange(cyc_offset + 1, cyc_offset + len(c) + 1))
        cyc_offset += len(c)
        exps.append(e)
        steps.append(s)
        cycles.append(c)
        feats.append((c[["cycle", "experiment", "Stimulus"]].to_numpy(), f))
        ds.append(d)
        print(f"experiment {k} {name}: {e['n_samples']} samples, {e['n_cycles']} cycles", file=sys.stderr)

    experiments = pd.DataFrame(exps).set_index("experiment")
    steps = pd.concat(steps, ignore_index=True).set_index("experiment")
    cycles = pd.concat(cycles, ignore_index=True).set_index("cycle")

    # physiology_1 (Figaro, Subjects 1-7) and physiology_2 (FIS, Subjects 8-14): long form,
    # one row per cycle x sensor, ordered by cycle then Subject.
    for out, subj in (("physiology_1.csv", range(1, 8)), ("physiology_2.csv", range(8, 15))):
        parts = []
        for keys, f in feats:
            ncyc = len(keys)
            sj = np.array(list(subj))
            block = pd.DataFrame({
                "Stimulus": np.repeat(keys[:, 2], len(sj)),
                "Subject": np.tile(sj, ncyc),
                "experiment": np.repeat(keys[:, 1], len(sj)),
                "cycle": np.repeat(keys[:, 0], len(sj)),
            })
            for col, arr in f.items():
                block[col] = arr[:, sj - 1].reshape(-1)
            parts.append(block)
        pd.concat(parts, ignore_index=True).set_index("Stimulus").to_csv(HERE / out, **CSV_KW)

    ds = pd.concat(ds, ignore_index=True)
    ds[ds["experiment"] <= 7].set_index("Stimulus").to_csv(HERE / "physiology_3.csv", **CSV_KW)
    ds[ds["experiment"] >= 8].set_index("Stimulus").to_csv(HERE / "physiology_4.csv", **CSV_KW)

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    experiments.to_csv(HERE / "experiments.csv", **CSV_KW)
    steps.to_csv(HERE / "steps.csv", **CSV_KW)
    cycles.to_csv(HERE / "cycles.csv", **CSV_KW)


if __name__ == "__main__":
    main()
