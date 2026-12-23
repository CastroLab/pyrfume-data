#!/usr/bin/env python
"""Extract the compact per-trial window means that main.py turns into tidy tables (moss_2026).

The 12 NWB files of DANDI:001170 are 13-40 GB each (≈ 370 GB, almost all raw imaging). This script
never downloads them. It streams, over HTTPS range requests on the DANDI S3 blob URL, only:

  * intervals/trials                                  (odor presentations)
  * processing/ophys/fluorescence/fluorescence_FOV<n>_channel1/{data,timestamps,rois}
  * processing/ophys/image_segmentation/plane_segmentation_FOV<n>_channel1/{id,pixel_mask,pixel_mask_index}
  * general/subject/*

and writes, per session, to extracted/<session>/:

  trials.csv    the NWB trials table verbatim (HED column dropped), plus derived bout/window columns
  rois.csv      one row per glomerular ROI: FOV, ROI id, pixel-mask centroid and pixel count
  windows.npy   float32 array (n_presentations, n_rois, 3): mean raw fluorescence (lab pipeline,
                arbitrary units) in the [baseline, ON, OFF] windows of every odor presentation
  session.json  asset id, S3 URL, DANDI sha256/size, subject metadata, frame counts

Windows (seconds, on the NWB clock; a frame belongs to a window if its timestamp t satisfies
lo <= t < hi):
  baseline : [bout_start - 5, bout_start)      5 s pre-odor, as in Pirhayati et al. 2024 Methods
  ON       : [start_time, stop_time)           the presentation itself (Moss et al. 2026 average
                                               "across the frames for the 5 s odor stimulation")
  OFF      : [stop_time, stop_time + 5)        post-odor window; NaN when another presentation
                                               starts inside it (first odor of a sequential pair)
A *bout* is a run of presentations separated by < 2 s (only the sequential pairs of the block
protocol, odor A 5 s, 1 s gap, odor B 5 s); the baseline of both odors of a pair is the 5 s before
odor A, so it is not contaminated by odor A.

Rows of the trials table that are not stimuli are excluded from windows.npy but kept in
trials.csv with is_stimulus=False: in the block protocol the odorant "empty" is channel 1, the air
stream between presentations (catalystneuro conversion docs, data_streams.md "Odor delivery").

Usage:  python extract.py            # all sessions, skips sessions already extracted
Requires h5py, remfile, numpy, pandas (remfile only for this extraction; main.py does not need it).
"""
import json
import sys
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "extracted"
DANDISET = "001170"
# Assets of the DANDI:001170 draft as of 2026-12-23 (re-conversion of 2026-12-01 by CatalystNeuro;
# see manifest extra). Asset ids are stable: a later published version keeps the same assets.
ASSETS = {
    "sub-124_ses-3": "b5caaa38-98aa-4d36-93b9-50b6e8436a86",
    "sub-125_ses-1": "c01c2142-477d-484c-9fce-799ea391dbed",
    "sub-126_ses-1": "eb48f98a-c630-47f4-a9bf-63bb0df9dd9b",
    "sub-134_ses-6": "ad4e2552-298b-404a-aace-7f1d5bf8b4db",
    "sub-134_ses-22": "eb85e7c5-ce60-424e-a264-c148f5cecaee",
    "sub-141_ses-1": "8f23e09a-d227-4021-b095-daedef3a0253",
    "sub-141_ses-5": "3fda9aeb-0918-4b16-9769-fff5989ad4c2",
    "sub-141_ses-8": "c984d91a-7712-449a-bdaa-9b60b87a8feb",
    "sub-148_ses-2": "45bebe00-b789-435a-a395-136abe8c9d9a",
    "sub-148_ses-3": "0227ef4a-6916-486a-8975-ef1db96dd924",
    "sub-149_ses-1": "6d4fdd93-d42f-4db1-9225-8fad068b8b87",
    "sub-1716_ses-1": "c8db2b01-9266-4b8e-81b1-3e13b7b7f6a9",
}
NON_STIMULUS_ODORANTS = {"empty", "unconfigured channel"}
BASELINE_S, OFF_S, BOUT_GAP_S = 5.0, 5.0, 2.0


def dec(v):
    return v.decode() if isinstance(v, bytes) else v


def asset_meta(asset_id):
    with urllib.request.urlopen(f"https://api.dandiarchive.org/api/assets/{asset_id}/") as r:
        return json.load(r)


def window_mean(F, ts, lo, hi):
    i0, i1 = np.searchsorted(ts, lo, "left"), np.searchsorted(ts, hi, "left")
    if i1 <= i0:
        return np.full(F.shape[1], np.nan, dtype=np.float64), 0
    return F[i0:i1].astype(np.float64).mean(axis=0), i1 - i0


def extract_session(name, asset_id):
    import remfile  # streaming only

    meta = asset_meta(asset_id)
    s3 = [u for u in meta["contentUrl"] if "dandiarchive.s3.amazonaws.com" in u][0]
    f = h5py.File(remfile.File(s3), "r")

    # --- trials -------------------------------------------------------------------------------
    t = f["intervals/trials"]
    cols = [dec(c) for c in t.attrs["colnames"]]
    tr = {"id": t["id"][()]}
    for c in cols:
        if c == "HED":
            continue  # HED tags are derivable from odorant; not needed downstream
        v = t[c][()]
        tr[c] = [dec(x) for x in v] if v.dtype == object else v
    trials = pd.DataFrame(tr).sort_values(["start_time", "id"]).reset_index(drop=True)
    trials["is_stimulus"] = ~trials["odorant"].isin(NON_STIMULUS_ODORANTS)

    stim = trials[trials["is_stimulus"]].copy()
    # bouts: presentations separated by < BOUT_GAP_S (sequential pairs)
    gap = stim["start_time"].values[1:] - stim["stop_time"].values[:-1]
    if (gap < 0).any():
        raise SystemExit(f"{name}: overlapping odor presentations; handle explicitly")
    bout = np.concatenate([[0], np.cumsum(gap >= BOUT_GAP_S)])
    stim["bout"] = bout
    stim["bout_position"] = stim.groupby("bout").cumcount() + 1
    stim["bout_size"] = stim.groupby("bout")["id"].transform("size")
    stim["bout_start"] = stim.groupby("bout")["start_time"].transform("min")
    next_start = np.append(stim["start_time"].values[1:], np.inf)
    stim["off_window_clean"] = next_start >= stim["stop_time"].values + OFF_S
    trials = trials.merge(stim[["id", "bout", "bout_position", "bout_size", "bout_start", "off_window_clean"]],
                          on="id", how="left")

    # --- fluorescence, per FOV ----------------------------------------------------------------
    fovs = sorted(f["processing/ophys/fluorescence"].keys())
    roi_rows, blocks, nframes, frame_range = [], [], {}, {}
    for fov in fovs:
        fov_tag = fov.replace("fluorescence_", "").replace("_channel1", "")  # FOV1..FOV3
        g = f["processing/ophys/fluorescence/" + fov]
        ps = f["processing/ophys/image_segmentation/plane_segmentation_" + fov_tag + "_channel1"]
        ids = ps["id"][()]
        region = g["rois"][()]  # DynamicTableRegion -> rows of the plane segmentation
        if not np.array_equal(region, np.arange(len(ids))):
            raise SystemExit(f"{name} {fov}: RoiResponseSeries rows are not the plane segmentation in order")
        pm, pmi = ps["pixel_mask"][()], ps["pixel_mask_index"][()].astype(np.int64)
        starts = np.concatenate([[0], pmi[:-1]])
        for k, rid in enumerate(ids):
            m = pm[starts[k]:pmi[k]]
            roi_rows.append(dict(fov=fov_tag, roi_id=int(rid), centroid_x_px=float(m["x"].mean()),
                                 centroid_y_px=float(m["y"].mean()), n_pixels=int(len(m))))
        ts = g["timestamps"][()]
        F = g["data"][()]  # (frames, rois) float32 — streamed, ~50-200 MB per FOV
        if F.shape[0] != ts.shape[0] or not np.all(np.diff(ts) > 0):
            raise SystemExit(f"{name} {fov}: timestamps do not match data")
        nframes[fov_tag] = int(F.shape[0])
        frame_range[fov_tag] = [float(ts[0]), float(ts[-1])]
        w = np.full((len(stim), F.shape[1], 3), np.nan, dtype=np.float64)
        for j, r in enumerate(stim.itertuples()):
            w[j, :, 0], _ = window_mean(F, ts, r.bout_start - BASELINE_S, r.bout_start)
            w[j, :, 1], _ = window_mean(F, ts, r.start_time, r.stop_time)
            if r.off_window_clean:
                w[j, :, 2], _ = window_mean(F, ts, r.stop_time, r.stop_time + OFF_S)
        blocks.append(w.astype(np.float32))
        frame_period = float(np.median(np.diff(ts)))
        del F

    sub = {k: dec(f["general/subject/" + k][()]) for k in f["general/subject"].keys()}
    info = dict(session=name, dandiset=DANDISET, asset_id=asset_id, s3_url=s3,
                dandi_api_url=f"https://api.dandiarchive.org/api/assets/{asset_id}/download/",
                path=meta["path"], size_bytes=int(meta["contentSize"]),
                sha256=meta["digest"]["dandi:sha2-256"], subject=sub,
                session_id=dec(f["general/session_id"][()]), session_start_time=dec(f["session_start_time"][()]),
                age_iso=meta.get("wasAttributedTo", [{}])[0].get("age", {}).get("value"),
                n_frames=nframes, frame_time_range_s=frame_range, frame_period_s=frame_period,
                windows=dict(baseline_s=BASELINE_S, off_s=OFF_S, bout_gap_s=BOUT_GAP_S))

    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    trials.to_csv(d / "trials.csv", index=False, lineterminator="\n")
    pd.DataFrame(roi_rows).to_csv(d / "rois.csv", index=False, lineterminator="\n")
    np.save(d / "windows.npy", np.concatenate(blocks, axis=1))
    (d / "session.json").write_text(json.dumps(info, indent=1, sort_keys=True) + "\n")
    print(name, "presentations", len(stim), "rois", len(roi_rows), flush=True)


def main():
    todo = sys.argv[1:] or list(ASSETS)
    for name in todo:
        if (OUT / name / "session.json").exists():
            print(name, "already extracted")
            continue
        extract_session(name, ASSETS[name])


if __name__ == "__main__":
    main()
