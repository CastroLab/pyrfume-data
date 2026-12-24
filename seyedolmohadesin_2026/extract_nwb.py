#!/usr/bin/env python
"""Extract the small tables needed by main.py from the 47 DANDI:000981 NWB files.

The NWB files hold raw multichannel image volumes (82 GB in total). This script streams ONLY
these small datasets over HTTP (h5py + fsspec byte-range reads; image volumes are never read):

  processing/CalciumActivity/ActivityTraces/{neuron, neuron_group, activity}   (neurons x 4979 frames)
  processing/CalciumActivity/StimulusInfo/{data, timestamps}                    (stimulus switch log)
  processing/NeuroPAL/NeuroPALSegmentation/NeuroPALNeurons/ID_labels             (NeuroPAL identities)
  general/subject/*, identifier, acquisition/CalciumImageSeries/data .shape (metadata only)

and writes two committed intermediates:

  nwb_sessions.csv          one row per NWB file: DANDI asset, sha256 (DANDI digest), subject metadata,
                            frame counts, the 30-presentation stimulus sequence, sha256 of the
                            activity matrix (used by main.py to detect duplicated uploads)
  nwb_window_means.csv.gz   one row per NWB file x trace row x presentation: NaN-aware mean of the RAW
                            fluorescence (a.u., as stored in ActivityTraces/activity) in the windows
                            used by the authors' analysis code (compile_all_traces.ipynb in
                            github.com/venkatachalamlab/whole-brain-chemosensory-responses):
                              F_before  = frames [ON-40, ON)     (15 s before onset)
                              F0_on     = frames [ON-10, ON)     (3.75 s baseline before onset)
                              F_during  = frames [ON, ON+40)     (15 s stimulus window)
                              F0_off    = frames [OFF-10, OFF)   (3.75 s baseline before offset), OFF = ON+40
                              F_after   = frames [OFF, OFF+40)   (15 s after offset)
                            ON = the authors' fixed onset frames (ON_stim, trace-frame index). Because
                            mean((F - F0)/F0) == mean(F)/F0 - 1 over the same frames, main.py derives
                            the authors' dF/F0 window means exactly from these values.

The stimulus delivered at each presentation is taken from the file's own StimulusInfo log (k-th
non-'CTX' entry). The log's frame stamps are in video-frame units; the activity traces are 2 frames
shorter than the video (4981 vs 4979), so log_frame - 2 is compared with ON_stim and must agree
within +-1 frame (asserted).

Usage: python extract_nwb.py            (needs network; ~3-5 min; writes next to this file)
Deps: h5py, fsspec, numpy, pandas, requests-free (urllib).
"""
import gzip
import hashlib
import io
import json
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DANDISET = "000981"
VERSION = "0.260910.1747"
API = "https://api.dandiarchive.org/api"

# Authors' stimulus-onset frames (trace index), copied verbatim from compile_all_traces.ipynb.
ON_STIM = [181, 340, 500, 660, 820, 980, 1140, 1300, 1460, 1620,
           1780, 1940, 2100, 2259, 2419, 2579, 2739, 2899, 3059, 3219,
           3379, 3539, 3699, 3859, 4019, 4179, 4338, 4498, 4658, 4818]
STIM_FRAMES = 40   # 15 s at 2.66 volumes/s
T_EXTEND = 40      # frames before onset / after offset
BASELINE = 10      # 3.75 s baseline window


def get_json(url):
    with urllib.request.urlopen(url) as r:
        return json.load(r)


def list_assets():
    out, url = [], f"{API}/dandisets/{DANDISET}/versions/{VERSION}/assets/?page_size=100"
    while url:
        page = get_json(url)
        out += page["results"]
        url = page["next"]
    return sorted(out, key=lambda a: a["path"])


def wmean(a, lo, hi):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(a[:, lo:hi], axis=1)


def main():
    import fsspec
    import h5py

    fs = fsspec.filesystem("http")
    sessions, windows = [], []
    for a in list_assets():
        meta = get_json(f"{API}/assets/{a['asset_id']}/")
        s3 = [u for u in meta["contentUrl"] if "dandiarchive.s3.amazonaws.com" in u][0]
        with h5py.File(fs.open(s3, "rb", block_size=2**20, cache_type="blockcache"), "r") as f:
            at = f["processing/CalciumActivity/ActivityTraces"]
            act = np.asarray(at["activity"][()], dtype=np.float64)
            neuron = [x.decode() for x in at["neuron"][()]]
            group = [x.decode() for x in at["neuron_group"][()]]
            si = f["processing/CalciumActivity/StimulusInfo"]
            log = [(x.decode(), float(t)) for x, t in zip(si["data"][()], si["timestamps"][()])]
            npal = [x.decode() for x in f["processing/NeuroPAL/NeuroPALSegmentation/NeuroPALNeurons/ID_labels"][()]]
            subj = {k: f["general/subject"][k][()] for k in f["general/subject"].keys()}
            subj = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in subj.items()}
            n_video = int(f["acquisition/CalciumImageSeries/data"].shape[0])
            rate = float(f["acquisition/CalciumImageSeries/starting_time"].attrs["rate"])
            ident = f["identifier"][()].decode()
        stims = [(s, t) for s, t in log if s != "CTX"]
        assert len(stims) == 30, (ident, len(stims))
        lag = n_video - act.shape[1]
        assert lag == 2, (ident, lag)
        dev = [int(t) - lag - on for (s, t), on in zip(stims, ON_STIM)]
        assert max(abs(d) for d in dev) <= 1, (ident, dev)
        sessions.append(dict(
            nwb_identifier=ident, dandi_path=a["path"], asset_id=a["asset_id"],
            size_bytes=a["size"], sha256=meta["digest"]["dandi:sha2-256"], s3_url=s3,
            subject_id=subj.get("subject_id"), subject_description=subj.get("description"),
            subject_sex_field=subj.get("sex"), growth_stage=subj.get("growth_stage"),
            date_of_birth=subj.get("date_of_birth"), cultivation_temp_C=subj.get("cultivation_temp"),
            strain_field=subj.get("strain"), n_video_frames=n_video, n_trace_frames=act.shape[1],
            n_trace_rows=act.shape[0], rate_hz=rate,
            activity_sha256=hashlib.sha256(np.ascontiguousarray(act).tobytes()).hexdigest(),
            stimulus_sequence="|".join(s for s, _ in stims),
            log_onset_frames="|".join(str(int(t)) for _, t in stims),
            max_abs_onset_dev_frames=max(abs(d) for d in dev),
            neuropal_id_labels="|".join(npal),
        ))
        for k, ((stim, t), on) in enumerate(zip(stims, ON_STIM)):
            off = on + STIM_FRAMES
            df = pd.DataFrame(dict(
                nwb_identifier=ident, trace_row=np.arange(act.shape[0]), neuron=neuron,
                neuron_group=group, presentation=k + 1, stimulus_label=stim, onset_frame=on,
                log_onset_frame=int(t),
                F_before=wmean(act, on - T_EXTEND, on), F0_on=wmean(act, on - BASELINE, on),
                F_during=wmean(act, on, off), F0_off=wmean(act, off - BASELINE, off),
                F_after=wmean(act, off, off + T_EXTEND),
            ))
            windows.append(df)
        print(ident, act.shape, flush=True)
    pd.DataFrame(sessions).to_csv(HERE / "nwb_sessions.csv", index=False, lineterminator="\n")
    w = pd.concat(windows, ignore_index=True)
    buf = io.StringIO()
    w.to_csv(buf, index=False, lineterminator="\n")
    (HERE / "nwb_window_means.csv.gz").write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0))


if __name__ == "__main__":
    main()
