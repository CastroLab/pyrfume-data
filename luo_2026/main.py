#!/usr/bin/env python
"""Processing workflow for luo_2026 (E-nose dataset for multi-component liquid condiment
concentration prediction; GitHub mismiklik-iff, commit 280ada7b715be4ceedacc6269d7b6a1cf4a037fd).

Regenerates every [processed] file in manifest.toml from the remote [raw] tarball, deterministically.
The tarball (246 MB) is not committed (archive size limit, STANDARDS §11): it is downloaded once into
$LUO_2026_RAW_DIR (default ~/.cache/pyrfume/luo_2026), never into the repo, and verified.
Members are read straight from the .tar.gz (no extraction). Molecule properties come from
cids_cache.json (built by build_cids_cache.py), so no PubChem access. STANDARDS.md §10.

Source layout (README.md of the repo, committed here as source_README.md):
    SINGLE/<rv>-<cw>-<ss>/<rv>-<cw>-<ss>-<n>.txt   1,550 single-component samples (incl. 50 water)
    MIXED/<rv>-<cw>-<ss>/<rv>-<cw>-<ss>-<n>.txt    7,650 binary/ternary mixture samples
    <rv>,<cw>,<ss> = rice vinegar, cooking wine, soy sauce level in tens of percent (2 -> 20 %),
    <n> = sample index. Each txt: 450 lines (5 Hz, t = 0.2 ... 90.0 s), 9 space-separated columns:
    time_s, then the 8 sensor voltages (V) in the order MP3B, TGS2620, MP801, WSP2110, TGS2609,
    TGS2603, TGS2602, TGS2600. SINGLEcsv/ and MIXEDcsv/ hold the same data with Chinese headers and
    file names; qc.py verifies they are identical to the txt files, main.py reads the txt files only.
"""
import hashlib
import io
import json
import os
import re
import sys
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True  # keep the archive directory free of __pycache__

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

COMMIT = "280ada7b715be4ceedacc6269d7b6a1cf4a037fd"
REPO = "mismiklik-iff/E-Nose-Dataset-for-Multi-Component-Liquid-Condiment-Concentration-Prediction"
TARBALL = f"repo_{COMMIT}.tar.gz"
TARBALL_URL = f"https://codeload.github.com/{REPO}/tar.gz/{COMMIT}"
TARBALL_SHA256 = "9a4309ea10aa308beca82eb921d0f44e32b7a7b312cd01198f62e3e58b871ad0"
TARBALL_SIZE = 245974738
# sha256 over "<relative path>\t<sha256 of file>\n" for the 9,200 SINGLE/ and MIXED/ txt files, sorted
# by path. GitHub's codeload tarballs were byte-stable when checked (two downloads, same sha256), but
# GitHub does not guarantee it; if only the gzip wrapper changes, the content digest still verifies.
TXT_TREE_SHA256 = "0496435c378ad2b155ff8ee8c9d2515dcba3781ac4806f14aec3764848033317"
RAW_DIR = Path(os.environ.get("LUO_2026_RAW_DIR", "~/.cache/pyrfume/luo_2026")).expanduser()

SENSORS = ["MP3B", "TGS2620", "MP801", "WSP2110", "TGS2609", "TGS2603", "TGS2602", "TGS2600"]
# Original CSV headers (SINGLEcsv/MIXEDcsv), same order.
RAW_HEADERS = ["MP3B传感器(V)", "TGS2620传感器(V)", "MP801传感器(V)", "WSP2110传感器(V)",
               "TGS2609传感器(V)", "TGS2603传感器(V)", "TGS2602传感器(V)", "TGS2600传感器(V)"]
# Manufacturer: curator knowledge from the part numbers (TGS = Figaro Engineering; MP3B, MP801,
# WSP2110 = Zhengzhou Winsen Electronics). Not stated in the source README.
MANUFACTURER = {"MP3B": "Winsen", "TGS2620": "Figaro", "MP801": "Winsen", "WSP2110": "Winsen",
                "TGS2609": "Figaro", "TGS2603": "Figaro", "TGS2602": "Figaro", "TGS2600": "Figaro"}
CONDIMENTS = ["rice vinegar", "cooking wine", "soy sauce"]  # source order in file names (米醋, 料酒, 酱油)
PCT_COLS = ["rice_vinegar_pct", "cooking_wine_pct", "soy_sauce_pct"]

N_POINTS, FS_HZ = 450, 5
TIME = np.round(np.arange(1, N_POINTS + 1) / FS_HZ, 1)  # 0.2 ... 90.0 s
# README: "30 s baseline data" then "60 s sensing-response data" -> points 1-150 (t <= 30.0 s) are
# baseline, 151-450 (t = 30.2 ... 90.0 s) are exposure. Exact switching instant is not documented.
N_BASE = 150
# Downsampled series: exact source values at whole seconds t = 1 ... 90 s (every 5th point).
DS_IDX = np.arange(FS_HZ - 1, N_POINTS, FS_HZ)
DS_COLS = [f"V_t{int(t):03d}s" for t in TIME[DS_IDX]]

FNAME = re.compile(r"(SINGLE|MIXED)/(\d+)-(\d+)-(\d+)/(\d+)-(\d+)-(\d+)-(\d+)\.txt")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_tarball():
    dest = RAW_DIR / TARBALL
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".part")
        print(f"downloading {TARBALL_URL}", file=sys.stderr)
        with urllib.request.urlopen(TARBALL_URL, timeout=300) as r, open(tmp, "wb") as fh:
            while chunk := r.read(1 << 20):
                fh.write(chunk)
        tmp.replace(dest)
    exact = sha256(dest) == TARBALL_SHA256 and dest.stat().st_size == TARBALL_SIZE
    if not exact:
        print("WARNING: tarball sha256/size differ from the manifest; accepting only if the txt "
              "content digest matches", file=sys.stderr)
    return dest, exact


def read_samples(path):
    """Return {(subset, stim, rep): (450 x 8) float array} and the txt content digest."""
    samples, digests = {}, {}
    with tarfile.open(path, "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            rel = m.name.split("/", 1)[1]
            mt = FNAME.fullmatch(rel)
            if not mt:
                continue
            sub, a, b, c, a2, b2, c2, n = mt.groups()
            assert (a, b, c) == (a2, b2, c2), rel
            raw = tf.extractfile(m).read()
            digests[rel] = hashlib.sha256(raw).hexdigest()
            arr = np.loadtxt(io.BytesIO(raw), dtype=float)
            assert arr.shape == (N_POINTS, 9), (rel, arr.shape)
            assert np.array_equal(np.round(arr[:, 0], 1), TIME), rel
            key = (sub, f"{int(a)}-{int(b)}-{int(c)}", int(n))
            assert key not in samples, rel
            samples[key] = arr[:, 1:]
    tree = "".join(f"{p}\t{digests[p]}\n" for p in sorted(digests))
    return samples, hashlib.sha256(tree.encode()).hexdigest()


def stim_sort_key(s):
    return tuple(int(x) for x in s.split("-"))


def main():
    path, exact = fetch_tarball()
    samples, tree_digest = read_samples(path)
    if tree_digest != TXT_TREE_SHA256:
        raise SystemExit(f"txt content digest mismatch: {tree_digest}")
    assert len(samples) == 9200, len(samples)
    cache = json.loads(CACHE.read_text(encoding="utf-8"))
    water_cid = cache["lookups"]["water"]["cid"]

    # ---- stimuli and mixtures: one stimulus per concentration combination (directory name) ----
    subset_of = {}
    for sub, stim, _ in samples:
        assert subset_of.setdefault(stim, sub) == sub, stim
    stims = sorted(subset_of, key=stim_sort_key)
    srows, mrows = [], []
    for s in stims:
        lv = [int(x) for x in s.split("-")]
        pct = [10 * x for x in lv]
        assert sum(pct) <= 100, s
        comps = [CONDIMENTS[i] for i in range(3) if pct[i] > 0]
        row = {"Stimulus": s, "CID": None, "Mixture": None, "name": None}
        if not comps:  # 0-0-0: "A shared 0% concentration sample is represented by pure water"
            row.update(CID=water_cid, name="water")
        elif len(comps) == 1:
            row["name"] = comps[0]
        else:
            row.update(Mixture=s, name=" + ".join(comps))
            for i in range(3):
                if pct[i] > 0:
                    # No CID column: every component is a natural product (an all-blank CID column
                    # would be a fully empty column, STANDARDS §8); components are identified by name.
                    mrows.append({"Mixture": s, "name": CONDIMENTS[i],
                                  "concentration_pct": pct[i], "solvent": "water"})
        row.update(dict(zip(PCT_COLS, pct)))
        row["water_pct"] = 100 - sum(pct)
        # 100 % condiment = undiluted; otherwise diluted with water (0 % = pure water per README).
        row["solvent"] = "water" if 0 < sum(pct) < 100 else None
        row["n_condiments"] = len(comps)
        row["subset"] = subset_of[s]
        row["n_samples"] = sum(1 for k in samples if k[1] == s)
        srows.append(row)
    stimuli = pd.DataFrame(srows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    mixtures = pd.DataFrame(mrows).set_index("Mixture")

    # ---- molecules (frozen cache only) ----
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- subjects: the 8 MOS sensors ----
    subjects = pd.DataFrame({
        "Subject": range(1, 9),
        "channel": range(1, 9),
        "sensor_model": SENSORS,
        "manufacturer": [MANUFACTURER[s] for s in SENSORS],
        "sensor_type": "metal oxide semiconductor (MOS)",
        "raw_column": RAW_HEADERS,
    }).set_index("Subject")

    # ---- measurements ----
    keys = sorted(samples, key=lambda k: (stim_sort_key(k[1]), k[2]))
    feat_rows, ds_rows = [], []
    for sub, stim, rep in keys:
        arr = samples[(sub, stim, rep)]
        base, resp = arr[:N_BASE], arr[N_BASE:]
        b_mean = base.mean(axis=0)
        r_mean, r_min = resp.mean(axis=0), resp.min(axis=0)
        r_max = resp.max(axis=0)
        i_max = resp.argmax(axis=0)  # first occurrence
        sid = f"{stim}-{rep}"
        for j in range(8):
            ident = [stim, j + 1, sid, sub, rep]
            feat_rows.append(ident + [
                b_mean[j], base[-1, j], r_mean[j], r_max[j], TIME[N_BASE + i_max[j]],
                r_min[j], resp[-1, j], r_max[j] - b_mean[j], r_max[j] / b_mean[j]])
            ds_rows.append(ident + list(arr[DS_IDX, j]))
    ident_cols = ["Stimulus", "Subject", "sample_id", "subset", "rep"]
    feats = pd.DataFrame(feat_rows, columns=ident_cols + [
        "baseline_mean_V", "baseline_final_V", "response_mean_V", "response_max_V",
        "response_t_max_s", "response_min_V", "response_final_V", "delta_max_V", "ratio_max"]
    ).set_index("Stimulus")
    ds = pd.DataFrame(ds_rows, columns=ident_cols + DS_COLS).set_index("Stimulus")
    ncond = stimuli["n_condiments"]

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    feats.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    # Downsampled series split by number of condiments (each file <= 50 MB, STANDARDS §11):
    # physiology_2 = water + single condiments, physiology_3 = binary, physiology_4 = ternary mixtures.
    for fname, sel in [("physiology_2.csv", (0, 1)), ("physiology_3.csv", (2,)), ("physiology_4.csv", (3,))]:
        part = ds[ds.index.map(ncond).isin(sel)]
        part.to_csv(HERE / fname, **CSV_KW)
    print(f"tarball exact={exact} stimuli={len(stimuli)} samples={len(samples)} "
          f"physiology_1 rows={len(feats)}", file=sys.stderr)


if __name__ == "__main__":
    main()
