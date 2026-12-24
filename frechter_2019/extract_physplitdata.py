#!/usr/bin/env python
"""One-off extraction of per-trial spike counts from the physplitdata R package (GPL-3).

Not run by main.py. It writes two small, committed intermediates that main.py reads:

    raw/physplitdata_trial_counts.csv   one row per cell x odour presentation (wave) x trial
    raw/physplitdata_cells.csv          selected columns of the PhySplitDB cell database

Source: physplitdata v1.2 (Frechter & Jefferis 2019), Zenodo 10.5281/zenodo.3235950, file
``jefferislab/physplitdata-v1.2.zip`` (sha256 below; identical data/ files to GitHub tag v1.2,
commit ad9a3dd08f1e00a16e056a01c328552ef69f037d).

Why an extraction step: the spikes are stored as R objects (``Spikes.rda``: a list of gphys
``spiketimes`` objects, 469 cells, 638,602 rows of which 610,286 are spike times) in R's ASCII RDA2 format. Reading them needs
the pure-Python ``rdata`` package (MIT; pinned 0.11.2), which is not in the STANDARDS §10 dep list,
so it is confined to this script. Two small, documented patches to rdata 0.11.2's ASCII reader are
applied below (R writes ``?`` as the escape ``\\?``, and missing doubles as ``NA``).

Usage:
    pip install rdata==0.11.2
    python -I extract_physplitdata.py [--zip /path/to/physplitdata-v1.2.zip]

Without --zip the zip is downloaded from Zenodo into a temporary directory and its sha256 is
verified. The output is deterministic (sorted rows, fixed column order).

Windows (from the paper's Materials and methods, Frechter et al. 2019 eLife 8:e44590): trial time
0 is the start of the recording sweep; the odour valve opens at 500 ms for 250 ms
(``stimRange`` = 500-750 ms in every cell). The paper tests responses on spike counts "in windows
0.7-2.2 s after trial onset" and uses "a baseline spiking rate before odor arrival (calculated for
the range 0-0.55 s)". Counts are half-open intervals [start, end) in ms.
"""
import argparse
import hashlib
import sys
import tempfile
import urllib.request
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ZIP_URL = "https://zenodo.org/api/records/3235950/files/jefferislab/physplitdata-v1.2.zip/content"
ZIP_SHA256 = "27ad662568702a8c1678656697a838d264e783a42562980271af1b581680540b"
ZIP_PREFIX = "jefferislab-physplitdata-ad9a3dd/data/"
BASELINE_MS = (0.0, 550.0)
RESPONSE_MS = (700.0, 2200.0)
CSV_KW = dict(lineterminator="\n", encoding="utf-8", index=False)

# PhySplitDB columns released here (cell metadata only; file paths, imaging/tracing bookkeeping
# and free-text comments are dropped, except the 'Old Odor Concentration' flag derived below).
DB_COLS = ["cell", "shortid", "Group", "cross", "sex", "Anatomy.type", "class", "FinalClass",
           "Parentcluster", "NeuronSide", "spiking"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def patch_rdata():
    import rdata.parser._ascii as A

    def parse_string(self, length):
        s = self.file.readline()[:-1].replace("\\?", "?")  # R escapes '?' as '\?'
        b = s.encode("ascii").decode("unicode_escape").encode("latin1")
        assert len(b) == length, (length, s[:80])
        return b

    orig = A.ParserASCII._parse_array_values

    def parse_array_values(self, dtype, length):
        if not np.issubdtype(dtype, np.floating):
            return orig(self, dtype, length)
        out = np.empty(length, dtype=dtype)
        for i in range(length):
            line = self.file.readline()[:-1]
            out[i] = np.nan if line == "NA" else float(line)  # R NA_real_ -> NaN
        return out

    A.ParserASCII.parse_string = parse_string
    A.ParserASCII._parse_array_values = parse_array_values


def read_rda(zf, member, keep_attrs_for=(), plain=()):
    """Read one .rda from the zip. Objects of classes in keep_attrs_for become
    {"data": ..., "attrs": ...}; classes in plain are converted as their underlying list."""
    import rdata
    from rdata.conversion import DEFAULT_CLASS_MAP, SimpleConverter
    cmap = dict(DEFAULT_CLASS_MAP)
    for cls in keep_attrs_for:
        cmap[cls] = lambda obj, attrs: {"data": obj, "attrs": attrs}
    for cls in plain:
        cmap[cls] = lambda obj, attrs: obj
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / Path(member).name
        p.write_bytes(zf.read(ZIP_PREFIX + member))
        parsed = rdata.parser.parse_file(p)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return SimpleConverter(constructor_dict=cmap, default_encoding="utf8").convert(parsed)


def trial_counts(spikes):
    rows = []
    for cell, entries in spikes.items():
        if len(entries) != 1:
            raise ValueError(f"{cell}: expected one spiketimes object, got {len(entries)}")
        st = entries[0]
        oc = st["attrs"]["oddconf"].reset_index(drop=True)
        stim = [float(x) for x in st["attrs"]["stimRange"]]
        if stim != [500.0, 750.0]:
            raise ValueError(f"{cell}: unexpected stimRange {stim}")
        for trial, (sweep_name, df) in enumerate(st["data"].items(), start=1):
            # gphys stores a wave (odour presentation) that had no spikes as one row with
            # Time = NA, so every recorded wave appears in the trial's table. Rows with Wave = NA
            # (32 rows, all in nm20120815c0, sweep file 010) cannot be assigned to an odour and
            # are dropped; the waves they belong to are then absent from that trial and get no
            # row here (not recorded / not assignable, rather than zero spikes).
            df = df[df["Wave"].notna()]
            t = df["Time"].to_numpy(float)
            w = df["Wave"].to_numpy(float).astype(int)
            if len(w) and w.max() >= len(oc):
                raise ValueError(f"{cell}: Wave index beyond oddconf rows")
            spk = ~np.isnan(t)
            t, wt = t[spk], w[spk]
            b = np.bincount(wt[(t >= BASELINE_MS[0]) & (t < BASELINE_MS[1])], minlength=len(oc))
            r = np.bincount(wt[(t >= RESPONSE_MS[0]) & (t < RESPONSE_MS[1])], minlength=len(oc))
            for wave in sorted(set(w.tolist())):
                rows.append((str(cell), wave, str(oc.loc[wave, "odour"]), trial,
                             float(oc.loc[wave, "dur"]), int(b[wave]), int(r[wave])))
    out = pd.DataFrame(rows, columns=["cell", "wave", "odour", "trial", "valve_dur_ms",
                                      "spike_count_0_550ms", "spike_count_700_2200ms"])
    return out.sort_values(["cell", "wave", "trial"]).reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", type=Path, help="local copy of physplitdata-v1.2.zip")
    args = ap.parse_args(argv)
    patch_rdata()
    with tempfile.TemporaryDirectory() as td:
        zpath = args.zip
        if zpath is None:
            zpath = Path(td) / "physplitdata-v1.2.zip"
            urllib.request.urlretrieve(ZIP_URL, zpath)
        if sha256(zpath) != ZIP_SHA256:
            sys.exit(f"sha256 mismatch for {zpath}")
        with zipfile.ZipFile(zpath) as zf:
            spikes = read_rda(zf, "Spikes.rda", keep_attrs_for=("spiketimes",))["Spikes"]
            db = read_rda(zf, "PhySplitDB.rda")["PhySplitDB"]

    counts = trial_counts(spikes)
    (HERE / "raw").mkdir(exist_ok=True)
    counts.to_csv(HERE / "raw" / "physplitdata_trial_counts.csv", **CSV_KW)

    db = db.reset_index(drop=True)
    db.columns = [str(c) for c in db.columns]
    cells = db[DB_COLS].copy()
    cells["old_odour_concentration"] = db["comments.IV"].astype("string").str.contains(
        "Old Odor Concentration", regex=False).fillna(False).astype(bool)
    for c in cells.columns:
        if cells[c].dtype == object:
            cells[c] = cells[c].map(lambda v: v if v is None or isinstance(v, float) else str(v).strip())
    cells = cells.sort_values("cell").reset_index(drop=True)
    cells.to_csv(HERE / "raw" / "physplitdata_cells.csv", **CSV_KW)
    print(f"{len(counts)} trial rows, {counts['cell'].nunique()} cells; {len(cells)} PhySplitDB rows")


if __name__ == "__main__":
    main()
