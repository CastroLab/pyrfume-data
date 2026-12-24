#!/usr/bin/env python
"""Workflow for huang_2016 (link-only archive, STANDARDS.md §12.2).

Huang SF, Chen K, Wu JJ, et al. (2016). Odor Identification Test in Idiopathic REM-Behavior Disorder
and Parkinson's Disease in China. PLoS ONE 11(8): e0160199, doi 10.1371/journal.pone.0160199.
Data: Figshare 10.6084/m9.figshare.3493145 (no licence stated).

The Figshare record states no licence, so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads the Figshare xlsx (sha256-checked) and writes stimuli.csv, subjects.csv and
behavior_1.csv to DIR (default ~/.pyrfume-link-only/huang_2016, or $PYRFUME_LINK_ONLY_DIR/huang_2016).
Deterministic and byte-identical across runs. Do not commit or redistribute the built tables.

Privacy: the source ID column (hospital/study record numbers such as 'RBD418_29') is dropped;
subjects get pseudonymous IDs from the test, group and matched-triplet number.
"""

# ---------------------------------------------------------------------------
# Link-only plumbing (STANDARDS.md §12.2): [raw] files are downloaded from the commit-pinned
# source URLs in manifest.toml, verified (sha256 + size) and processed into --out, which must
# lie outside the repository. Nothing the source owns is committed.
# ---------------------------------------------------------------------------
import argparse
import hashlib
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
CSV_KW = dict(lineterminator="\n", encoding="utf-8")


def read_manifest():
    try:
        import tomllib

        with open(HERE / "manifest.toml", "rb") as fh:
            return tomllib.load(fh)
    except ImportError:  # Python < 3.11
        import toml

        return toml.load(HERE / "manifest.toml")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(raw_dir):
    """Download every [raw] entry (if absent) and verify sha256 + size. Returns name -> path."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, ent in read_manifest()["raw"].items():
        path = raw_dir / name
        if not path.exists():
            print(f"downloading {ent['url']}", file=sys.stderr)
            tmp = path.with_suffix(path.suffix + ".part")
            with urllib.request.urlopen(ent["url"], timeout=300) as r, open(tmp, "wb") as fh:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fh.write(chunk)
            tmp.replace(path)
        size, digest = path.stat().st_size, sha256(path)
        if size != ent["size_bytes"] or digest != ent["sha256"]:
            raise SystemExit(f"{path}: size {size} / sha256 {digest} do not match manifest.toml "
                             f"({ent['size_bytes']} / {ent['sha256']}); delete it and re-run")
        paths[name] = path
    return paths


def parse_args():
    default = Path(os.environ.get("PYRFUME_LINK_ONLY_DIR", Path.home() / ".pyrfume-link-only")) / ARCHIVE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=default,
                    help=f"directory for the built tables (default: {default}); must be outside the repository")
    ap.add_argument("--raw-dir", type=Path, default=None, help="download cache (default: OUT/raw)")
    args = ap.parse_args()
    args.out = args.out.resolve()
    repo = HERE.parent  # the pyrfume-data checkout
    if args.out == repo or repo in args.out.parents:
        raise SystemExit("--out must be outside the repository: link-only data are never committed")
    args.raw_dir = (args.raw_dir or args.out / "raw").resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    return args


def write_csv(df, out, name, index=True):
    df.to_csv(out / name, index=index, **CSV_KW)
    print(f"wrote {out / name} ({len(df)} rows)", file=sys.stderr)


import pandas as pd

XLSX = "DATA (SS-12 and the brief test).xlsx"
GROUPS = {0: "HC", 1: "iRBD", 2: "PD"}  # GROUP codes; block order in the sheet is HC, iRBD, PD
SS12 = ["orange", "leather", "cinnamon", "mint", "banana", "lemon", "liquorice", "coffee", "clove",
        "pineapple", "rose", "fish"]  # Sniffin' Sticks Screening 12 items, column order as released
BRIEF = ["orange", "mint", "coffee", "pineapple", "fish"]  # the 5-item brief test (validation sample)
# Clinical columns kept, renamed with units (article Table 1: duration in months; EDU H/L = >=9 / <9 years).
CLINICAL = {
    "AGE": "age_years", "SEX": "sex", "EDU": "education", "DUR": "disease_duration_months", "MMSE": "mmse",
    "UPDRS": "updrs", "HY": "hoehn_yahr", "PLMI": "plmi", "AHI": "ahi",
    "Tonic EMG activity index/chin": "tonic_emg_index_chin", "Phasic EMG activity index/chin": "phasic_emg_index_chin",
    "Tonic EMG activity index/legs": "tonic_emg_index_legs", "Phasic EMG activity index/legs": "phasic_emg_index_legs",
    "SCORE": "identification_score",
}
PRIVATE_DROPPED = ["ID"]  # hospital / study record numbers
MISMATCH = []  # (Subject, released SCORE, item sum or None if an item is blank)
# Checked 2026-12-24: SCORE differs from the item sum for ss12_HC_25 (8 vs 9) and ss12_iRBD_50
# (7 vs 5); ss12_iRBD_40 and ss12_iRBD_43 each have one blank item. Kept as released
# (identification_score = SCORE); item rows are what the source gives.
EXPECTED_MISMATCH = [("ss12_HC_25", 8, 9), ("ss12_iRBD_40", 6, None), ("ss12_iRBD_43", 5, None),
                     ("ss12_iRBD_50", 7, 5)]


def blocks(sheet, items, expected_n):
    """Split a sheet with three side-by-side group blocks (HC | iRBD | PD | PAIR) into long rows."""
    raw = pd.read_excel(sheet[0], sheet_name=sheet[1], header=None, dtype=object)
    header = [str(h).strip() for h in raw.iloc[1]]
    body = raw.iloc[2:].reset_index(drop=True)
    assert header[-1] == "PAIR"
    starts = [i for i, h in enumerate(header) if h == "GROUP"]
    assert len(starts) == 3
    ends = starts[1:] + [len(header) - 1]
    pair = body.iloc[:, -1].astype(int)
    assert list(pair) == list(range(1, expected_n + 1))
    subj, resp = [], []
    for s, e in zip(starts, ends):
        cols = header[s:e]
        blk = body.iloc[:, s:e].copy()
        blk.columns = cols
        g = blk["GROUP"].astype(int).unique()
        assert len(g) == 1
        assert cols[-len(items):] == items, cols
        grp = GROUPS[int(g[0])]
        blk = blk.drop(columns=PRIVATE_DROPPED + ["GROUP"])
        blk = blk.replace("/", pd.NA)  # '/' = not available (iRBD EMG indices)
        sid = [f"{sheet[2]}_{grp}_{p:02d}" for p in pair]
        meta = blk[[c for c in cols if c in CLINICAL]].rename(columns=CLINICAL)
        meta.insert(0, "Subject", sid)
        meta.insert(1, "test", sheet[2])
        meta.insert(2, "group", grp)
        meta.insert(3, "matched_set", pair.values)
        subj.append(meta)
        for it in items:
            v = pd.to_numeric(blk[it])
            assert set(v.dropna()) <= {0, 1}
            r = pd.DataFrame({"Stimulus": it, "Subject": sid, "correct": v.map({1: True, 0: False}).values})
            resp.append(r.dropna(subset=["correct"]))  # 2 blank item cells in the source: no row
        # The released SCORE should equal the item sum; record every subject where it does not.
        item_sum = blk[items].apply(pd.to_numeric).sum(axis=1, min_count=len(items))
        score = pd.to_numeric(blk["SCORE"])
        for p_, a, b in zip(pair, score, item_sum):
            if pd.isna(b) or a != b:
                MISMATCH.append((f"{sheet[2]}_{grp}_{p_:02d}", int(a), None if pd.isna(b) else int(b)))
    return pd.concat(subj, ignore_index=True), pd.concat(resp, ignore_index=True)


def build(path):
    s1, r1 = blocks((path, "the first test", "ss12"), SS12, 54)
    s2, r2 = blocks((path, "the second test", "brief"), BRIEF, 35)
    assert sorted(MISMATCH) == EXPECTED_MISMATCH, MISMATCH
    subjects = pd.concat([s1, s2], ignore_index=True).set_index("Subject").sort_index()
    for c in subjects.columns:
        if c in ("test", "group", "sex", "education"):
            continue
        subjects[c] = pd.to_numeric(subjects[c])
    for c in ("age_years", "identification_score", "disease_duration_months", "mmse", "updrs", "matched_set"):
        if c in subjects:
            subjects[c] = subjects[c].astype("Int64")
    subjects["education"] = subjects["education"].map({"H": ">=9 years", "L": "<9 years"})
    subjects = subjects.loc[:, subjects.notna().any()]
    b1 = pd.concat([r1, r2], ignore_index=True)
    b1["test"] = b1["Subject"].str.split("_").str[0]
    b1 = b1[["Stimulus", "Subject", "test", "correct"]]
    b1 = b1.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")
    stimuli = pd.DataFrame([dict(Stimulus=it, name=it, kit="Sniffin' Sticks Screening 12 (Burghart)",
                                 in_brief_test=it in BRIEF, stimulus_type="odor_pen") for it in SS12])
    stimuli = stimuli.set_index("Stimulus").sort_index()
    return stimuli, subjects, b1


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    stimuli, subjects, b1 = build(raw[XLSX])
    assert set(b1.index) <= set(stimuli.index) and set(b1["Subject"]) <= set(subjects.index)
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b1, args.out, "behavior_1.csv")


if __name__ == "__main__":
    main()
