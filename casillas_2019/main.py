#!/usr/bin/env python
"""Workflow for casillas_2019 (link-only archive, STANDARDS.md §12.2).

Casillas M, Rafiee A, Majid A (2019). Iranian herbalists, but not cooks, are better at naming
odors than laypeople. Cognitive Science 43(6):e12763, doi 10.1111/cogs.12763.
16 dried, powdered herbs and spices were named twice by 45 Farsi speakers (attars, cooks,
laypeople) and rated on six 7-point scales; participants also answered a 10-item odor
awareness questionnaire.

The GitHub repository has no licence, so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads the input tables from marisacasillas/Attars-OdorNaming at commit 469276d
(sha256-checked) and writes stimuli.csv, subjects.csv, behavior_1.csv and behavior_2.csv to DIR
(default ~/.pyrfume-link-only/casillas_2019, or $PYRFUME_LINK_ONLY_DIR/casillas_2019).
Deterministic. The built tables are for your own use; do not commit or redistribute them.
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
                    help=f"directory for the built tables (default: {default}); must be outside the repo")
    ap.add_argument("--raw-dir", type=Path, default=None, help="download cache (default: OUT/raw)")
    args = ap.parse_args()
    args.out = args.out.resolve()
    if args.out == HERE or HERE in args.out.parents:
        raise SystemExit("--out must be outside the archive directory: link-only data are never committed")
    args.raw_dir = (args.raw_dir or args.out / "raw").resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    return args


def write_csv(df, out, name, index=True):
    df.to_csv(out / name, index=index, **CSV_KW)
    print(f"wrote {out / name} ({len(df)} rows)", file=sys.stderr)

import io
import re

import pandas as pd

# HerbDictionary.csv abbreviates two names; expanded to the paper's wording (§2.2: "dried orange
# blossom", "lemon verbena").
ENGLISH_FIX = {"orange blos.": "orange blossom", "lemon verb.": "lemon verbena"}
GROUP = {"Expert": "attar", "Cook": "cook", "Control": "layperson"}  # paper's group names
EXCLUDED = {"P09"}  # paper §2.1 / IranianHerbExperts.R: recruited as attar, herb trading not his main work
RATINGS = ["Intensity", "Familiarity", "Pleasantness", "Edibility", "Medicinal", "Frequency"]


def read_cr(path):
    """The source CSVs use old-Mac CR line endings."""
    text = path.read_bytes().decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
    df = pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)
    df.columns = [c.strip() for c in df.columns]
    return df.apply(lambda s: s.str.strip())


def flag(series, missing):
    """'1'/'0' -> True/False; the source's missing code -> blank."""
    out = series.map({"1": True, "0": False})
    assert series[out.isna()].eq(missing).all(), set(series[out.isna()])
    return out.astype("boolean")


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    naming = read_cr(raw["NamingTaskData.csv"])
    stim = read_cr(raw["StimulusInfo.csv"])
    herb = read_cr(raw["HerbDictionary.csv"])
    ptcp = read_cr(raw["ParticipantInfo.csv"])
    demo = read_cr(raw["DemographicInfo-anon.csv"])
    oa = read_cr(raw["OdorAwarenessTaskData.csv"])
    oa_q = {}
    for line in raw["OdorAwarenessQuestionIndex.txt"].read_bytes().decode("utf-8").replace("\r", "\n").split("\n"):
        m = re.match(r"^(OA\d+) = (.+)$", line.strip())
        if m:
            oa_q[m.group(1)] = m.group(2).strip()
    assert len(oa_q) == 10

    # --- stimuli: 16 herbs/spices + 10 questionnaire items -------------------------------------
    s1 = stim.merge(herb, left_on="StimulusID", right_on="Persian", how="left", validate="one_to_one")
    assert s1["English"].notna().all() and len(s1) == 16
    s1 = pd.DataFrame({
        "Stimulus": s1["StimulusID"],
        "name": s1["English"].replace(ENGLISH_FIX),
        "name_farsi_transliterated": s1["StimulusID"],
        "stimulus_type": "dried powdered herb or spice in a covered brown glass jar",
        "herb_use_type": s1["StimulusType"].str.lower(),
        "response_scale": "",
    })
    s2 = pd.DataFrame({
        "Stimulus": list(oa_q), "name": list(oa_q.values()), "name_farsi_transliterated": "",
        "stimulus_type": "survey question (short Odor Awareness Scale, adapted from Smeets et al. 2008)",
        "herb_use_type": "", "response_scale": "1 (never/not at all) to 5 (always/very much)",
    })
    stimuli = pd.concat([s1, s2]).set_index("Stimulus").sort_index()
    stimuli = stimuli.loc[:, (stimuli != "").any()]

    # --- subjects -------------------------------------------------------------------------------
    subj = ptcp.merge(demo, on="ShortID", how="outer", validate="one_to_one")
    assert len(subj) == 45 and subj["Group"].notna().all()
    assert (subj["Education"] == "Withheld_ContactAuthors").all()  # withheld by the authors: not used
    subjects = pd.DataFrame({
        "Subject": subj["ShortID"],
        "group": subj["Group"].map(GROUP),
        "age": subj["Age"].astype(int),
        "gender": subj["Gender"].str.lower(),
        "smoker": subj["Smoker"].map({"Yes": True, "No": False}).astype("boolean"),
        "has_cold": subj["HasCold"].map({"Yes": True, "No": False}).astype("boolean"),
        "has_other_illness": subj["HasOtherIllness"].map({"Yes": True, "No": False}).astype("boolean"),
        "excluded_in_paper": subj["ShortID"].isin(EXCLUDED),
    }).set_index("Subject").sort_index()
    # TestDate (day of testing) is not carried over: not needed, and dropped for privacy.

    # --- behavior_1: naming and ratings, one row per participant x odour ----------------------
    assert len(naming) == 720 and not naming.duplicated(["ShortID", "StimulusID"]).any()
    na = lambda s: s.replace("N/A", "")  # noqa: E731  "N/A" = no source-term response given
    b1 = pd.DataFrame({
        "Stimulus": naming["StimulusID"],
        "Subject": naming["ShortID"],
        "trial_order": naming["Order"].astype(int),
        "position_naming_1": naming["Order1"].astype(int),
        "position_naming_2": naming["Order2"].astype(int),
        "naming_1": na(naming["Naming1"]),
        "naming_2": na(naming["Naming2"]),
        # 999 = no response (the paper scores it as incorrect; kept blank here).
        "correct_naming_1": flag(naming["CorrectNaming1"], "999"),
        "correct_naming_2": flag(naming["CorrectNaming2"], "999"),
        "consistent": flag(naming["Consistency"], "N/A"),
    })
    for r in RATINGS:
        v = naming[r].astype(int)
        assert v.between(1, 7).all()
        b1[f"{r.lower()}_1_7"] = v
    b1 = b1.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")

    # --- behavior_2: odour awareness questionnaire ------------------------------------------
    b2 = oa.melt(id_vars="ShortID", var_name="Stimulus", value_name="rating_1_5")
    b2["rating_1_5"] = b2["rating_1_5"].astype(int)
    assert b2["rating_1_5"].between(1, 5).all() and len(b2) == 450
    b2 = (b2.rename(columns={"ShortID": "Subject"})[["Stimulus", "Subject", "rating_1_5"]]
          .assign(_q=lambda x: x["Stimulus"].str[2:].astype(int))
          .sort_values(["_q", "Subject"], kind="stable").drop(columns="_q").set_index("Stimulus"))

    assert set(b1.index) | set(b2.index) <= set(stimuli.index)
    assert set(b1["Subject"]) | set(b2["Subject"]) <= set(subjects.index)
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b1, args.out, "behavior_1.csv")
    write_csv(b2, args.out, "behavior_2.csv")


if __name__ == "__main__":
    main()
