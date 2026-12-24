#!/usr/bin/env python
"""Workflow for flegr_2018 (link-only archive, STANDARDS.md §12.2).

Flegr J, Milinski M, Kaňková Š, Hůla M, Hlaváčová J, Sýkorová K (2018). Latent toxoplasmosis and
olfactory functions of Rh positive and Rh negative subjects. PLoS ONE 13(12): e0209773,
doi 10.1371/journal.pone.0209773. Raw data: Figshare 10.6084/m9.figshare.5531863 (no licence stated).

The Figshare record states no licence, so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads S1rawData.xls from Figshare (sha256-checked) and writes stimuli.csv, subjects.csv and
behavior_1.csv to DIR (default ~/.pyrfume-link-only/flegr_2018, or $PYRFUME_LINK_ONLY_DIR/flegr_2018).
Deterministic and byte-identical across runs. The built tables are for your own use; do not commit
or redistribute them.

Privacy: the source has no names or IDs; subjects are numbered by source row order.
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

# Source column prefix -> (Stimulus id, English name, preparation as described in the article's
# "Perfume ingredients" / "Cat urine" sections, number of presentations per session).
STIMULI = {
    "jasmin": ("jasmine", "jasmine absolute", "Jasmin absolue (Primavera 10150), 20 ul + 6.38 ml base "
               "(70 g ethanol 99.8% + 10 g distilled water); final dilution 1:320; two drops on a smelling strip", 2),
    "moschus": ("musk", "musk (Moschuskörner)", "Moschuskörner 15% in ethanol (Primavera 11128), 0.8 ml + 3.2 ml base; "
                "final dilution 1:5; two drops on a smelling strip", 2),
    "ambra": ("ambergris", "ambergris (Ambra grau)", "Ambra grau (Essencia 60-2350-0), 1 g in 80 ml base, macerated "
              "24 h at 50 C with Tween 80, filtered; final dilution 1:65; two drops on a smelling strip", 2),
    "zibet": ("civet", "civet absolute (Zibet)", "Zibet absolue (Essencia 60-4250-0), 1 g in 80 ml base, macerated "
              "24 h at 50 C with Tween 80, filtered, diluted 1:2.5; final dilution 1:162.5; two drops on a smelling strip", 2),
    "neutral": ("solvent_blank", "solvent only (neutral)", "base mixture only (70 g ethanol 99.8% + 10 g distilled "
                "water); two drops on a smelling strip", 1),
    "urine": ("cat_urine", "cat urine", "undiluted pooled urine of five female cats on filter paper: 10 ul for women, "
              "20 ul for men (frozen at -18 C, thawed 10 min before testing)", 1),
}
# Source columns per stimulus (spelling as released: 'plasant', 'Intesity', Czech 'intenzita', 'barva' = colour).
COLS = {
    "jasmin": ("jasminPleasant", "jasminIntesity", "jasminColor"),
    "moschus": ("moschusPleasant", "moschusIntensity", "moschusColor"),
    "ambra": ("AmbraPleasant", "AmbraIntensity", "AmbraColor"),
    "zibet": ("ZibetPleasant", "ZibetIntensity", "ZibetColor"),
    "neutral": ("neutralPleasant", "neutralIntensity", "neutralColor"),
    "urine": ("urine_plasant", "urine_intenzita", "urine_barva"),
}
EXPECTED_COLS = ["variant", "sex", "toxoplasmosis", "Rh", "age", "odorIdent_free", "odorIdend_forced"] + [
    c for v in COLS.values() for c in v]


def load(path):
    d = pd.read_excel(path, sheet_name="S1rawData", engine="xlrd")
    assert sorted(d.columns) == sorted(EXPECTED_COLS), list(d.columns)
    assert len(d) == 123, len(d)  # 62 infected + 61 non-infected (article Methods)
    d.insert(0, "Subject", range(1, len(d) + 1))  # the source has no subject ID: row order
    return d


def build(d):
    stimuli = pd.DataFrame(
        [dict(Stimulus=sid, name=name, raw_name=src, preparation=prep, presentations_per_session=n,
              stimulus_type="natural_product" if src not in ("neutral",) else "solvent_blank")
         for src, (sid, name, prep, n) in STIMULI.items()]
    ).set_index("Stimulus").sort_index()

    # Article: sex coded 1 = men, 0 = women (crosstab: 17 Rh-negative men, 30 Rh-negative women, as in
    # the Results). toxoplasmosis and Rh: 1 = positive.
    subjects = d[["Subject", "variant", "sex", "toxoplasmosis", "Rh", "age", "odorIdent_free", "odorIdend_forced"]].copy()
    subjects["sex"] = subjects["sex"].map({1: "M", 0: "F"})
    subjects["toxoplasmosis"] = subjects["toxoplasmosis"].map({1: True, 0: False})
    subjects["Rh_positive"] = subjects.pop("Rh").map({1: True, 0: False})
    subjects = subjects.rename(columns={
        "variant": "presentation_order_variant",
        "odorIdent_free": "sniffin_sticks_12_free_identification_score",  # as released (half points occur)
        "odorIdend_forced": "sniffin_sticks_12_forced_choice_score_0_12",
    }).set_index("Subject")

    rows = []
    for src, (pl, it, co) in COLS.items():
        part = d[["Subject", pl, it, co]].rename(columns={
            pl: "pleasantness_unspecified_unit", it: "intensity_reversed_unspecified_unit",
            co: "color_code_as_released"})
        part.insert(0, "Stimulus", STIMULI[src][0])
        rows.append(part)
    b1 = pd.concat(rows, ignore_index=True)
    vals = ["pleasantness_unspecified_unit", "intensity_reversed_unspecified_unit", "color_code_as_released"]
    b1 = b1.dropna(subset=vals, how="all")  # missing cells stay empty; no row is fully empty
    b1 = b1.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")
    return stimuli, subjects, b1


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    d = load(raw["S1rawData.xls"])
    stimuli, subjects, b1 = build(d)
    assert set(b1.index) <= set(stimuli.index) and set(b1["Subject"]) <= set(subjects.index)
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b1, args.out, "behavior_1.csv")


if __name__ == "__main__":
    main()
