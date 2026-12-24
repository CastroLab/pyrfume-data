#!/usr/bin/env python3
"""Validate pyrfume-data archives against STANDARDS.md.

Usage:
    python tools/validate_archive.py ARCHIVE [ARCHIVE ...]
    python tools/validate_archive.py --all            # every archive in the repo root
    python tools/validate_archive.py --counts ARCHIVE # also print row/cell/CID counts
    python tools/validate_archive.py --json ARCHIVE   # machine-readable output

Exit status is 1 if any archive has errors, else 0. Warnings never fail.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from pathlib import Path

import pandas as pd

try:
    import toml
except ImportError:  # pragma: no cover
    toml = None
try:
    import tomllib  # py3.11+
except ImportError:  # pragma: no cover
    tomllib = None
try:
    from rdkit import Chem, RDLogger  # optional

    RDLogger.DisableLog("rdApp.*")
except ImportError:
    Chem = None

VALIDATOR_VERSION = "1.2"
csv.field_size_limit(sys.maxsize)

TAGS = {
    "organism": {
        "human", "rodent", "mouse", "rat", "drosophila", "mosquito", "insect", "harpegnathos",
        "moth", "honeybee", "zebrafish", "fish", "celegans", "dog", "primate", "invitro",
        "nonbiological",
    },
    "data": {
        "odorCharacter", "intensity", "pleasantness", "familiarity", "threshold", "similarity",
        "discrimination", "identification", "receptorResponse", "electrophysiology", "imaging",
        "olfactoryBulb", "piriform", "antennalLobe", "behavior", "transcriptomics", "chemosensor",
        "gcOlfactometry", "physicochemical",
    },
    "stimuli": {"mixtures", "naturalProducts", "enantiomers"},
    "source": {"academic", "database", "industry", "crawled"},
}
ALL_TAGS = set().union(*TAGS.values())
REQUIRED_SOURCE = ["title", "authors", "year", "tags", "license", "license_url", "license_class", "accessed"]
LICENSE_CLASSES = {"open", "oa_supplement", "nc", "link_only"}
# Files a link_only archive may commit (everything else must stay at the source).
LINK_ONLY_ALLOWED = re.compile(r"^(manifest\.toml|README\.md|LICENSE|cids_cache\.json|[A-Za-z0-9_]+\.py)$")
MOLECULE_COLS = ["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]
UNLISTED_OK = {"manifest.toml", "LICENSE", "README.md", "cids_cache.json", "qc_report.json", ".gitattributes"}
NAME_RE = re.compile(r"^[a-z]+_(19|20)\d{2}[a-z]?$")
DB_NAME_RE = re.compile(r"^[a-z][a-z0-9]+$")
SHA_RE = re.compile(r"^[0-9a-f]{64}$")
MOJIBAKE_RE = re.compile("[\u00c2\u00c3\u00e2][\u0080-\u00bf\u201a-\u203a\u20ac\u2122\u0152\u0153\u0160\u0161\u0178\u017d\u017e]|\ufffd")
MAX_FILE = 50 * 1024 * 1024
MAX_ARCHIVE = 200 * 1024 * 1024
NON_ARCHIVES = {"tools", "registry", ".github", "molecules", "mordred", "morgan", "embedding", "prediction_targets"}
DATA_EXT = {".csv", ".tsv", ".txt", ".xlsx", ".xls", ".json", ".h5", ".hdf5", ".nwb", ".mat", ".pkl",
            ".npy", ".npz", ".parquet", ".zip", ".gz", ".sdf", ".pdf", ".docx"}


class Report:
    def __init__(self, archive: str):
        self.archive = archive
        self.errors: list[str] = []
        self.warnings: list[str] = []
        self.counts: dict = {}

    def err(self, code: str, msg: str):
        self.errors.append(f"{code}: {msg}")

    def warn(self, code: str, msg: str):
        self.warnings.append(f"{code}: {msg}")

    @property
    def ok(self):
        return not self.errors

    def as_dict(self):
        return {"archive": self.archive, "ok": self.ok, "errors": self.errors,
                "warnings": self.warnings, "counts": self.counts}


def load_toml(path: Path):
    if tomllib is not None:
        with open(path, "rb") as fh:
            return tomllib.load(fh)
    return toml.load(path)


def read_table(path: Path, rep: Report):
    """Read CSV/TSV as strings. Returns DataFrame or None."""
    raw = path.read_bytes()
    if raw.startswith(b"version https://git-lfs"):
        rep.warn("lfs_stub", f"{path.name} is a Git LFS pointer; content not checked")
        return None
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        rep.err("encoding", f"{path.name} is not valid UTF-8 ({e.reason} at byte {e.start})")
        text = raw.decode("utf-8", errors="replace")
    if text.startswith("\ufeff"):
        rep.warn("bom", f"{path.name} starts with a UTF-8 BOM")
        text = text[1:]
    m = MOJIBAKE_RE.search(text)
    if m:
        line = text.count("\n", 0, m.start()) + 1
        rep.err("mojibake", f"{path.name} line {line} contains mis-decoded text {text[max(0, m.start()-10):m.end()+10]!r}")
    sep = "\t" if path.suffix == ".tsv" else ","
    try:
        from io import StringIO
        return pd.read_csv(StringIO(text), sep=sep, dtype=str, keep_default_na=False, na_values=[""])
    except Exception as e:  # noqa: BLE001
        rep.err("parse", f"{path.name} could not be parsed as {'TSV' if sep == chr(9) else 'CSV'}: {e}")
        return None


def is_int_str(s) -> bool:
    if s is None or (isinstance(s, float) and pd.isna(s)):
        return False
    s = str(s).strip()
    if re.fullmatch(r"\d+", s):
        return True
    return bool(re.fullmatch(r"\d+\.0+", s))


def to_int(s):
    return int(float(str(s).strip()))


def check_manifest(adir: Path, rep: Report, strict: bool):
    mpath = adir / "manifest.toml"
    if not mpath.exists():
        rep.err("manifest_missing", "manifest.toml not found")
        return None
    try:
        man = load_toml(mpath)
    except Exception as e:  # noqa: BLE001
        rep.err("manifest_parse", f"manifest.toml does not parse: {e}")
        return None
    src = man.get("source")
    if not isinstance(src, dict):
        rep.err("manifest_source", "missing [source] section")
        src = {}
    for key in REQUIRED_SOURCE:
        if key not in src or src[key] in ("", None):
            rep.err("manifest_key", f"[source] missing required key '{key}'")
    if not (src.get("doi") or src.get("url")):
        rep.err("manifest_key", "[source] needs 'doi' or 'url'")
    doi = str(src.get("doi", ""))
    if doi and (doi.startswith("http") or doi.lower().startswith("doi:")):
        rep.warn("doi_format", f"doi should be bare (10.xxxx/...), got {doi!r}")
    if "year" in src and not isinstance(src["year"], int):
        rep.err("manifest_year", f"year must be an integer, got {src['year']!r}")
    if "license_class" in src and src["license_class"] not in LICENSE_CLASSES:
        rep.err("license_class", f"license_class must be one of {sorted(LICENSE_CLASSES)}, got {src['license_class']!r}")
    if src.get("license_class") in ("nc", "link_only") and not str(src.get("terms", "")).strip():
        rep.err("license_terms", f"license_class {src.get('license_class')!r} requires [source] terms (exact quoted terms of use)")
    if "license_url" in src and not str(src["license_url"]).startswith("http"):
        rep.err("license_url", "license_url must be an http(s) URL")
    if "accessed" in src:
        acc = src["accessed"]
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(acc)):
            rep.err("accessed", f"accessed must be an ISO date, got {acc!r}")
    tags = [t.strip() for t in str(src.get("tags", "")).split(";") if t.strip()]
    bad = [t for t in tags if t not in ALL_TAGS]
    if bad:
        rep.err("tags_vocab", f"tags not in controlled vocabulary: {bad}")
    if tags:
        if not set(tags) & TAGS["organism"]:
            rep.err("tags_organism", "needs at least one organism tag")
        if not set(tags) & TAGS["data"]:
            rep.err("tags_data", "needs at least one data tag")
        n_src = len(set(tags) & TAGS["source"])
        if n_src != 1:
            rep.err("tags_source", f"needs exactly one source tag, has {n_src}")

    listed: dict[str, str] = {}
    for section in ("raw", "processed", "code"):
        sec = man.get(section, {}) or {}
        if not isinstance(sec, dict):
            rep.err("manifest_section", f"[{section}] must be a table")
            continue
        for fname, val in sec.items():
            if fname in listed:
                rep.err("manifest_dup", f"{fname} listed in both [{listed[fname]}] and [{section}]")
            listed[fname] = section
            remote = isinstance(val, dict)
            if remote:
                if section != "raw":
                    rep.err("remote_section", f"{fname}: remote entries only allowed in [raw]")
                url = str(val.get("url", ""))
                if not url.startswith("https://"):
                    rep.err("remote_url", f"{fname}: remote entry needs an https url")
                if re.search(r"dropbox\.com|drive\.google\.com", url):
                    rep.err("remote_host", f"{fname}: Dropbox/Google Drive are not durable hosts")
                if not SHA_RE.match(str(val.get("sha256", ""))):
                    rep.err("remote_sha256", f"{fname}: sha256 must be 64 lowercase hex chars")
                if not isinstance(val.get("size_bytes"), int):
                    rep.err("remote_size", f"{fname}: size_bytes must be an integer")
                if not val.get("description"):
                    rep.warn("remote_desc", f"{fname}: remote entry has no description")
                continue
            if not (adir / fname).exists():
                rep.err("listed_missing", f"{fname} is listed in [{section}] but does not exist")
    present = [p for p in adir.rglob("*") if p.is_file() and "__pycache__" not in p.parts
               and ".ipynb_checkpoints" not in p.parts]
    for p in present:
        rel = p.relative_to(adir).as_posix()
        if rel in UNLISTED_OK or rel in listed:
            continue
        if p.suffix == ".pyc":
            rep.err("pyc", f"{rel}: compiled Python must not be committed")
            continue
        rep.err("unlisted_file", f"{rel} is not listed in the manifest")
    if strict and "main.py" not in listed and not any(f.endswith(".py") for f in listed):
        rep.err("no_workflow", "no main.py in [code]")
    if strict and not (adir / "main.py").exists():
        rep.err("no_main", "main.py is required")
    if strict and not ((adir / "LICENSE").exists() or src.get("license")):
        rep.err("no_license", "LICENSE file or [source] license required")
    return man


def check_sizes(adir: Path, rep: Report):
    total = 0
    for p in adir.rglob("*"):
        if p.is_file():
            sz = p.stat().st_size
            total += sz
            if sz > MAX_FILE:
                rep.err("file_size", f"{p.relative_to(adir)} is {sz/1e6:.1f} MB (> 50 MB)")
    if total > MAX_ARCHIVE:
        rep.err("archive_size", f"archive is {total/1e6:.1f} MB (> 200 MB)")
    rep.counts["bytes"] = total


def check_molecules(adir: Path, rep: Report):
    path = adir / "molecules.csv"
    if not path.exists():
        return None
    df = read_table(path, rep)
    if df is None:
        return None
    cols = list(df.columns)
    if cols != MOLECULE_COLS:
        rep.err("molecules_columns", f"columns must be exactly {MOLECULE_COLS}, got {cols}")
    if "CID" not in df.columns:
        return None
    cid = df["CID"]
    bad = cid[~cid.map(is_int_str)]
    if len(bad):
        rep.err("molecules_cid_int", f"{len(bad)} CID values are not positive integers, e.g. {bad.head(3).tolist()}")
    good = cid[cid.map(is_int_str)].map(to_int)
    if (good <= 0).any():
        rep.err("molecules_cid_pos", "CIDs must be positive")
    dups = good[good.duplicated()]
    if len(dups):
        rep.err("molecules_cid_dup", f"{len(dups)} duplicate CIDs, e.g. {dups.head(3).tolist()}")
    if not good.is_monotonic_increasing:
        rep.warn("molecules_sort", "molecules.csv not sorted by CID")
    for col in ("MolecularWeight", "IsomericSMILES"):
        if col in df.columns:
            n = df[col].isna().sum()
            if n:
                rep.err("molecules_blank", f"{n} blank values in {col}")
    if "MolecularWeight" in df.columns:
        mw = pd.to_numeric(df["MolecularWeight"], errors="coerce")
        if mw[df["MolecularWeight"].notna()].isna().any():
            rep.err("molecules_mw", "non-numeric MolecularWeight values")
    if Chem is not None and "IsomericSMILES" in df.columns:
        bad_smi = [s for s in df["IsomericSMILES"].dropna() if Chem.MolFromSmiles(s) is None]
        if bad_smi:
            rep.warn("molecules_smiles", f"{len(bad_smi)} SMILES fail RDKit parsing, e.g. {bad_smi[:3]}")
    return set(good.tolist())


def first_col(df):
    return df.columns[0] if len(df.columns) else None


def check_generic_table(name: str, df: pd.DataFrame, rep: Report):
    empty = [c for c in df.columns if df[c].isna().all()]
    if empty and len(df):
        rep.err("empty_column", f"{name}: fully empty columns {empty[:5]}")
    unnamed = [c for c in df.columns if str(c).startswith("Unnamed:") or str(c).strip() == ""]
    if unnamed:
        rep.warn("unnamed_column", f"{name}: unnamed columns {unnamed[:5]} (index written without a name?)")
    ndup = int(df.duplicated().sum())
    if ndup:
        rep.warn("duplicate_rows", f"{name}: {ndup} exact duplicate rows")


def check_tables(adir: Path, rep: Report, mol_cids, strict: bool, processed=None):
    stim_ids = None
    stim_path = adir / "stimuli.csv"
    tables = {}
    for p in sorted(adir.glob("*.csv")) + sorted(adir.glob("*.tsv")):
        df = read_table(p, rep)
        if df is not None:
            tables[p.name] = df
            if p.name != "molecules.csv":
                check_generic_table(p.name, df, rep)

    if "stimuli.csv" in tables:
        st = tables["stimuli.csv"]
        if first_col(st) != "Stimulus":
            rep.err("stimuli_index", f"first column of stimuli.csv must be 'Stimulus', got {first_col(st)!r}")
        if "Stimulus" in st.columns:
            if st["Stimulus"].isna().any():
                rep.err("stimuli_blank", "blank Stimulus IDs")
            d = st["Stimulus"][st["Stimulus"].duplicated()]
            if len(d):
                rep.err("stimuli_dup", f"{len(d)} duplicate Stimulus IDs, e.g. {d.head(3).tolist()}")
            stim_ids = set(st["Stimulus"].dropna())
        if "CID" in st.columns:
            c = st["CID"].dropna()
            badint = c[~c.map(is_int_str)]
            if len(badint):
                rep.err("stimuli_cid_int", f"{len(badint)} non-integer CIDs in stimuli.csv, e.g. {badint.head(3).tolist()}")
            cids = set(c[c.map(is_int_str)].map(to_int))
            unres = st["CID"].isna()
            if "Mixture" in st.columns:  # mixtures have no CID by convention
                unres &= st["Mixture"].isna()
            rep.counts["unresolved_stimuli"] = int(unres.sum())
            if mol_cids is not None:
                missing = cids - mol_cids
                if missing:
                    rep.err("stimuli_cid_missing", f"{len(missing)} CIDs in stimuli.csv not in molecules.csv, e.g. {sorted(missing)[:5]}")
            elif cids:
                rep.err("no_molecules", "stimuli.csv has CIDs but molecules.csv is missing")
        if "Mixture" in st.columns:
            if "mixtures.csv" not in tables:
                rep.err("mixtures_missing", "stimuli.csv references Mixture but mixtures.csv is missing")
            else:
                mx = set(tables["mixtures.csv"].iloc[:, 0].dropna())
                ref = set(st["Mixture"].dropna())
                if ref - mx:
                    rep.err("mixture_ref", f"{len(ref - mx)} Mixture IDs not in mixtures.csv")
    elif strict:
        rep.err("stimuli_missing", "stimuli.csv is required")

    if "mixtures.csv" in tables and mol_cids is not None:
        mx = tables["mixtures.csv"]
        if "CID" in mx.columns:
            c = mx["CID"].dropna()
            cids = set(c[c.map(is_int_str)].map(to_int))
            missing = cids - mol_cids
            if missing:
                rep.err("mixture_cid_missing", f"{len(missing)} mixture component CIDs not in molecules.csv")

    subj_ids = None
    if "subjects.csv" in tables:
        sb = tables["subjects.csv"]
        if first_col(sb) != "Subject":
            rep.err("subjects_index", f"first column of subjects.csv must be 'Subject', got {first_col(sb)!r}")
        if "Subject" in sb.columns:
            d = sb["Subject"][sb["Subject"].duplicated()]
            if len(d):
                rep.err("subjects_dup", f"{len(d)} duplicate Subject IDs")
            subj_ids = set(sb["Subject"].dropna())

    meas = [n for n in tables if re.match(r"^(behavior|physiology)(_\w+)?\.csv$", n)]
    if strict and not meas:
        rep.err("no_measurements", "no behavior*.csv or physiology*.csv table")
    for n in meas:
        df = tables[n]
        refcols = [c for c in df.columns if c in ("Stimulus", "StimulusA", "StimulusB")]
        if strict and (not refcols or df.columns[0] not in ("Stimulus", "StimulusA")):
            rep.err("measure_index", f"{n}: first column must be Stimulus or StimulusA")
        if stim_ids is not None:
            for c in refcols:
                vals = set(df[c].dropna())
                missing = vals - stim_ids
                if missing:
                    rep.err("measure_stim_ref", f"{n}.{c}: {len(missing)} values not in stimuli.csv, e.g. {sorted(missing)[:3]}")
        if "Subject" in df.columns:
            if subj_ids is None:
                if strict:
                    rep.err("subjects_missing", f"{n} has Subject column but subjects.csv is missing")
            else:
                missing = set(df["Subject"].dropna()) - subj_ids
                if missing:
                    rep.err("measure_subj_ref", f"{n}.Subject: {len(missing)} values not in subjects.csv")

    # Counts cover processed tables only (raw copies would double-count).
    counted = {n: df for n, df in tables.items() if processed is None or n in processed}
    rows = sum(len(df) for df in counted.values())
    cells = sum(int(df.notna().sum().sum()) for df in counted.values())
    rep.counts.update({
        "tables": len(tables), "rows": rows, "cells": cells,
        "measurement_rows": sum(len(tables[n]) for n in meas),
        "unique_cids": len(mol_cids) if mol_cids is not None else 0,
        "n_stimuli": len(stim_ids) if stim_ids is not None else 0,
    })
    return mol_cids


def check_link_only(adir: Path, man: dict, rep: Report):
    """STANDARDS §12.2: link-only archives commit metadata and code only."""
    for f in sorted(adir.iterdir()):
        if f.is_file() and not LINK_ONLY_ALLOWED.match(f.name):
            rep.err("link_only_file", f"link_only archive must not commit data file {f.name}")
        if f.is_dir():
            rep.err("link_only_file", f"link_only archive must not contain directory {f.name}/")
    raw = man.get("raw") or {}
    if not raw:
        rep.err("link_only_raw", "link_only archive needs [raw] entries with url, sha256, size_bytes")
    for name, ent in raw.items():
        if not isinstance(ent, dict) or not ent.get("url"):
            rep.err("link_only_raw", f"[raw] {name!r} must be an inline table with url (and sha256, size_bytes)")
        elif not re.fullmatch(r"[0-9a-f]{64}", str(ent.get("sha256", ""))):
            rep.warn("link_only_sha", f"[raw] {name!r} has no sha256 (allowed only if the source is gated; say so in extra)")
    outs = man.get("outputs")
    if not isinstance(outs, dict) or not outs:
        rep.err("link_only_outputs", "link_only archive needs an [outputs] table: built file name = description")
    else:
        for name, desc in outs.items():
            if not isinstance(desc, str) or not desc.strip():
                rep.err("link_only_outputs", f"[outputs] {name!r} needs a non-empty description string")
            if not re.fullmatch(r"(molecules|stimuli|subjects|mixtures|(behavior|physiology)(_\d+)?|[a-z0-9_]+)\.csv", name):
                rep.err("link_only_outputs", f"[outputs] {name!r} must be a lowercase .csv table name")
    if man.get("processed"):
        rep.err("link_only_processed", "link_only archive must not have [processed]; list built tables under [outputs]")
    if not (adir / "main.py").exists():
        rep.err("link_only_main", "link_only archive needs main.py that builds the standard tables locally")
    if not str((man.get("source") or {}).get("terms", "")).strip():
        rep.err("link_only_terms", "link_only archive needs [source] terms = exact quoted terms of use")


def validate(adir: Path, strict: bool = True) -> Report:
    rep = Report(adir.name)
    if not (NAME_RE.match(adir.name) or DB_NAME_RE.match(adir.name)):
        rep.err("archive_name", "archive name must match surname_year[a-z] (or a lowercase database name)")
    man = check_manifest(adir, rep, strict)
    check_sizes(adir, rep)
    if man and (man.get("source") or {}).get("license_class") == "link_only":
        check_link_only(adir, man, rep)
        rep.counts["link_only"] = 1
        rep.counts["_mol_cids"] = set()
        return rep
    mol = check_molecules(adir, rep)
    processed = set((man or {}).get("processed", {}) or {}) if man else None
    check_tables(adir, rep, mol, strict, processed)
    rep.counts["_mol_cids"] = mol or set()
    return rep


def find_archives(root: Path):
    return sorted(p for p in root.iterdir() if p.is_dir() and (p / "manifest.toml").exists()
                  and p.name not in NON_ARCHIVES and not p.name.startswith("."))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archives", nargs="*", help="archive directories")
    ap.add_argument("--all", action="store_true", help="validate every archive under --root")
    ap.add_argument("--root", default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument("--json", action="store_true", help="print JSON")
    ap.add_argument("--counts", action="store_true", help="print row/cell/CID counts")
    ap.add_argument("--quiet", action="store_true", help="only print summary lines")
    args = ap.parse_args(argv)

    dirs = [Path(a).resolve() for a in args.archives]
    if args.all:
        dirs += find_archives(Path(args.root))
    if not dirs:
        ap.error("give archive directories or --all")

    reports = [validate(d) for d in dirs]
    all_cids = set().union(*(r.counts.pop("_mol_cids") for r in reports))
    totals = {"archives": len(reports), "passing": sum(r.ok for r in reports),
              "rows": sum(r.counts.get("rows", 0) for r in reports),
              "measurement_rows": sum(r.counts.get("measurement_rows", 0) for r in reports),
              "cells": sum(r.counts.get("cells", 0) for r in reports),
              "unique_cids": len(all_cids)}

    if args.json:
        print(json.dumps({"validator_version": VALIDATOR_VERSION, "reports": [r.as_dict() for r in reports],
                          "totals": totals}, indent=2, default=str))
    else:
        for r in reports:
            status = "PASS" if r.ok else "FAIL"
            print(f"[{status}] {r.archive}: {len(r.errors)} errors, {len(r.warnings)} warnings")
            if not args.quiet:
                for e in r.errors:
                    print(f"    ERROR   {e}")
                for w in r.warnings:
                    print(f"    warning {w}")
            if args.counts:
                c = r.counts
                print(f"    counts  rows={c.get('rows', 0)} measurement_rows={c.get('measurement_rows', 0)} "
                      f"cells={c.get('cells', 0)} unique_cids={c.get('unique_cids', 0)} "
                      f"stimuli={c.get('n_stimuli', 0)} unresolved={c.get('unresolved_stimuli', 0)} "
                      f"bytes={c.get('bytes', 0)}")
        if args.counts or len(reports) > 1:
            print(f"TOTAL archives={totals['archives']} passing={totals['passing']} rows={totals['rows']} "
                  f"measurement_rows={totals['measurement_rows']} cells={totals['cells']} "
                  f"unique_cids={totals['unique_cids']}")
    return 0 if all(r.ok for r in reports) else 1


if __name__ == "__main__":
    sys.exit(main())
