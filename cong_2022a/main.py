#!/usr/bin/env python
"""Link-only workflow for cong_2022a (STANDARDS.md §12.2): the supporting-information-only parts of
Cong et al. 2022.

Cong X, Ren W, Pacalon J, et al. (2022) Large-Scale G Protein-Coupled Olfactory Receptor-Ligand
Pairing. ACS Cent Sci 8(3):379-387. doi:10.1021/acscentsci.1c01495 (PMC8949627).

The test set and the compiled training set of this paper are committed, under the authors' GPL-3.0
license, in the sibling archive cong_2022 (built from github.com/chemosim-lab/OlfactoryReceptors).
The article's supporting information (SI) is CC BY-NC-ND 4.0 (no derivatives) and holds three things
the GPL repository does not; this script builds only those, locally, never in the repository:

  physiology_1.csv  Table S5 (SI PDF p. S9): EC50 (uM) with 95% CI, or '-' (no significant response
                    up to 1 mM), for the newly identified pairs; printed text kept in raw_ec50.
  physiology_2.csv  the 3 test-set pairs that are in SI Data File S2 sheet C but not in the GPL test
                    set (hOR52M1 x citral / nonanal / nonanoic acid), with the RF models that selected
                    them (sheet C).
  physiology_3.csv  the compiled training set as listed in SI Data File S1 sheet A, one row per
                    literature record, with source_reference and source_doi (the GPL file has no
                    references). 15,752 rows; 25 pairs appear twice (different references).
  stimuli.csv, molecules.csv, subjects.csv
                    the rows of the committed cong_2022 tables used by the tables above (same
                    Stimulus = source PubChem CID and Subject = source receptor name), so the two
                    archives join directly. No PubChem lookup happens here: CIDs and their review
                    come from ../cong_2022 (stimuli.csv, molecules.csv, cids_cache.json).

As a QC step the script asserts that everything else in the SI agrees with the committed GPL tables:
the other 438 test pairs and labels, the unique training pairs and labels, the Orphan/Deorphanized
status (SI2 sheet B) and the odorant CID/CAS/SMILES list (SI2 sheet C).

Usage
    python main.py              # downloads the three SI files from the PMC Open Access bucket
                                # (sha256 + size verified, only if absent) to OUT/raw/ and writes the
                                # tables to OUT = $PYRFUME_BUILD_DIR/cong_2022a
                                # (default ~/.cache/pyrfume-data/cong_2022a), never into the repo
    python main.py --out DIR    # same, into DIR (raw files go to DIR/raw/)

Deterministic: two runs give byte-identical outputs. Network only for the SI download.
Deps: pandas, openpyxl, requests (download only), pypdf (Table S5 exists only in the SI PDF;
pure-Python, no system libraries).
"""
import argparse
import hashlib
import os
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
SIBLING = HERE.parent / "cong_2022"  # committed GPL-3.0 archive (same PR / repository)
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8949627.1/"
RAW = {  # name: (sha256, size_bytes) as downloaded 2026-12-23 (re-verified 2026-12-24)
    "oc1c01495_si_001.pdf": ("60ad03b4ffef9ada5f961a4aeccd2751b8da8c9e9000952d04b7cbd5b416c6c9", 1511811),
    "oc1c01495_si_002.xlsx": ("f831f1272b93a07309da44142f7ba5262c257257ae89be75c147b00605f5114e", 360979),
    "oc1c01495_si_003.xlsx": ("72e3e81ccde0ab675e53fb3eb987176b7e6995b43bc94ef63646742b7fd627a4", 294105),
}
MODELS = ["poc17", "poc20", "poc27", "poc60", "TM191"]  # order of the 8-column blocks in SI3 sheet C


# ---------------------------------------------------------------- raw files
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(raw_dir):
    raw_dir.mkdir(parents=True, exist_ok=True)
    for name, (digest, size) in RAW.items():
        p = raw_dir / name
        if not p.exists():
            import requests
            print(f"downloading {BUCKET}{name}")
            r = requests.get(BUCKET + name, timeout=120)
            r.raise_for_status()
            tmp = p.with_suffix(p.suffix + ".part")
            tmp.write_bytes(r.content)
            tmp.rename(p)
        got = sha256(p)
        if got != digest or p.stat().st_size != size:
            sys.exit(f"{p}: sha256 {got} / {p.stat().st_size} B != expected {digest} / {size} B")
    return {n: raw_dir / n for n in RAW}


def na_to_blank(v):
    """The workbooks write missing values as the string 'NA'."""
    if v is None or (isinstance(v, float) and v != v):  # None / NaN (empty cell)
        return None
    if isinstance(v, str):
        v = v.strip()
        return None if v in ("", "NA") else v
    return v


# ---------------------------------------------------------------- readers
def read_odorants(si2):
    """SI2 sheet (C): Odorant, PubChem CID, CAS, SMILES for the 244 named odorants."""
    df = pd.read_excel(si2, sheet_name="(C) odorants", dtype=object)
    df.columns = ["name", "CID", "CAS", "source_smiles"]
    for c in df.columns:
        df[c] = df[c].map(na_to_blank)  # several names carry trailing spaces; strip
    df = df.astype(object).where(df.notna(), None)
    df["CID"] = df["CID"].astype(int)
    assert df["CID"].is_unique
    return df


def read_training(si2):
    """SI2 sheet (A): compiled literature pairs. Responsive 'yes'/'no'."""
    df = pd.read_excel(si2, sheet_name="(A) OR-odorant pairs", dtype=object)
    df.columns = ["Subject", "CID", "responsive", "source_reference", "source_doi"]
    for c in df.columns:
        df[c] = df[c].map(na_to_blank)
    df["CID"] = df["CID"].astype(int)
    assert set(df["responsive"]) == {"yes", "no"}, set(df["responsive"])
    df["responsive"] = df["responsive"].eq("yes")
    status = pd.read_excel(si2, sheet_name="(B) ORs", dtype=object)
    status.columns = ["Subject", "training_status"]
    return df, status


def read_test(si3):
    """SI3 sheet (C): 5 model blocks x (pair key, 3 replicate RF probabilities, mean, SD, in vitro)."""
    raw = pd.read_excel(si3, sheet_name="(C) prediction vs in vitro test", header=None, dtype=object)
    assert [raw.iat[0, 8 * k] for k in range(5)] == MODELS
    recs = []
    for k, model in enumerate(MODELS):
        c = 8 * k
        assert raw.iat[1, c] == "ORgene-odorantCID" and raw.iat[1, c + 6] == "In vitro response"
        blk = raw.iloc[2:, [c, c + 6]].dropna(subset=[c])
        for key, resp in zip(blk[c], blk[c + 6]):
            gene, cid = str(key).rsplit("_", 1)
            resp = na_to_blank(resp)
            recs.append({"Subject": gene, "CID": int(cid), "model": model,
                         "resp": None if resp is None else int(resp)})
    df = pd.DataFrame(recs)
    panel = df[["Subject", "CID"]].drop_duplicates()  # all predicted pairs (360 ORs x 4 or 7 odorants)
    tested = df.dropna(subset=["resp"])
    assert set(tested["resp"]) <= {0, 1}
    # the in vitro value of a pair must be identical in every model block that lists it
    nvals = tested.groupby(["Subject", "CID"])["resp"].nunique()
    assert (nvals == 1).all(), nvals[nvals > 1]
    out = (tested.groupby(["Subject", "CID"])
           .agg(responsive=("resp", "first"),
                tested_for_models=("model", lambda s: ";".join(m for m in MODELS if m in set(s))))
           .reset_index())
    out["responsive"] = out["responsive"].astype(int).astype(bool)
    return out, panel


# Table S5 header names -> source CIDs (SI3 sheets A/C list CIDs 7410, 439570, 323, 68110 for the
# first four; citral/nonanal/nonanoic acid are matched to SI2 sheet C names in table_s5()).
S5_FIRST4 = {"acetophenone": 7410, "R-carvone": 439570, "coumarin": 323, "4-chromanone": 68110}
NUM = r"(\d+(?:\.\d+)?)"


def parse_ec50(cell):
    """'83 (39–170)' | '~0.4 mM' | '1964 (423–?)' | '-' -> dict. Units uM unless printed."""
    t = cell.strip()
    d = {"raw_ec50": t, "responsive": True, "ec50_uM": None, "ec50_ci95_low_uM": None,
         "ec50_ci95_high_uM": None, "ec50_approximate": False, "note": None}
    if t == "-":  # footnote: "no significant response up to 1 mM"
        d["responsive"] = False
        return d
    m = re.fullmatch(NUM + r" \(" + NUM + r"\u2013(" + NUM[1:-1] + r"|\?)\)", t)
    if m:
        d["ec50_uM"] = float(m.group(1))
        d["ec50_ci95_low_uM"] = float(m.group(2))
        d["ec50_ci95_high_uM"] = None if m.group(3) == "?" else float(m.group(3))  # '?' = undetermined
        lo, hi = d["ec50_ci95_low_uM"], d["ec50_ci95_high_uM"]
        if hi is not None and not (lo <= d["ec50_uM"] <= hi):
            d["note"] = "EC50 outside its printed 95% CI in the source; values kept as printed"
        return d
    m = re.fullmatch(r"~" + NUM + r" (mM|M)", t)
    if m:
        d["ec50_approximate"] = True
        if m.group(2) == "mM":
            d["ec50_uM"] = float(m.group(1)) * 1000
        else:
            # Printed in molar (~0.5 M, ~18 M): far above the 1 mM top dose stated in the footnote,
            # so most likely a unit typo; not converted, raw text kept.
            d["note"] = "printed in M, above the 1 mM top dose; likely unit typo; not converted"
        return d
    raise ValueError(f"unparsed Table S5 cell {t!r}")


def table_s5(si1, odorants):
    """Parse Table S5 (SI p. S9) using the column positions of its header lines."""
    from pypdf import PdfReader
    pages = [p.extract_text(extraction_mode="layout") for p in PdfReader(si1).pages]
    page = [t for t in pages if "Table S5. Newly identified" in t and "EC50 (" in t]
    assert len(page) == 1
    lines = page[0].splitlines()
    name_to_cid = {n.lower(): c for n, c in zip(odorants["name"], odorants["CID"])}
    recs, cols = [], None
    for line in lines:
        if line.strip().startswith("EC50 ("):
            hdr = re.split(r"\s{2,}", line.strip())[1:]
            starts = [line.index(h) for h in hdr]
            cids = [S5_FIRST4.get(h) or name_to_cid[h.lower()] for h in hdr]
            cols = list(zip(hdr, cids, starts))
            continue
        if cols is None or not re.match(r"^\s(hOR|Olfr)\w+\s", line):
            if cols is not None and line.strip().startswith("a in"):
                break
            continue
        gene = line.split()[0]
        for i, (hdr, cid, s) in enumerate(cols):
            lo = s - 4  # cells start a few characters left of the header text
            hi = cols[i + 1][2] - 4 if i + 1 < len(cols) else len(line)
            cell = line[max(lo, 0):hi].strip()
            if not cell:
                # Olfr1156 x R-carvone is blank in the PDF (neither value nor '-'): no row.
                continue
            recs.append({"Subject": gene, "CID": cid, **parse_ec50(cell)})
    return pd.DataFrame(recs)


# ---------------------------------------------------------------- tables
def subset(name, ids, index):
    """Rows of a committed cong_2022 table (read as text, written back unchanged)."""
    df = pd.read_csv(SIBLING / f"{name}.csv", dtype=str, keep_default_na=False)
    missing = set(map(str, ids)) - set(df[index])
    assert not missing, (name, sorted(missing)[:5])
    return df[df[index].isin(set(map(str, ids)))].set_index(index)


def crosscheck(odorants, train, status, test):
    """Assert that the SI agrees with the committed GPL tables of cong_2022 except where documented."""
    g1 = pd.read_csv(SIBLING / "physiology_1.csv")
    g2 = pd.read_csv(SIBLING / "physiology_2.csv")
    gs = pd.read_csv(SIBLING / "subjects.csv", dtype=str, keep_default_na=False)
    gst = pd.read_csv(SIBLING / "stimuli.csv", dtype=str, keep_default_na=False)
    # test set: SI3 sheet C (441 unique pairs) = GPL All_OR-odorant_pairs.csv (438) + 3 pairs
    m = test.merge(g1, left_on=["Subject", "CID"], right_on=["Subject", "Stimulus"], how="outer",
                   suffixes=("", "_gpl"), indicator=True)
    assert (m["_merge"] != "right_only").all()
    both = m[m["_merge"] == "both"]
    assert len(both) == 438 and (both["responsive"] == both["responsive_gpl"]).all()
    extra = test.merge(g1, left_on=["Subject", "CID"], right_on=["Subject", "Stimulus"], how="left",
                       indicator=True)
    extra = test[(extra["_merge"] == "left_only").to_numpy()]
    assert len(extra) == 3 and set(extra["Subject"]) == {"hOR52M1"}, extra
    # training set: unique pairs and labels of SI2 sheet A = GPL OR-odorant_pairs.csv (deduplicated)
    u = train.drop_duplicates(["Subject", "CID"])
    assert (train.groupby(["Subject", "CID"])["responsive"].nunique() == 1).all()
    m = u.merge(g2, left_on=["Subject", "CID"], right_on=["Subject", "Stimulus"], how="outer",
                suffixes=("", "_gpl"), indicator=True)
    assert (m["_merge"] == "both").all() and (m["responsive"] == m["responsive_gpl"]).all()
    # Orphan/Deorphanized status: SI2 sheet B = GPL trainORs_labeled.csv
    st = status.merge(gs[["Subject", "training_status"]], on="Subject", how="left", suffixes=("", "_gpl"))
    assert (st["training_status"] == st["training_status_gpl"]).all()
    # odorant list: SI2 sheet C CID/CAS/SMILES = GPL odorants_CID_SMILES.csv (names differ only in
    # the case of '3-Octanone', CID 246728)
    gst = gst.set_index("Stimulus")
    for r in odorants.itertuples():
        g = gst.loc[str(r.CID)]
        assert (r.source_smiles or "") == g["source_smiles"], r.CID
        assert (r.CAS or "") in (g["CAS"], g["raw_CAS"]), r.CID
        assert str(r.name).lower() == g["name"].lower(), r.CID
    return extra


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, help="output directory (raw files go to OUT/raw/)")
    a = ap.parse_args()
    default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data"))
    out = (a.out or default / ARCHIVE).expanduser().resolve()
    repo = HERE.parent.resolve()
    if out == repo or repo in out.parents:
        sys.exit(f"{out} is inside the repository; link-only outputs must not be written there")

    raw = fetch_raw(out / "raw")
    si1, si2, si3 = raw["oc1c01495_si_001.pdf"], raw["oc1c01495_si_002.xlsx"], raw["oc1c01495_si_003.xlsx"]
    odorants = read_odorants(si2)
    train, status = read_training(si2)
    test, _panel = read_test(si3)
    s5 = table_s5(si1, odorants)
    extra = crosscheck(odorants, train, status, test)

    p1 = (s5.rename(columns={"CID": "Stimulus"})
          [["Stimulus", "Subject", "responsive", "ec50_uM", "ec50_ci95_low_uM", "ec50_ci95_high_uM",
            "ec50_approximate", "raw_ec50", "note"]]
          .sort_values(["Stimulus", "Subject"]).set_index("Stimulus"))
    p2 = (extra.rename(columns={"CID": "Stimulus"})[["Stimulus", "Subject", "responsive", "tested_for_models"]]
          .sort_values(["Stimulus", "Subject"]).set_index("Stimulus"))
    p3 = (train.rename(columns={"CID": "Stimulus"})
          [["Stimulus", "Subject", "responsive", "source_reference", "source_doi"]]
          .sort_values(["Stimulus", "Subject", "source_reference"], na_position="last", kind="mergesort")
          .set_index("Stimulus"))

    cids = sorted(set(p1.index) | set(p2.index) | set(p3.index))
    stim = subset("stimuli", cids, "Stimulus")
    stim = stim[[c for c in stim.columns if c not in ("in_test_set", "in_training_set")]]
    mol_ids = sorted(int(c) for c in stim["CID"] if c)
    molecules = subset("molecules", mol_ids, "CID")
    subj_ids = sorted(set(p1["Subject"]) | set(p2["Subject"]) | set(p3["Subject"]))
    subjects = subset("subjects", subj_ids, "Subject")
    subjects = subjects[["gene_symbol", "species", "variant", "training_status"]]

    out.mkdir(parents=True, exist_ok=True)
    tables = {"molecules": molecules, "stimuli": stim, "subjects": subjects,
              "physiology_1": p1, "physiology_2": p2, "physiology_3": p3}
    for n, df in tables.items():
        df.to_csv(out / f"{n}.csv", **CSV_KW)
        print(f"{n}.csv: {len(df)} rows -> {out}")


if __name__ == "__main__":
    main()
