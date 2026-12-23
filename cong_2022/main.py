#!/usr/bin/env python
"""Link-only workflow for cong_2022 (STANDARDS.md §12.2).

Cong X, Ren W, Pacalon J, et al. (2022) Large-Scale G Protein-Coupled Olfactory Receptor-Ligand
Pairing. ACS Cent Sci 8(3):379-387. doi:10.1021/acscentsci.1c01495 (PMC8949627).

The article and its supporting information are CC BY-NC-ND 4.0 (no derivatives), so no data file
is committed. This script downloads the three SI files from the PMC Open Access S3 bucket (only if
absent), verifies sha256 + size, and builds the standard tables in BUILD_DIR:

    $CONG_2022_DIR (default ~/pyrfume_downloads/cong_2022/)   downloaded SI files
    $CONG_2022_DIR/build/                                      molecules.csv, stimuli.csv,
                                                               subjects.csv, physiology_1..3.csv

Tables
  physiology_1.csv  NEW in vitro test set (Data File S2 = SI3, sheet C): every OR-odorant pair
                    tested by Dual-Glo luciferase in Hana3A cells, binary response. The sheet lists
                    the same pair once per RF model (poc17, poc20, poc27, poc60, TM191) that
                    selected it; we collapse to one row per unique pair (the in vitro value is the
                    same in every model block; the script asserts this) and record the models.
  physiology_2.csv  NEW EC50 values (SI1 PDF, Table S5): newly identified pairs, EC50 in uM with
                    95% CI, and "-" (no significant response up to 1 mM) cells, parsed from the PDF.
  physiology_3.csv  COMPILED training set (Data File S1 = SI2, sheet A): literature OR-odorant
                    binary responses assembled by the authors from Mainland 2015, Saito 2009, etc.
                    Not new measurements; the source reference and DOI are kept per row.

Odorants are identified by the PubChem CIDs the source gives (SI2 sheet C, SI3 sheets A/C);
cids_cache.json (built by build_cids_cache.py) holds the frozen CID properties and the CAS/SMILES
cross-checks. With a complete cache this script needs network access only for the SI download.

Deps: pandas, openpyxl, requests (download only), pypdf (to read Table S5, which exists only in
the SI PDF; pure-Python, no system libraries).
"""
import hashlib
import json
import os
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
DOWNLOAD_DIR = Path(os.environ.get("CONG_2022_DIR", "~/pyrfume_downloads/cong_2022")).expanduser()
BUILD_DIR = Path(os.environ.get("CONG_2022_BUILD", DOWNLOAD_DIR / "build")).expanduser()
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8949627.1/"
RAW = {  # name: (sha256, size_bytes) as downloaded 2026-12-23
    "oc1c01495_si_001.pdf": ("60ad03b4ffef9ada5f961a4aeccd2751b8da8c9e9000952d04b7cbd5b416c6c9", 1511811),
    "oc1c01495_si_002.xlsx": ("f831f1272b93a07309da44142f7ba5262c257257ae89be75c147b00605f5114e", 360979),
    "oc1c01495_si_003.xlsx": ("72e3e81ccde0ab675e53fb3eb987176b7e6995b43bc94ef63646742b7fd627a4", 294105),
}
# Source-CID review (STANDARDS §5). Stimuli are keyed by the source's PubChem CID; SI2 sheet C
# also gives a name, CAS and SMILES. build_cids_cache.py records CAS/SMILES candidates. Where the
# source NAME names a different compound than the CID, the CID is kept only if another source
# identifier (CAS or SMILES, or a second source sheet) confirms it; otherwise the CID is set null.
# Several sheet-C CAS numbers are Excel-date-mangled (e.g. '06-12-76', '03-05-49').
CID_NAME_CONFLICT_CONFIRMED = {  # source CID kept; the sheet-C name is wrong for it
    261: "name '1-octen-3-one' (and SMILES) conflict; CAS 123-72-8 confirms CID 261 (butyraldehyde)",
    2758: "name '14-Cineole' (and SMILES, 1,4-cineole) conflict; CAS 470-82-6 confirms CID 2758 (1,8-cineole)",
    4763: "name 'helional' conflicts; CAS 11097-06-6 and SMILES confirm CID 4763 (phenobarbital)",
    6989: "name '(4-tert-butylphenoxy) acetaldehyde' (and SMILES) conflict; CAS 89-83-8 confirms CID 6989 (thymol)",
    7136: "name 'Caramel furanone' (and SMILES) conflict; CAS 93-28-7 confirms CID 7136 (eugenol acetate)",
    8369: "name 'Z-dec-4-enal' (and SMILES) conflict; CAS 118-71-8 confirms CID 8369 (maltol)",
    11515: "name '2-ethyl-fenchol' (and SMILES) conflict; CAS 589-62-8 confirms CID 11515 (4-octanol)",
    12813: "name 'Bourgeonal' (and SMILES) conflict; CAS 706-14-9 confirms CID 12813 (gamma-decalactone)",
    31251: "name '4-decadienal' (and SMILES) conflict; CAS 123-29-5 confirms CID 31251 (ethyl nonanoate)",
    105513: "name '3-phenylbutyraldehyde' (and SMILES) conflict; CAS 67634-15-5 confirms CID 105513",
    1268142: "name 'amyl laurate' conflicts; source SMILES confirms CID 1268142 (nootkatone)",
    3354132: "name '3-phenylpropionaldehyde' (and SMILES) conflict; CAS 65416-14-0 confirms CID 3354132 (maltyl isobutyrate)",
    6566020: "name '(+)-menthol' (and unspecified SMILES) conflict; CAS 20747-49-3 confirms CID 6566020 (a neomenthol)",
    22831540: "sheet-C name 'Limonene' is generic; SI3 sheet A names CID 22831540 'Isolimonene' (CAS garbled)",
}
CID_REJECTED = {  # no source identifier besides the CID supports it -> CID null (stimulus unresolved)
    443157: "name '3-mercapto-2-methyloctan-1-ol' and SMILES conflict with CID 443157 ((S)-citronellal); CAS garbled ('03-05-49')",
    76951386: "name '2-ethyl-1-hexanol' and SMILES (CID 7720) conflict with CID 76951386; CAS 704-76-7 hits another CID",
}
MODELS = ["poc17", "poc20", "poc27", "poc60", "TM191"]  # order of the 8-column blocks in SI3 sheet C
SPECIES = {"hOR": "Homo sapiens", "Olfr": "Mus musculus"}


# ---------------------------------------------------------------- raw files
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw():
    DOWNLOAD_DIR.mkdir(parents=True, exist_ok=True)
    for name, (digest, size) in RAW.items():
        p = DOWNLOAD_DIR / name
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
    return {n: DOWNLOAD_DIR / n for n in RAW}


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


def cas_ok(cas):
    """True if cas is a well-formed CAS RN with a valid check digit."""
    m = re.fullmatch(r"(\d{2,7})-(\d{2})-(\d)", str(cas))
    if not m:
        return False
    digits = (m.group(1) + m.group(2))[::-1]
    return sum((i + 1) * int(d) for i, d in enumerate(digits)) % 10 == int(m.group(3))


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
def subject_row(name):
    """Source names: hOR<symbol>[_<variant>] (human) or Olfr<n>[_<variant>] (mouse).

    gene_symbol drops only the species prefix 'h' of human names (the paper's hOR = human OR);
    mouse names are kept as given (legacy MGI 'Olfr' symbols, not renamed to current 'Or' ones).
    variant = everything after the first '_' (amino-acid substitutions, '*' stop, 'Indel').
    """
    base, _, variant = name.partition("_")
    prefix = "hOR" if base.startswith("hOR") else "Olfr"
    assert base.startswith(prefix), name
    return {"Subject": name, "gene_symbol": base[1:] if prefix == "hOR" else base,
            "species": SPECIES[prefix], "variant": variant or None}


def molecules_table(cids, cache):
    props = cache["properties"]
    rows = [props[str(c)] for c in sorted(cids)]
    df = pd.DataFrame(rows, columns=["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"])
    return df.set_index("CID")


def main():
    raw = fetch_raw()
    cache = json.loads(CACHE.read_text())
    si1, si2, si3 = raw["oc1c01495_si_001.pdf"], raw["oc1c01495_si_002.xlsx"], raw["oc1c01495_si_003.xlsx"]

    odorants = read_odorants(si2)
    train, status = read_training(si2)
    test, panel = read_test(si3)
    s5 = table_s5(si1, odorants)

    # Stimuli: Stimulus = the source's PubChem CID; CID = frozen lookup (null if not in PubChem)
    used = sorted(set(train["CID"]) | set(test["CID"]) | set(s5["CID"]) | set(panel["CID"]))
    stim = pd.DataFrame({"Stimulus": used})
    stim = stim.merge(odorants, how="left", left_on="Stimulus", right_on="CID", suffixes=("", "_src"))
    lk = cache["lookups"]
    stim["CID"] = [lk[str(s)]["cid"] for s in stim["Stimulus"]]
    stim["CID"] = stim["CID"].astype("Int64")
    stim["in_test_set"] = stim["Stimulus"].isin(test["CID"])
    stim["cid_note"] = [CID_REJECTED.get(s) or CID_NAME_CONFLICT_CONFIRMED.get(s) for s in stim["Stimulus"]]
    # Some sheet-C CAS cells are Excel-date-mangled ('06-12-76') or fail the CAS check digit: those
    # move to raw_CAS and CAS is left blank (never repaired by guessing).
    bad = stim["CAS"].notna() & ~stim["CAS"].map(cas_ok)
    stim["raw_CAS"] = stim["CAS"].where(bad, None)
    stim.loc[bad, "CAS"] = None
    stim = stim[["Stimulus", "CID", "name", "CAS", "raw_CAS", "source_smiles", "in_test_set", "cid_note"]].set_index("Stimulus")
    assert set(stim.index[stim["CID"].isna()]) == set(CID_REJECTED)

    molecules = molecules_table(stim["CID"].dropna().astype(int), cache)

    # Subjects: every OR in the training set (SI2 B) or the test panel (SI3 C)
    names = sorted(set(status["Subject"]) | set(panel["Subject"]) | set(train["Subject"]) | set(s5["Subject"]))
    subjects = pd.DataFrame([subject_row(n) for n in names])
    subjects = subjects.merge(status, how="left", on="Subject")
    subjects["in_test_panel"] = subjects["Subject"].isin(panel["Subject"])
    subjects["tested_in_vitro_here"] = subjects["Subject"].isin(test["Subject"]) | subjects["Subject"].isin(s5["Subject"])
    subjects = subjects.set_index("Subject")

    p1 = (test.rename(columns={"CID": "Stimulus"})
          [["Stimulus", "Subject", "responsive", "tested_for_models"]]
          .sort_values(["Stimulus", "Subject"]).set_index("Stimulus"))
    p2 = (s5.rename(columns={"CID": "Stimulus"})
          [["Stimulus", "Subject", "responsive", "ec50_uM", "ec50_ci95_low_uM", "ec50_ci95_high_uM",
            "ec50_approximate", "raw_ec50", "note"]]
          .sort_values(["Stimulus", "Subject"]).set_index("Stimulus"))
    p3 = (train.rename(columns={"CID": "Stimulus"})
          [["Stimulus", "Subject", "responsive", "source_reference", "source_doi"]]
          .sort_values(["Stimulus", "Subject", "source_reference"], na_position="last", kind="mergesort")
          .set_index("Stimulus"))

    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    molecules.to_csv(BUILD_DIR / "molecules.csv", **CSV_KW)
    stim.to_csv(BUILD_DIR / "stimuli.csv", **CSV_KW)
    subjects.to_csv(BUILD_DIR / "subjects.csv", **CSV_KW)
    p1.to_csv(BUILD_DIR / "physiology_1.csv", **CSV_KW)
    p2.to_csv(BUILD_DIR / "physiology_2.csv", **CSV_KW)
    p3.to_csv(BUILD_DIR / "physiology_3.csv", **CSV_KW)
    for n, df in [("molecules", molecules), ("stimuli", stim), ("subjects", subjects),
                  ("physiology_1", p1), ("physiology_2", p2), ("physiology_3", p3)]:
        print(f"{n}.csv: {len(df)} rows -> {BUILD_DIR}")


if __name__ == "__main__":
    main()
