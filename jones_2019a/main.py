#!/usr/bin/env python
"""Processing workflow for jones_2019a (link-only archive, STANDARDS.md §12.2).

Jones EM et al. 2019, Cell Systems 8:254, doi 10.1016/j.cels.2019.02.009: multiplexed RNA-seq
barcode reporter screen of 181 odorants x 39 (+1 duplicate line, +3 filtered) mouse ORs at
10/100/1000 uM.

The KosuriLab/olfaction GitHub repository has no license, so no data are committed here. This
script downloads the authors' files from raw.githubusercontent.com pinned to commit
97d11d8acd1e6ea3d35c8e20e5ad807034c913e9, verifies sha256 and size, and builds the standard
pyrfume tables in a build directory OUTSIDE the repository, so a run never leaves data files in the
git tree:

    molecules.csv     PubChem properties of resolved odorants (from cids_cache.json, offline)
    stimuli.csv       one row per source stimulus name (odorants, mixtures/products, controls)
    subjects.csv      receptors (mouse ORs), named as in the legacy jones_2019 archive
    physiology_1.csv  edgeR GLM output: Stimulus x Subject x concentration (22,120 rows)
    physiology_2.csv  per well-condition barcode frequencies and corrected fold induction (28,683 rows)
    physiology_3.csv  per-replicate barcode read counts, long form (86,049 rows)

Usage
    python main.py                 # raw files to $PYRFUME_BUILD_DIR/jones_2019a/raw/, tables to
                                   # $PYRFUME_BUILD_DIR/jones_2019a/ (default ~/.cache/pyrfume-data)
    python main.py --out DIR       # same, into DIR (raw files go to DIR/raw/)
    python main.py --raw-dir R --out-dir O   # separate raw and table directories (override --out)
    python main.py --in-place      # committed-archive mode: raw files to ./raw/, tables to ./
                                   # Refused while manifest.toml says license_class = "link_only".
Without --in-place, a directory inside the archive directory is refused.
Deterministic; network is used only to fetch missing raw files. Needs ../jones_2019/mmc2.xlsx
(the legacy archive in this repository) for the paper's OR names.
"""
import argparse
import hashlib
import json
import os
import re
import tomllib
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
MANIFEST = HERE / "manifest.toml"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

COMMIT = "97d11d8acd1e6ea3d35c8e20e5ad807034c913e9"
BASE_URL = f"https://raw.githubusercontent.com/KosuriLab/olfaction/{COMMIT}/SelfContainedR/"
# name -> (sha256, size_bytes); identical to the files in the codeload zip of the same commit.
RAW_FILES = {
    "EdgeROutput_AllConditions.csv": ("8b7f0c26acc655ff8978ddcb9029346071a55087c4230ec08a7f868106ea6c06", 1749483),
    "AllInteractionData.csv": ("a3a4ee2cec497221737939ee0445026dbc34c20533ee4e7976e7a0c9d1d2ab42", 7508561),
    "AllCountDataToPublish.csv": ("74d55facee03cb1114401bd663d1d75b733443b8895a3bb7e5ba5d3d98713195", 3297496),
    "ORCode.xlsx": ("9ce3cfdcbc02e417d2a23ec818909d80487d60797f8a6f724c35c991e56b5ed3", 34896),
    "OdorantDilutionGuide.xlsx": ("68cb1ca99a260b6fb85a0a854cdbd784a301c9a1121af224988186c548231bd2", 46849),
    "20171018_Odorant_list-cdm.xlsx": ("b0600f8693617268429912ce6c9a0d139b2a213e21add8446f536e98b946b0e6", 12119),
}
# Legacy archive in this repo: Elsevier SI Table (mmc2.xlsx) with the paper's mouse OR names.
LEGACY_MMC2 = HERE.parent / "jones_2019" / "mmc2.xlsx"
LEGACY_MMC2_SHA256 = "21f870640a60d5ae36edb4d402e1f8d964127dc8dd28a0656bd816e25db822a2"  # jones_2019/mmc2.xlsx as committed in this repository

# ---------------------------------------------------------------------------------------------
# Stimulus classification (by source name, whitespace-stripped). Everything not listed here is a
# single odorant whose CID is looked up in cids_cache.json.
CONTROLS = {
    # Per-plate controls (Methods: "Each plate contained two control odorants ... and three wells
    # containing 1% DMSO"). The authors' Rmd plots Control_1 as 2-coumaranone (OR 62) and Control_2
    # as decanoic acid (OR 30-1) but the data files never name them, so no CID is assigned.
    "Control_1": "per-plate positive control odorant; plotted as 2-coumaranone in the authors' Rmd (not named in the data)",
    "Control_2": "per-plate positive control odorant; plotted as decanoic acid in the authors' Rmd (not named in the data)",
    "DMSO": "solvent control (1% DMSO in OptiMEM); normalisation baseline, not in the edgeR table",
    "Nothing": "authors' label for a no-odorant condition (concentration -999 in source); not described in the paper",
}
MIXTURES = {
    # Commercial perfumes, essential oils and fragrance bases: no single structure.
    "Angel Eau de parfum (10 uM)": "commercial perfume",
    "Axe (10 uM)": "commercial body spray",
    "Chanel No 5 (10 uM)": "commercial perfume",
    "Dior Jadone Eau de parfum (10 uM)": "commercial perfume",
    "Flowerbomb Viktor and Rolf (10 uM)": "commercial perfume",
    "Olibanum Coeur MD": "fragrance material (olibanum extract)",
    "Sassafras oil": "essential oil (dilution guide: 'Mixture: MW used from main ingredient safrole')",
    "L-Turpentine": "essential oil (dilution guide: 'Mixture: MW used from main ingredient a-Pinene')",
    "Turkish Rose Oil": "essential oil",
}
# Mixture-type CAS numbers in the dilution guide that must not be looked up as single compounds.
MIXTURE_CAS = {"8006-80-2", "8002-09-3"}

# Extra query spellings for odorants whose source name is not a PubChem synonym as written.
# Each is a spelling change only (no new chemistry); the source name is always tried first.
# The two "(+/-)-Limonene oxide,mixture of cis and trans" stimuli get no alternative: a cis/trans
# mixture must not be mapped to a single-diastereomer record.
ALT_NAMES = {
    "2_coumaranone": ["2-coumaranone"],                       # underscore for hyphen
    "Decanoic_Acid": ["decanoic acid"],
    "Prenyl_Acetate": ["prenyl acetate"],
    "Vanillic_Acid": ["vanillic acid"],
    "(-)-B-Citronellol": ["(-)-beta-citronellol"],            # B = beta
    "a-Amylcinnamaldehyde": ["alpha-amylcinnamaldehyde"],      # a = alpha
    "a-Amylcinnamaldehyde dimethyl acetal": ["alpha-amylcinnamaldehyde dimethyl acetal"],
    "a-Hexylcinnamaldehyde": ["alpha-hexylcinnamaldehyde"],
    "w-Pentadecalactone": ["omega-pentadecalactone"],         # w = omega
    "e,b,Farnesene": ["(E)-beta-farnesene"],                 # "e,b" = (E)-beta
    "[Di]ethyl sulfide": ["diethyl sulfide"],
    "Bis(2-methyl-3-furyl)disulphide)": ["bis(2-methyl-3-furyl) disulfide", "bis(2-methyl-3-furyl)disulfide"],
    "Dihydro Myrcenol": ["dihydromyrcenol"],
    "trans-2-Methyl-2-butenal (2MB)": ["trans-2-methyl-2-butenal"],
    "Aedione (10 uM)": ["aedione"],
}


def clean_name(s):
    """Source names carry stray leading NBSP / trailing spaces (e.g. '\\xa0(R)-(+)-Limonene')."""
    return str(s).replace("\xa0", " ").strip()


def query_names(name):
    """Spellings to look up for one source odorant name: the name itself, parenthetical synonyms
    given by the source (e.g. 'Anisole (Methoxybenzene, Methyl phenyl ether)'), then ALT_NAMES."""
    out = [name]
    m = re.match(r"^(.*?)\s*\((.*)\)\s*$", name)
    if m and not re.search(r"\d+\s*uM", m.group(2)) and name not in ALT_NAMES:
        out.append(m.group(1))
        out += [p.strip() for p in re.split(r";|,(?!\d)", m.group(2)) if p.strip()]
    out += ALT_NAMES.get(name, [])
    seen, res = set(), []
    for q in out:
        k = " ".join(q.lower().split())
        if k and k not in seen:
            seen.add(k)
            res.append(q)
    return res


# ---------------------------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(raw_dir):
    raw_dir.mkdir(parents=True, exist_ok=True)
    for name, (digest, size) in RAW_FILES.items():
        path = raw_dir / name
        if not path.exists():
            print(f"downloading {name}")
            with urllib.request.urlopen(BASE_URL + name, timeout=120) as r:
                data = r.read()
            path.write_bytes(data)
        got = sha256(path)
        if got != digest or path.stat().st_size != size:
            raise SystemExit(f"{name}: sha256/size mismatch ({got}, {path.stat().st_size} bytes)")
    return {n: raw_dir / n for n in RAW_FILES}


def concentration(series):
    """Source uses -999 as 'no concentration' for DMSO / Nothing wells -> blank (STANDARDS §8)."""
    s = pd.to_numeric(series)
    return s.where(s != -999).astype("Int64")


def odorant_cas(paths):
    """CAS numbers given by the source (OdorantDilutionGuide.xlsx; 20171018 list column 'Actual'),
    keyed by whitespace-stripped source odorant name."""
    cas = {}
    g = pd.read_excel(paths["OdorantDilutionGuide.xlsx"], dtype=str)
    for _, r in g.iterrows():
        if isinstance(r["CAS"], str) and re.fullmatch(r"\d{2,7}-\d\d-\d", r["CAS"].strip()):
            cas[clean_name(r["Odorant"])] = r["CAS"].strip()
    lst = pd.read_excel(paths["20171018_Odorant_list-cdm.xlsx"], dtype=str)
    for _, r in lst.iterrows():
        if isinstance(r["Actual"], str) and re.fullmatch(r"\d{2,7}-\d\d-\d", r["Actual"].strip()):
            cas.setdefault(clean_name(r["Odorant"]), r["Actual"].strip())
    return cas


def or_names(paths):
    """Source OR code (as in the data files) -> Subject name.

    Subject names follow the legacy jones_2019 archive, i.e. the 'OR Name (Mouse OR Convention)'
    column of the paper's Table (mmc2.xlsx), for the 28 ORs listed there. The other codes use
    ORCode.xlsx 'RealName' from the authors' repo, written in the paper's 'MORx-y' convention
    (the repo spells some as 'OR 8-1' or '169-1'; only the prefix is normalised).
    Code 131_1 is a second, duplicate cell line of MOR131-1 that the authors excluded
    (Rmd: 'filter out certain ORs because of low covereage or duplication'); the paper's MOR131-1
    is code 131_1_2 (mmc2.xlsx), so 131_1 gets the distinct Subject 'MOR131-1_line_131_1'.
    """
    mm = pd.read_excel(LEGACY_MMC2)
    mmc2 = dict(zip(mm["OR_code"].astype(str), mm["OR Name (Mouse OR Convention)"].astype(str)))
    code = pd.read_excel(paths["ORCode.xlsx"], dtype=str)
    orcode = dict(zip(code["Code"].str.strip(), code["RealName"].str.strip()))
    names = {}
    for c, real in orcode.items():
        if c in mmc2:
            names[c] = (mmc2[c], "mmc2.xlsx", real)
        elif c == "131_1":
            names[c] = ("MOR131-1_line_131_1", "ORCode.xlsx (duplicate line, see docstring)", real)
        else:
            m = re.fullmatch(r"(?:MOR|OR)?\s*(\d+-\d+)", real)
            if not m:
                raise SystemExit(f"unexpected ORCode RealName {real!r}")
            names[c] = ("MOR" + m.group(1), "ORCode.xlsx", real)
    return names


def build(paths):
    edger = pd.read_csv(paths["EdgeROutput_AllConditions.csv"])
    inter = pd.read_csv(paths["AllInteractionData.csv"], dtype={"plate": str})
    counts = pd.read_csv(paths["AllCountDataToPublish.csv"], dtype={"plate": str})
    for df in (edger, inter, counts):
        df["Stimulus"] = df["Odorant"].map(clean_name)
        df["OR"] = df["OR"].astype("string").str.strip()

    # ---- subjects
    names = or_names(paths)
    used = sorted(set(edger["OR"]) | set(inter["OR"]) | set(counts["OR"].dropna()))
    missing = [c for c in used if c not in names]
    if missing:
        raise SystemExit(f"OR codes without a name: {missing}")
    in_edger = set(edger["OR"])
    subj = pd.DataFrame([{
        "Subject": names[c][0],
        "source_or_code": c,
        "source_realname": names[c][2],
        "name_source": names[c][1],
        # Only the authors give a gene symbol for one OR (paper: "MOR258-5/Olfr62"; Rmd renames
        # MOR62 -> Olfr62). Other symbols are left blank (no source-provided mapping).
        "gene_symbol": "Olfr62" if c == "62" else "",
        "species": "Mus musculus",
        "variant": ("second cell line of MOR131-1 (code 131_1), excluded from the paper's analysis" if c == "131_1"
                    else "cell line 131_1_2 (the paper's MOR131-1)" if c == "131_1_2"
                    else "cell line 23_1_2 (the paper's MOR23-1)" if c == "23_1_2" else ""),
        "in_edger_output": c in in_edger,
        # 39 receptors analysed in the paper = edgeR ORs minus the duplicate line 131_1.
        "in_paper_analysis": (c in in_edger) and c != "131_1",
    } for c in used]).set_index("Subject").sort_index()
    code2subj = {c: names[c][0] for c in used}

    # ---- stimuli
    cas = odorant_cas(paths)
    cache = json.loads(CACHE.read_text())
    stim_names = sorted(set(edger["Stimulus"]) | set(inter["Stimulus"]) | set(counts["Stimulus"]))
    rows = []
    for s in stim_names:
        if s in CONTROLS:
            kind, cid, note = "control", None, CONTROLS[s]
        elif s in MIXTURES:
            kind, cid, note = "mixture", None, MIXTURES[s]
        else:
            ent = cache["lookups"][s]
            kind, cid, note = "odorant", ent["cid"], ent.get("note", "")
        rows.append({
            "Stimulus": s, "CID": cid, "name": s,
            "CAS": cas.get(s, ""), "stimulus_type": kind,
            "solvent": "" if s == "Nothing" else "dmso",
            "in_edger_output": s in set(edger["Stimulus"]),
            "note": note,
        })
    stimuli = pd.DataFrame(rows).set_index("Stimulus").sort_index()
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # ---- molecules (offline, from the frozen bulk-resolver properties)
    cids = sorted(set(int(c) for c in stimuli["CID"].dropna()))
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    molecules = molecules.set_index("CID").sort_index()
    # The bulk resolver's "first non-registry synonym" can still be a registry code such as the
    # FDA UNII '8l3tu41ccc' (CID 1808124, Iso E Super). Use the paper's name in that case.
    src_name = stimuli.dropna(subset=["CID"]).reset_index().groupby("CID")["Stimulus"].first()
    unii = molecules["name"].astype(str).str.fullmatch(r"(?=.*\d)[0-9a-z]{10}")
    molecules.loc[unii, "name"] = [src_name[c].lower() for c in molecules.index[unii]]

    # ---- physiology_1: edgeR output (method column is the constant 'FDR' and is dropped)
    p1 = pd.DataFrame({
        "Stimulus": edger["Stimulus"],
        "Subject": edger["OR"].map(code2subj),
        "concentration_uM": concentration(edger["Conc_uM"]),
        "log2_fold_change": edger["logFC"],
        "log2_cpm": edger["logCPM"],
        "likelihood_ratio": edger["LR"],
        "p_value": edger["PValue"],
        "fdr_bh": edger["FDR"],
    }).sort_values(["Stimulus", "Subject", "concentration_uM"]).set_index("Stimulus")

    # ---- physiology_2: per-condition summary (per-replicate raw counts go to physiology_3)
    p2 = pd.DataFrame({
        "Stimulus": inter["Stimulus"],
        "Subject": inter["OR"].map(code2subj),
        "concentration_uM": concentration(inter["Concentration_uM"]),
        "plate": inter["plate"],
        "rep1_freq": inter["rep1_freq"], "rep2_freq": inter["rep2_freq"], "rep3_freq": inter["rep3_freq"],
        "freq_mean": inter["freq_ave"], "freq_sd": inter["freq_sd"],
        "population_freq": inter["population_freq"], "population_sem": inter["population_sem"],
        "well_median_norm_activation": inter["Nonstollen_reads"],
        "corrected_fold_induction": inter["corrected_fold_induction"],
        "corrected_fold_induction_sd": inter["corrected_fold_induction_sd"],
        "sd_diff": inter["sd_diff"],
    }).sort_values(["Stimulus", "Subject", "concentration_uM", "plate"]).set_index("Stimulus")

    # ---- physiology_3: per-replicate barcode counts. The 15 source rows with OR = NA (Counts 0)
    # are well-level placeholders for 5 condition x replicate wells with zero total reads; they
    # carry no receptor measurement and are dropped (the zero totals remain in well_total_reads).
    c = counts[counts["OR"].notna()].copy()
    tot = inter.melt(id_vars=["Odorant", "Concentration_uM", "plate", "OR"],
                     value_vars=["Rep1_tot", "Rep2_tot", "Rep3_tot"], var_name="Replicate", value_name="tot")
    tot["Replicate"] = tot["Replicate"].str.replace("_tot", "", regex=False)
    c = c.merge(tot, on=["Odorant", "Concentration_uM", "plate", "OR", "Replicate"], how="left", validate="1:1")
    p3 = pd.DataFrame({
        "Stimulus": c["Stimulus"],
        "Subject": c["OR"].map(code2subj),
        "concentration_uM": concentration(c["Concentration_uM"]),
        "plate": c["plate"],
        "rep": c["Replicate"].str.replace("Rep", "", regex=False).astype(int),
        "barcode_reads": c["Counts"].round().astype("Int64"),
        "well_total_reads": c["tot"].round().astype("Int64"),
    }).sort_values(["Stimulus", "Subject", "concentration_uM", "plate", "rep"]).set_index("Stimulus")

    return {"subjects.csv": subj, "stimuli.csv": stimuli, "molecules.csv": molecules,
            "physiology_1.csv": p1, "physiology_2.csv": p2, "physiology_3.csv": p3}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--out", type=Path, help="build directory (default $PYRFUME_BUILD_DIR/%s)" % ARCHIVE)
    g.add_argument("--in-place", action="store_true",
                   help="write raw/ and the tables into the archive directory (committed-archive mode)")
    ap.add_argument("--raw-dir", type=Path, help="raw-file directory (default <build dir>/raw)")
    ap.add_argument("--out-dir", type=Path, help="table directory (default <build dir>)")
    args = ap.parse_args(argv)
    if args.in_place:
        with open(MANIFEST, "rb") as fh:
            cls = tomllib.load(fh)["source"]["license_class"]
        if cls == "link_only":
            raise SystemExit("manifest.toml says license_class = 'link_only': the data may not be "
                             "committed, so --in-place is refused.")
        base = HERE
    else:
        default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data"))
        base = (args.out or default / ARCHIVE).expanduser().resolve()
    raw_dir = (args.raw_dir or base / "raw").expanduser().resolve()
    out = (args.out_dir or base).expanduser().resolve()
    if not args.in_place:
        for d in (raw_dir, out):
            if d == HERE or HERE in d.parents:
                raise SystemExit(f"{d} is inside the archive directory; use --in-place (committed archives only)")
    paths = fetch_raw(raw_dir)
    if sha256(LEGACY_MMC2) != LEGACY_MMC2_SHA256:
        raise SystemExit(f"{LEGACY_MMC2}: sha256 mismatch")
    out.mkdir(parents=True, exist_ok=True)
    for name, df in build(paths).items():
        df.to_csv(out / name, **CSV_KW)
        print(f"{name}: {len(df)} rows")


if __name__ == "__main__":
    main()
