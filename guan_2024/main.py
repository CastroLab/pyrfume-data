#!/usr/bin/env python
"""Workflow for guan_2024 (link-only archive, STANDARDS.md §12.2).

Guan W, Zhou Y, Guo P, Liang M, Xin R, Miao Z, Liu Y. "The interaction law of odor intensity,
pleasantness, and quality of binary mixtures in the process of olfactory perception" — Datasets S1-S7,
Figshare 10.6084/m9.figshare.27991547 (2024, no licence stated).

388 binary mixtures of maltol (4 OAVs) with 63 key food odorants (KFOs) at 1-4 OAVs: panel-mean
pleasantness and intensity of each mixture and of its unmixed components, and descriptor
frequencies (113 descriptors). The Figshare record states no licence, so pyrfume-data commits only
code and frozen PubChem lookups. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads "Datasets S1-S7.xlsx" (sha256-checked) and writes molecules.csv, mixtures.csv, stimuli.csv,
behavior_1.csv and behavior_2.csv to DIR (default ~/.pyrfume-link-only/guan_2024, or
$PYRFUME_LINK_ONLY_DIR/guan_2024). molecules.csv comes from cids_cache.json alone (offline; see
build_cids_cache.py). Deterministic. Do not commit or redistribute the built tables.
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


import json
import re

import pandas as pd

XLSX = "Datasets S1-S7.xlsx"
CACHE = HERE / "cids_cache.json"
MALTOL = "Maltol"
MALTOL_OAV = {"01": 30, "02": 60, "03": 750, "04": 1500}  # S2 header: maltol OAV30 / OAV60 / OAV750 / OAV1500
SOLVENT = "water (odorant pre-diluted to 1% g/g in 1,2-propanediol)"  # SI Materials; S2 footnote a
# S4 'group' (short KFO name) -> exact S1 name, where they differ. Every other group name equals an S1
# name. 'C58' (mixtures CM5801-CM5804) is a code, not a name; S2 has only C581 =
# (2E,6Z)-nona-2,6-dien-1-ol, but the label alone does not say so, so it stays unresolved (no guess).
GROUP_TO_S1 = {
    "(+/-)-β-pinene": "(+/-)-β-pinene, sum of isomers",
    "(2R/2S)-2-methylbutyl acetate": "(2R/2S)-2-methylbutyl acetate, sum of isomers",
    "(2R/2S)-2-sulfanylpentan-3-one": "(2R/2S)-2-sulfanylpentan-3-one, sum of isomers",
    "(3R/3S)-3-hydroxybutan-2-one": "(3R/3S)-3-hydroxybutan-2-one, sum of isomers",
    "(3R/3S)-3-sulfanylpentan-2-one": "(3R/3S)-3-sulfanylpentan-2-one, sum of isomers",
    "(4R/4S)-γ-octalactone": "(4R/4S)-γ-octalactone, sum of isomers",
    "(4R/4S)-γ-undecalactone": "(4R/4S)-γ-undecalactone, sum of isomers",
    "(5R/5S)-δ-octalactone": "(5R/5S)-δ-octalactone, sum of isomers",
    "(R/S)-limonene": "(R/S)-limonene, sum of isomers",
    "2-[(1R/1S)-4-methylcyclohex-3-en-1-yl]propane-2-thiol":
        "2-[(1R/1S)-4-methylcyclohex-3-en-1-yl]propane-2-thiol ((R/S)-1-p-menthene-8-thiol), sum of isomers",
    "2-furfurylthiol": "furan-2-ylmethanethiol(2-furfurylthiol)",
    "2-methoxy-3-(propan-2-ylpyrazine": "2-methoxy-3-(propan-2-yl)pyrazine",  # bracket typo in S4
    "E-β-damascenone": "(2E)-1-(2,6,6-trimethylcyclohexa-1,3-dien-1-yl)but-2-en-1-one (E-β-damascenone)",
    "furaneol": "4-hydroxy-2,5-dimethyl-3(2H)-furanone (furaneol)",
    "methionol": "3-(methylsulfanyl)propanol (methionol)",
    "p-anisaldehyde": "4-methoxy-benzaldehyde(p-anisaldehyde)",
    "p-mentha-1,3,8-triene": "1-methyl-4-(prop-1-en-2-yl)cyclohexa-1,3-diene (p-mentha-1,3,8-triene)",
    "trans-isoeugenol": "2-methoxy-4-[(E)-prop-1-en-1-yl] phenol (trans isoeugenol)",
    "vanillin": "4-hydroxy-3-methoxy benzaldehyde(vanillin)",
    "β-ionone": "(3E)-4-(2,6,6-trimethylcyclohex-1-en-1-yl)but-3-en-2-one(β-ionone)",
}
UNRESOLVED_GROUPS = {"C58"}
# S3 codes GM9301-GM9304 are FM9301-FM9304 in S4 (hexanoic acid, KFO F93 in S2; there is no G93).
# Their S3 values equal S4's pleasantness/PKFOs/PMaltol columns (asserted), so the S4/S2 code is used.
S3_CODE_FIX = {f"GM930{i}": f"FM930{i}" for i in range(1, 5)}
CODE_RE = re.compile(r"^([A-Z]?)M(\d+)(0[1-4])(-2)?$")


def norm_cas(c):
    c = re.sub(r"[\u2010-\u2015\u2212]", "-", str(c))  # Unicode hyphens in S1/S2
    return re.sub(r"\s+", "", c)


def read_sheets(path):
    return pd.read_excel(path, sheet_name=None, header=None)


# S1 gives CAS 8598-27-5 for p-mentha-1,3,8-triene (no PubChem match); S2 gives 18368-95-1, which
# PubChem lists for p-mentha-1,3,8-triene (the name agrees). The S2 CAS is used.
S1_CAS_FIX = {"1-methyl-4-(prop-1-en-2-yl)cyclohexa-1,3-diene (p-mentha-1,3,8-triene)": ("8598-27-5", "18368-95-1")}


def odorants(x):
    """S1: odorant name -> (CAS, purity, supplier)."""
    s1 = x["datasets S1"].iloc[1:]
    s1 = s1[s1[1].notna()]
    out = {str(n).strip(): (norm_cas(c), p, str(s).strip()) for n, c, p, s in zip(s1[1], s1[2], s1[3], s1[4])}
    for n, (old, new) in S1_CAS_FIX.items():
        assert out[n][0] == old
        out[n] = (new,) + out[n][1:]
    assert len(out) == 67, len(out)
    return out


def kfo_dilutions(x):
    """S2: KFO code (e.g. A103) -> (CAS, KFO OAV or None, threshold as released)."""
    s2 = x["datasets S2"].iloc[2:]
    s2 = s2[s2[0].astype(str).str.match(r"^[A-K]\d+$")]
    assert len(s2) == 92  # SI: 92 dilutions for KFOs
    out = {}
    for code, cas, thr, oav in zip(s2[0], s2[2], s2[3], s2[4]):
        oav = pd.to_numeric(oav, errors="coerce")  # one cell is '0.01ug/L' (B42), not an OAV -> blank
        out[str(code)] = (norm_cas(cas), None if pd.isna(oav) else float(oav), str(thr).strip())
    return out


def group_to_s1(group, s1):
    if group in UNRESOLVED_GROUPS:
        return None
    name = GROUP_TO_S1.get(group, group)
    assert name in s1, group
    return name


def load(path):
    x = read_sheets(path)
    s1, s2 = odorants(x), kfo_dilutions(x)
    s3 = x["datasets S3"]
    assert [str(c) for c in s3.iloc[0, 1:]] == ["Pmix", "PMaltol", "PKFOs", "IKM", "IMaltol", "IKFOs", "IKmix", "IMmix"]
    s3 = s3.iloc[1:].copy()
    s3.columns = ["code", "Pmix", "PMaltol", "PKFOs", "IKM", "IMaltol", "IKFOs", "IKmix", "IMmix"]
    s3["code"] = s3["code"].astype(str).str.strip()
    s4 = x["datasets S4"]
    head = [str(c).strip() for c in s4.iloc[0]]
    assert head[:2] == ["name", "group"] and head[-3:] == ["pleasantness", "PKFOs", "PMaltol"]
    descriptors = head[2:-3]
    assert len(descriptors) == 113 == len(set(descriptors))  # SI: 113 aroma descriptors
    s4 = s4.iloc[1:].copy()
    s4.columns = ["code", "group"] + descriptors + ["pleasantness", "PKFOs", "PMaltol"]
    s4["code"] = s4["code"].astype(str).str.strip()
    s4["group"] = s4["group"].astype(str).str.strip()
    # S3 <-> S4 consistency, then the code fix
    s4i = s4.set_index("code")
    for c3, c4 in S3_CODE_FIX.items():
        r3, r4 = s3.set_index("code").loc[c3], s4i.loc[c4]
        assert all(abs(float(r3[a]) - float(r4[b])) < 1e-9 for a, b in
                   [("Pmix", "pleasantness"), ("PKFOs", "PKFOs"), ("PMaltol", "PMaltol")])
    s3["code"] = s3["code"].replace(S3_CODE_FIX)
    assert s3["code"].is_unique and set(s3["code"]) == set(s4["code"]) and len(s3) == 388
    return s1, s2, s3, s4, descriptors


def build(s1, s2, s3, s4, descriptors, cid_of):
    stim, mix = [], []
    for code, group in zip(s4["code"], s4["group"]):
        m = CODE_RE.match(code)
        assert m, code
        letter, digits, level, dup = m.groups()
        s1name = group_to_s1(group, s1)
        # KFO OAV: only when the parsed KFO code (S4 code letter + digits) is an S2 dilution of the same
        # odorant; otherwise unknown (S2 lists 368 codes, S3/S4 use 388 partly different codes).
        kfo_code = f"{letter}{digits}"
        oav, thr = None, None
        if s1name is not None and kfo_code in s2 and s2[kfo_code][0] == s1[s1name][0]:  # same CAS
            _, oav, thr = s2[kfo_code]
        cas = s1[s1name][0] if s1name else None
        cid = cid_of.get(cas) if cas else None
        stim.append(dict(Stimulus=code, Mixture=code, kfo_name=s1name or group, kfo_CAS=cas,
                         kfo_code=kfo_code if oav is not None else None, kfo_concentration_OAV=oav,
                         kfo_threshold_mg_kg_as_released=thr, maltol_concentration_OAV=MALTOL_OAV[level],
                         replicate=2 if dup else 1))
        mix.append(dict(Mixture=code, CID=cid, concentration_OAV=oav, solvent=SOLVENT, name=s1name or group))
        mix.append(dict(Mixture=code, CID=cid_of[s1[MALTOL][0]], concentration_OAV=MALTOL_OAV[level],
                        solvent=SOLVENT, name="maltol"))
    stimuli = pd.DataFrame(stim)
    stimuli["replicate"] = stimuli["replicate"].astype("Int64")
    stimuli = stimuli.set_index("Stimulus").sort_index()
    # '-2' codes: second evaluation. SI: "20 duplicated mixtures"; 20 of the 28 '-2' codes have their
    # base code in the data (duplicate_of), the other 8 do not.
    base = [re.sub(r"-2$", "", str(c)) for c in stimuli.index]
    stimuli["duplicate_of"] = [b if (s != b and b in stimuli.index) else None for s, b in zip(stimuli.index, base)]
    assert stimuli["duplicate_of"].notna().sum() == 20
    mixtures = pd.DataFrame(mix)
    mixtures["CID"] = mixtures["CID"].astype("Int64")
    mixtures = mixtures.sort_values(["Mixture", "name"], kind="stable").set_index("Mixture")

    b1 = s3.rename(columns={
        "code": "Stimulus", "Pmix": "pleasantness_mixture_0_10", "PMaltol": "pleasantness_maltol_alone_0_10",
        "PKFOs": "pleasantness_kfo_alone_0_10", "IKM": "intensity_mixture_unspecified_scale",
        "IMaltol": "intensity_maltol_alone_unspecified_scale", "IKFOs": "intensity_kfo_alone_unspecified_scale",
        "IKmix": "intensity_kfo_in_mixture_unspecified_scale", "IMmix": "intensity_maltol_in_mixture_unspecified_scale"})
    # Intensity scale: the SI defers to the authors' earlier report (Food Chem 456:139951, 2024) and does
    # not restate it; released values are panel means in 0.71-6.42.
    for c in b1.columns[1:]:
        b1[c] = pd.to_numeric(b1[c])
    b1 = b1.sort_values("Stimulus").set_index("Stimulus")
    for c in [c for c in b1.columns if c.startswith("pleasantness")]:
        assert b1[c].between(0, 10).all()

    long = s4.melt(id_vars=["code"], value_vars=descriptors, var_name="raw_descriptor", value_name="frequency_pct")
    long["frequency_pct"] = pd.to_numeric(long["frequency_pct"])
    # 8 blank cells in S4 ('toffee' for AM203xx/AM204xx, i.e. furaneol mixtures): no row, not 0
    assert long["frequency_pct"].isna().sum() == 8
    long = long.dropna(subset=["frequency_pct"])
    assert long["frequency_pct"].between(0, 100).all()
    long["descriptor"] = long["raw_descriptor"].str.lower().str.replace(r"\s+", " ", regex=True).str.strip()
    b2 = long.rename(columns={"code": "Stimulus"})[["Stimulus", "descriptor", "raw_descriptor", "frequency_pct"]]
    b2 = b2.sort_values(["Stimulus", "descriptor"], kind="stable").set_index("Stimulus")
    return stimuli, mixtures, b1, b2


def molecules_from_cache(cids):
    props = json.loads(CACHE.read_text(encoding="utf-8"))["properties"]
    mol = pd.DataFrame([props[str(c)] for c in sorted(cids)]).set_index("CID").sort_index()
    return mol[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    s1, s2, s3, s4, descriptors = load(raw[XLSX])
    cache = json.loads(CACHE.read_text(encoding="utf-8"))
    cid_of = {cas: v["cid"] for cas, v in cache["lookups"].items() if v["cid"] is not None}
    stimuli, mixtures, b1, b2 = build(s1, s2, s3, s4, descriptors, cid_of)
    molecules = molecules_from_cache(set(mixtures["CID"].dropna().astype(int)))
    assert set(b1.index) == set(stimuli.index) == set(b2.index) == set(mixtures.index)
    write_csv(molecules, args.out, "molecules.csv")
    write_csv(mixtures, args.out, "mixtures.csv")
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(b1, args.out, "behavior_1.csv")
    write_csv(b2, args.out, "behavior_2.csv")


if __name__ == "__main__":
    main()
