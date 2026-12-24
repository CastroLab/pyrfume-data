#!/usr/bin/env python
"""Processing workflow for jiang_2015 (Jiang et al. 2015, Nat Neurosci, doi 10.1038/nn.4104).

pS6-IP RNA-Seq of mouse olfactory epithelium after 1 h odor exposure (GEO GSE59324).
Raw: GSE59324_RAW.tar (23 per-sample gene count tables) and GSE59324_family.soft.gz (GEO sample
metadata). Regenerates every [processed] file of manifest.toml, deterministically and offline.

What is (and is not) computed: the processed table holds the per-sample read counts exactly as
released by GEO (no normalisation, no rounding, no enrichment statistics). Per GEO
"Supplementary_files_format_and_content", each count file has a gene-name column and 20 count
columns, one per iteration of the multi-mapping read distribution (Methods, "Reads mapping and
test for enrichment"). Column 1 = uniquely mapped reads only; column 20 = final iteration, the
counts the authors used (they rounded them before edgeR; the released values are unrounded and
kept as released).
"""
import gzip
import hashlib
import io
import json
import re
import tarfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW_TAR = HERE / "GSE59324_RAW.tar"
RAW_SOFT = HERE / "GSE59324_family.soft.gz"
SHA256 = {
    RAW_TAR.name: "64974ee0de637a2141ed594205cd282e03412d463ecf49d4094b5f1036e7585f",
    RAW_SOFT.name: "c1bad90fb7cb78d31a7b205f3947d2115d7338d15f2121554a90e80fa0c899a3",
}

# GEO sample title "<library>: pS6-IP from <condition> olfactory epithelium" -> Stimulus
CONDITION = {
    "control": "control_water",
    "100% acetophenone stimulated": "acetophenone_100pct",
    "1% acetophenone stimulated": "acetophenone_1pct",
    "100% TMT stimulated": "tmt_100pct",
    "1% TMT stimulated": "tmt_1pct",
}
# Receptor genes kept as subjects: canonical main-olfactory-epithelium chemoreceptor families.
RECEPTOR_PREFIX = {"Olfr": "OR", "Taar": "TAAR"}
PLATFORM = {"GPL13112": "Illumina HiSeq 2000", "GPL16417": "Illumina MiSeq"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_soft(path):
    """Return one dict per GEO sample with the fields used here (all lists kept in file order)."""
    samples, cur = [], None
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("^"):
                cur = None
                if line.startswith("^SAMPLE = "):
                    cur = {"sample": line.split(" = ", 1)[1], "description": []}
                    samples.append(cur)
                continue
            if cur is None or " = " not in line:
                continue
            key, val = line.split(" = ", 1)
            if key == "!Sample_title":
                cur["title"] = val
            elif key == "!Sample_description":
                cur["description"].append(val)
            elif key == "!Sample_platform_id":
                cur["platform_id"] = val
            elif key == "!Sample_treatment_protocol_ch1":
                cur["treatment"] = val
            elif key == "!Sample_supplementary_file_1":
                cur["file"] = val.rsplit("/", 1)[1]
    return samples


def sample_table(samples):
    rows = []
    for s in samples:
        m = re.match(r"^(\w+): pS6-IP from (.+?) olfactory epithelium$", s["title"])
        library, condition = m.group(1), m.group(2)
        stim = CONDITION[condition]
        # Experiment (odorant series) from the GEO treatment protocol; litter from the description
        # ("No_litter1", "Ac_litter2", "1pTMT_litter3", ...). Litter numbers restart per series.
        if "acetophenone" in s["treatment"]:
            exp = "acetophenone"
        elif "TMT" in s["treatment"]:
            exp = "tmt"
        else:
            raise ValueError(s["treatment"])
        lit = [d for d in s["description"] if re.match(r"^(No|Ac|1pAc|TMT|1pTMT)_litter\d+$", d)]
        assert len(lit) == 1, s
        prefix, n = re.match(r"^(\w+?)_litter(\d+)$", lit[0]).groups()
        assert (prefix == "No") == (stim == "control_water"), s
        if stim != "control_water":
            assert stim.startswith(exp), s
        rows.append({
            "sample": s["sample"], "library": library, "experiment": exp,
            "litter": f"{exp}_litter{n}", "group": "control" if stim == "control_water" else "odor",
            "platform": PLATFORM[s["platform_id"]], "Stimulus": stim, "file": s["file"],
        })
    return pd.DataFrame(rows)


def read_counts(tar, member):
    """Read one GEO count file as strings (values kept byte-exact as released)."""
    with tar.extractfile(member) as fh:
        text = gzip.decompress(fh.read()).decode("utf-8")
    df = pd.read_csv(io.StringIO(text), sep="\t", header=None, dtype=str, keep_default_na=False)
    assert df.shape[1] == 21, member
    assert df[0].is_unique, member
    for c in range(1, 21):  # every value must be a non-negative number
        assert (pd.to_numeric(df[c]) >= 0).all(), (member, c)
    return df


def main():
    for p in (RAW_TAR, RAW_SOFT):
        assert sha256(p) == SHA256[p.name], f"sha256 mismatch for {p.name}"

    samples = sample_table(parse_soft(RAW_SOFT))
    assert len(samples) == 23

    cache = json.loads((HERE / "cids_cache.json").read_text())
    lk = cache["lookups"]

    # 1. Stimuli
    stimuli = pd.DataFrame([
        # Methods: control mice were exposed to 10 ul distilled water on filter paper (no odorant).
        {"Stimulus": "control_water", "CID": None, "name": "distilled water (no-odor control)",
         "concentration_pct_v_v": None},
        {"Stimulus": "acetophenone_100pct", "CID": lk["acetophenone"]["cid"],
         "name": "acetophenone", "concentration_pct_v_v": 100.0},
        {"Stimulus": "acetophenone_1pct", "CID": lk["acetophenone"]["cid"],
         "name": "acetophenone", "concentration_pct_v_v": 1.0},
        {"Stimulus": "tmt_100pct", "CID": lk["2,5-dihydro-2,4,5-trimethylthiazoline"]["cid"],
         "name": "2,5-dihydro-2,4,5-trimethylthiazoline", "concentration_pct_v_v": 100.0},
        {"Stimulus": "tmt_1pct", "CID": lk["2,5-dihydro-2,4,5-trimethylthiazoline"]["cid"],
         "name": "2,5-dihydro-2,4,5-trimethylthiazoline", "concentration_pct_v_v": 1.0},
    ]).set_index("Stimulus").sort_index()
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    assert set(samples["Stimulus"]) == set(stimuli.index)

    # 2. Molecules (from the frozen bulk-resolver cache only; no network)
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # 3. Measurements: long form, one row per sample x receptor gene
    parts, genes_ref = [], None
    with tarfile.open(RAW_TAR) as tar:
        members = {m.name: m for m in tar.getmembers()}
        assert set(members) == set(samples["file"]), "tar members != GEO sample files"
        for s in samples.itertuples(index=False):
            df = read_counts(tar, members[s.file])
            genes = set(df[0])
            if genes_ref is None:
                genes_ref = genes
            assert genes == genes_ref, f"gene set differs in {s.file}"
            keep = df[df[0].str.match(r"^(%s)" % "|".join(RECEPTOR_PREFIX))]
            part = pd.DataFrame({
                "Stimulus": s.Stimulus, "Subject": keep[0].values, "sample": s.sample,
                "library": s.library, "experiment": s.experiment, "litter": s.litter,
                "group": s.group, "platform": s.platform,
                "read_count_unique": keep[1].values, "read_count": keep[20].values,
            })
            parts.append(part)
    phys = pd.concat(parts, ignore_index=True)
    phys = phys.sort_values(["Stimulus", "sample", "Subject"]).set_index("Stimulus")

    # 4. Subjects: receptor genes with the source's (mm10-era MGI) symbols; no remapping.
    subj = sorted(phys["Subject"].unique())
    subjects = pd.DataFrame({
        "Subject": subj, "gene_symbol": subj, "species": "Mus musculus",
        "target_type": [next(v for k, v in RECEPTOR_PREFIX.items() if g.startswith(k)) for g in subj],
    }).set_index("Subject")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
