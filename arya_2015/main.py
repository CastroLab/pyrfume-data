#!/usr/bin/env python
"""Processing workflow for arya_2015.

Arya GH, Magwire MM, Huang W, Serrano-Negron YL, Mackay TFC, Anholt RRH (2015).
The genetic basis for variation in olfactory behavior in Drosophila melanogaster.
Chemical Senses 40(4):233-243. doi:10.1093/chemse/bjv001 (PMC4398050).

Regenerates every [processed] file in manifest.toml from the [raw] files (PMC supplementary
xlsx files). Deterministic; runs offline: molecules come only from cids_cache.json, which is
built once by build_cids_cache.py with the offline PubChem bulk resolver. See STANDARDS.md §10.

Outputs
- stimuli.csv     14 odorants (Stimulus 1-14 in Table S1 column order), CID, concentration.
- molecules.csv   PubChem properties of the resolved odorants.
- subjects.csv    186 DGRP inbred lines (Table S1) + 36 mutant / RNAi genotypes (Table S6).
- behavior_1.csv  Table S1: line-mean dipstick response score per DGRP line x odorant x sex.
- behavior_2.csv  Table S6: mean and SE of the response score per genotype x odorant x sex.
"""
import hashlib
import json
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

S1 = "supp_bjv001_Table_S1._Mean_response_scores_of_186_DGRP_lines_to_14_odorants_TFCM_Edits.xlsx"
S6 = ("supp_bjv001_Table_S6._Effects_of_disruption_of_genetic_network_components_on_olfactory_"
      "discrimination_TFCM_edits_10_23_14.xlsx")
RAW_SHA256 = {
    S1: "8c140dcca2d4a5801a6757c8d4ee7b00567edacd448888751900c85cae63d6a5",
    S6: "ffe2aea15f79617929ba9190d26fec488d92db99d35d052aa4693600c7c4be86",
}
SPECIES = "Drosophila melanogaster"

# Stimuli in Table S1 column order. Table S1 header spelling -> stimulus name used here.
# "CitDGRP*" is an editing artifact in the Table S1 header; Table S6, the Methods and the
# Figure 1 legend (same column order) call this odorant citral.
S1_HEADER_TO_NAME = {
    "Hexanal": "hexanal",
    "CitDGRP": "citral",
    "2-Heptanone": "2-heptanone",
    "2-Phenyl ethyl alcohol": "2-phenyl ethyl alcohol",
    "Methyl salicylate": "methyl salicylate",
    "Benzaldehyde": "benzaldehyde",
    "Acetophenone": "acetophenone",
    "Eugenol": "eugenol",
    "Helional": "helional",
    "l-Carvone": "l-carvone",
    "d-Carvone": "d-carvone",
    "1-Hexanol": "1-hexanol",
    "Ethyl acetate": "ethyl acetate",
    "Ethyl butyrate": "ethyl butyrate",
}
# Methods ("Behavioral assays"): "a concentration of 0.3% (v/v) for hexanal and 3.5% (v/v) for
# all other odorants". The solvent is not stated in the paper, so no solvent column is written.
CONC_PCT_V_V = {name: (0.3 if name == "hexanal" else 3.5) for name in S1_HEADER_TO_NAME.values()}

# Mi{ET1} alleles and VDRC KK RNAi lines as listed in Methods ("Drosophila melanogaster stocks").
RNAI_LINE = {
    "CdGAPr": "KK100409", "CG30440": "KK101642", "CG6424": "KK107381", "Cip4": "KK101912",
    # Methods prints "cv-c K107255" (no second K); kept as printed.
    "cv-c": "K107255", "RhoGAP68F": "KK102638", "RhoU": "KK112816", "robo": "KK108817",
    "rut": "KK109441",
}
MIET1_GENES = ["CG34113", "CG42313", "Cip4", "cv-c", "Dgk", "Gefmeso", "Pkc53E", "Pkcδ", "RhoU",
               "side", "trio"]
# Corrections applied to the parsed gene / driver columns only; Subject keeps the S6 string.
GENE_FIX = {
    # Table S6 "cdGAPr"; Methods and FlyBase symbol: "CdGAPr".
    "cdGAPr": "CdGAPr",
    # Table S6 "RhoGAP68E"; Methods: "RhoGAP68F KK102638" (KK102638 targets RhoGAP68F).
    "RhoGAP68E": "RhoGAP68F",
}
DRIVER_FIX = {
    # Table S6 "elavGAL4/cv-c-UAS": missing hyphen; every other row of panel B says "elav-GAL4".
    "elavGAL4": "elav-GAL4",
    # Table S6 "c769-GAL4"; Methods and the Table S6 legend: "c739-GAL4" (Aso et al. 2009).
    "c769-GAL4": "c739-GAL4",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_raw():
    for fname, digest in RAW_SHA256.items():
        got = sha256(HERE / fname)
        assert got == digest, f"{fname}: sha256 {got} != {digest}"


def num(v):
    """Numeric cell -> float; '.' (the source's missing-value mark) -> None."""
    if v is None or (isinstance(v, str) and v.strip() == "."):
        return None
    assert isinstance(v, (int, float)) and not isinstance(v, bool), repr(v)
    return float(v)


def read_s1():
    ws = openpyxl.load_workbook(HERE / S1, data_only=True).active
    assert ws.cell(5, 1).value == "Line"
    stim_rows, cls = [], None
    for k, col in enumerate(range(2, 30, 2)):
        cls = ws.cell(5, col).value or cls  # chemical-class header is merged across columns
        header = ws.cell(6, col).value.strip()
        adjusted = header.endswith("*")  # S1 legend: "*: Mean responses are adjusted for block effect."
        name = S1_HEADER_TO_NAME[header.rstrip("*").strip()]
        assert (ws.cell(7, col).value, ws.cell(7, col + 1).value) == ("Male", "Female")
        stim_rows.append(dict(Stimulus=k + 1, name=name, raw_name_table_s1=header,
                              source_class=cls.strip().lower(), block_adjusted=adjusted, col=col))
    assert len(stim_rows) == 14 and all(ws.cell(6, c).value is None for c in range(30, 38))

    obs = []
    for r in range(8, ws.max_row + 1):
        line = ws.cell(r, 1).value
        if line is None:
            continue
        line = line.strip()
        assert line.startswith("DGRP_"), line
        for s in stim_rows:
            for sex, off in (("male", 0), ("female", 1)):
                obs.append(dict(Stimulus=s["Stimulus"], Subject=line, sex=sex,
                                response_score_0_5=num(ws.cell(r, s["col"] + off).value),
                                block_adjusted=s["block_adjusted"]))
    return stim_rows, pd.DataFrame(obs)


def read_s6(name_to_stim):
    ws = openpyxl.load_workbook(HERE / S6, data_only=True).active
    obs, subj, panel, odor_cols = [], [], None, None
    for r in range(1, ws.max_row + 1):
        a = ws.cell(r, 1).value
        if a is None:
            continue
        a = a.strip()
        if a in ("(A)", "(B)", "(C)"):
            panel = a[1]
            odor_cols = {}
            for c in range(2, ws.max_column + 1):
                v = ws.cell(r, c).value
                if v is not None:
                    odor_cols[c] = name_to_stim[v.strip().lower()]
            continue
        if a == "Genotype":
            for c in odor_cols:
                hdr = [ws.cell(r, c + i).value for i in range(4)]
                assert hdr == ["Male Mean", "Male SE", "Female Mean", "Female SE"], hdr
            continue
        subj.append(dict(Subject=a, panel=panel))
        for c, stim in odor_cols.items():
            for sex, off in (("male", 0), ("female", 2)):
                obs.append(dict(Stimulus=stim, Subject=a, sex=sex,
                                response_score_0_5_mean=num(ws.cell(r, c + off).value),
                                response_score_0_5_se=num(ws.cell(r, c + off + 1).value)))
    return subj, pd.DataFrame(obs)


def describe_s6_subject(subject, panel):
    """Parse a Table S6 genotype string into type / gene / allele / driver (Methods, Table S6 legend)."""
    d = dict(Subject=subject, source_table=f"S6{panel}", species=SPECIES)
    if panel == "A":
        if subject == "Control":
            d.update(subject_type="mi_et1_control",
                     notes="co-isogenic control of the Mi{ET1} insertion lines (Bloomington)")
        else:
            gene = next(g for g in sorted(MIET1_GENES, key=len, reverse=True) if subject.startswith(g))
            allele = subject[len(gene):]
            assert allele.startswith("MB") and allele[2:].isdigit(), subject
            d.update(subject_type="mi_et1_insertion", gene=gene, allele=allele)
        return d
    driver, construct = subject.split("/")
    driver = DRIVER_FIX.get(driver, driver)
    d["gal4_driver"] = driver
    if construct == "Control":
        d.update(subject_type="gal4_control",
                 notes="GAL4 driver crossed to the VDRC progenitor control y w1118;P{attP,y+w3}")
    else:
        assert construct.endswith("-UAS"), subject
        gene = construct[: -len("-UAS")]
        gene = GENE_FIX.get(gene, gene)
        d.update(subject_type="gal4_uas_rnai", gene=gene, allele=RNAI_LINE[gene])
    return d


def main():
    check_raw()
    cache = json.loads(CACHE.read_text())
    assert cache["resolver"] == "pubchem_bulk"

    # 1. Stimuli
    stim_rows, b1 = read_s1()
    stimuli = pd.DataFrame(stim_rows).drop(columns=["col", "block_adjusted"]).set_index("Stimulus")
    name_to_cid = {v["stimulus"]: v["cid"] for v in cache["lookups"].values()}
    stimuli.insert(0, "CID", stimuli["name"].map(name_to_cid).astype("Int64"))
    stimuli.insert(2, "concentration_pct_v_v", stimuli["name"].map(CONC_PCT_V_V))
    name_to_stim = {n: s for s, n in stimuli["name"].items()}

    # 2. Molecules (from the frozen cache only)
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    cols = ["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids])[cols]
    molecules["CID"] = molecules["CID"].astype(int)
    molecules = molecules.set_index("CID").sort_index()

    # 3. Behavior tables
    b1 = b1.sort_values(["Stimulus", "Subject", "sex"]).set_index("Stimulus")
    s6_subj, b2 = read_s6(name_to_stim)
    b2 = b2.sort_values(["Stimulus", "Subject", "sex"]).set_index("Stimulus")

    # 4. Subjects: DGRP lines, then S6 genotypes. Subject IDs are the source strings verbatim.
    dgrp = sorted(b1["Subject"].unique(), key=lambda s: int(s.split("_")[1]))
    rows = [dict(Subject=s, subject_type="dgrp_line", source_table="S1", species=SPECIES) for s in dgrp]
    rows += [describe_s6_subject(d["Subject"], d["panel"]) for d in s6_subj]
    subjects = pd.DataFrame(rows)[["Subject", "subject_type", "source_table", "species", "gene", "allele",
                                   "gal4_driver", "notes"]]
    assert subjects["Subject"].is_unique
    subjects = subjects.set_index("Subject")

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
