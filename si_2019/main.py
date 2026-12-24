#!/usr/bin/env python
"""Processing workflow for si_2019.

Si G, Kanwal JK, Hu Y, Tabone CJ, Baron J, Berck M, Vignoud G, Samuel ADT (2019).
Structured odorant response patterns across a complete olfactory receptor neuron population.
Neuron 101(5):950-962. doi:10.1016/j.neuron.2018.12.030

Raw data: https://github.com/samuellab/Larval-ORN (MIT License), commit
1618850795214b9d1649caccc5ab96fbc9ada7ba.

Regenerates every [processed] file in manifest.toml from the [raw] files.
Deterministic; runs offline (molecules come from cids_cache.json, built by
build_cids_cache.py with tools/pubchem_bulk.py). See STANDARDS.md §10.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_DOSE = HERE / "data_s1.csv"          # Larval-ORN/Figure2/data/Data S1.csv
RAW_EC50 = HERE / "log_10_EC50.csv"      # Larval-ORN/Figure3/results/log_10_EC50.csv
RAW_SHA256 = {
    "data_s1.csv": "7e974794458528f155ebf23763ae0df558b61b743c5583ae61fc90a5bb5e3203",
    "log_10_EC50.csv": "0dffb0a1b37ae99091bfb27d3bdfdfef6724dfc8bd3699cf573579d52592ee39",
}

# Odorants in the order of their first appearance in Data S1. CAS numbers are copied from the
# paper's KEY RESOURCES TABLE (all odorants from Sigma-Aldrich); `paper_name` is the name used
# there. The 35th odorant of that table, pentanoic acid (CAS 109-52-4), is not in Data S1 or in
# the EC50 matrix (the paper analyses 34 odorants) and is therefore not a stimulus here.
# `lookup` lists the cids_cache.json keys tried in order (first non-null CID wins); see
# build_cids_cache.py for how each lookup was resolved.
ODORANTS = [
    # (name in Data S1, paper_name, CAS as printed in the paper, lookup keys)
    ("1-pentanol", "1-pentanol", "71-41-0", ["71-41-0"]),
    ("3-pentanol", "3-Pentanol", "584-02-1", ["584-02-1"]),
    ("6-methyl-5-hepten-2-ol", "6-methyl-5-hepten-2-ol", "1569-60-4", ["1569-60-4"]),
    ("3-octanol", "3-octanol", "589-98-0", ["589-98-0"]),
    ("trans-3-hexen-1-ol", "Trans-3-Hexen-1-ol", "928-97-2", ["928-97-2"]),
    ("methyl phenyl sulfide", "Methyl phenyl sulfide (Thioanisole)", "100-68-5", ["100-68-5"]),
    ("anisole", "Anisole", "100-66-3", ["100-66-3"]),
    ("2-acetylpyridine", "2-acetylpyridine", "1122-62-9", ["1122-62-9"]),
    ("2,5-dimethylpyrazine", "2,5-dimethylpyrazine", "123-32-0", ["123-32-0"]),
    ("pentyl acetate", "Pentyl acetate", "628-63-7", ["628-63-7"]),
    ("geranyl acetate", "Geranyl acetate", "105-87-3", ["105-87-3"]),
    ("2-methoxyphenyl acetate", "2-Methoxyphenyl acetate", "613-70-7", ["613-70-7"]),
    ("trans,trans-2,4-nonadienal", "Trans, trans-2,4-Nonadienal", "5910-87-2", ["5910-87-2"]),
    ("4-methyl-5-vinylthiazole", "4-Methyl-5-vinylthiazole", "1759-28-0", ["1759-28-0"]),
    ("4,5-dimethylthiazole", "4,5-Dimethylthiazole", "3581-91-7", ["3581-91-7"]),
    ("4-hexen-3-one", "4-Hexen-3-one", "2497-21-4", ["2497-21-4"]),
    ("2-nonanone", "2-Nonanone", "821-55-6", ["821-55-6"]),
    ("acetal", "Acetal", "105-57-7", ["105-57-7"]),
    ("2-phenyl ethanol", "2-phenylethanol", "60-12-8", ["60-12-8"]),
    ("butyl acetate", "Butyl acetate", "123-86-4", ["123-86-4"]),
    ("ethyl acetate", "Ethyl acetate", "141-78-6", ["141-78-6"]),
    ("benzaldehyde", "Benzaldehyde", "100-52-7", ["100-52-7"]),
    ("2-heptanone", "2-heptanone", "110-43-0", ["110-43-0"]),
    ("methyl salicylate", "Methyl salicylate", "119-36-8", ["119-36-8"]),
    ("ethyl butyrate", "Ethyl butyrate", "105-54-4", ["105-54-4"]),
    ("isoamyl acetate", "Isoamyl acetate", "123-92-2", ["123-92-2"]),
    # The paper prints CAS 5899-91-3, which fails the CAS check digit (see
    # build_cids_cache.cas_valid) and matches nothing in PubChem. The source name matches
    # exactly one CID, which is used.
    ("4-methylcyclohexanol", "4-methylcyclohexanol", "5899-91-3", ["5899-91-3", "4-methylcyclohexanol"]),
    ("hexyl acetate", "Hexyl acetate", "142-92-7", ["142-92-7"]),
    ("linalool", "Linalool", "78-70-6", ["78-70-6"]),
    ("benzyl acetate", "Benzyl acetate", "140-11-4", ["140-11-4"]),
    ("4-phenyl-2-butanol", "4-phenyl-2-butanol", "2344-70-9", ["2344-70-9"]),
    # The paper prints CAS 18484-69-6 for (1R)-(-)-myrtenal; its check digit fails and PubChem
    # has no such CAS. 18486-69-6 (one digit apart, valid check digit) is tried as a correction
    # and accepted by build_cids_cache.py only if the paper's name "(1R)-(-)-myrtenal" matches
    # the same single CID (two source identifiers must agree).
    ("myrtenal", "(1R)-(-)-myrtenal", "18484-69-6", ["18484-69-6", "18486-69-6"]),
    ("menthol", "Menthol", "89-78-1", ["89-78-1"]),
    ("nonane", "Nonane", "111-84-2", ["111-84-2"]),
]

# Typos in the odorant names of the original Data S1 (Figure3/data/Data S1.csv), corrected by
# the authors in Figure2/data/Data S1.csv (the copy used here) and in Figure2/functions/LoadData.m.
# The EC50 table carries names quoted in single quotes and one trailing space
# ("'4-methylcyclohexanol '"); both are stripped below.
NAME_FIXES = {"4-methylcyclohexane": "4-methylcyclohexanol", "4-pheny-2-butanol": "4-phenyl-2-butanol"}

# ORN columns in Data S1 are named by the odorant receptor expressed. Two ORNs co-express two
# receptors (Or33b/Or47a and Or94a/Or94b; Kreher et al. 2005). Gene IDs from NCBI Gene
# (Drosophila_melanogaster.gene_info, downloaded 2026-12-23); FlyBase IDs from its dbXrefs.
GENES = {
    "Or1a": (30978, "FBgn0029521"), "Or13a": (32562, "FBgn0030715"), "Or22c": (33381, "FBgn0026396"),
    "Or24a": (33623, "FBgn0026394"), "Or30a": (34236, "FBgn0032096"), "Or33a": (34601, "FBgn0026392"),
    "Or33b": (34602, "FBgn0026391"), "Or35a": (34918, "FBgn0028946"), "Or42a": (35514, "FBgn0033041"),
    "Or42b": (35516, "FBgn0033043"), "Or45a": (35958, "FBgn0033404"), "Or45b": (35980, "FBgn0033422"),
    "Or47a": (36187, "FBgn0026386"), "Or49a": (36350, "FBgn0033727"), "Or59a": (37711, "FBgn0026384"),
    "Or63a": (38354, "FBgn0035382"), "Or67b": (39120, "FBgn0036019"), "Or74a": (39929, "FBgn0036709"),
    "Or82a": (318778, "FBgn0041621"), "Or83a": (40648, "FBgn0037322"), "Or85c": (41008, "FBgn0037591"),
    "Or94a": (42711, "FBgn0039033"), "Or94b": (42712, "FBgn0039034"),
}
ORN_GENES = {"Or33b-47a": ["Or33b", "Or47a"], "Or94a-94b": ["Or94a", "Or94b"]}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def odorant_id(i):
    return f"O{i + 1:02d}"


def stimulus_id(oid, log10_dil):
    return f"{oid}_{log10_dil:d}"


def load_dose():
    raw = pd.read_csv(RAW_DOSE, dtype={"Exp_ID": str, "Odor": str})
    raw["Odor"] = raw["Odor"].str.strip().replace(NAME_FIXES)
    orns = list(raw.columns[3:])
    # Concentrations are dilutions (fraction of odorant in deionized water), exact powers of ten.
    log10 = np.log10(raw["Concentration"].astype(float))
    assert np.allclose(log10, log10.round(), atol=1e-9), "non power-of-ten dilution"
    raw["log10_dilution"] = log10.round().astype(int)
    return raw, orns


def main():
    for name, digest in RAW_SHA256.items():
        assert sha256(HERE / name) == digest, f"sha256 mismatch for {name}"
    cache = json.loads(CACHE.read_text())
    raw, orns = load_dose()

    # 1. Odorants -> CID
    names = [o[0] for o in ODORANTS]
    assert list(raw["Odor"].drop_duplicates()) == names, "odorant list/order changed"
    oid = {n: odorant_id(i) for i, n in enumerate(names)}
    cid_of = {}
    for name, _, _, keys in ODORANTS:
        cid = None
        for k in keys:
            cid = cache["lookups"][k]["cid"]
            if cid is not None:
                break
        cid_of[name] = cid

    # 2. Stimuli: one odorant-level row per odorant (dilution series; referenced by the EC50
    #    table) and one row per odorant x dilution actually delivered (referenced by the
    #    dose-response tables).
    meta = {o[0]: o for o in ODORANTS}
    rows = []
    for name in names:
        _, paper_name, cas, _ = meta[name]
        base = dict(Odorant=oid[name], CID=cid_of[name], name=name, paper_name=paper_name, CAS=cas,
                    solvent="water")
        rows.append(dict(Stimulus=oid[name], **base, concentration_log10_dilution=None,
                         concentration_dilution=None))
        for ld in sorted(raw.loc[raw["Odor"] == name, "log10_dilution"].unique()):
            rows.append(dict(Stimulus=stimulus_id(oid[name], int(ld)), **base,
                             concentration_log10_dilution=int(ld), concentration_dilution=10.0 ** int(ld)))
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    stimuli["concentration_log10_dilution"] = stimuli["concentration_log10_dilution"].astype("Int64")
    stimuli = stimuli[["Odorant", "CID", "name", "paper_name", "CAS", "concentration_log10_dilution",
                       "concentration_dilution", "solvent"]]

    # 3. Molecules, from the frozen cache only (no network)
    cids = sorted({c for c in cid_of.values() if c is not None})
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # 4. Subjects: one per ORN type (named by receptor)
    subj = []
    for orn in orns:
        genes = ORN_GENES.get(orn, [orn])
        subj.append(dict(Subject=orn, gene_symbol=";".join(genes), species="Drosophila melanogaster",
                         accession=";".join(GENES[g][1] for g in genes),
                         ncbi_gene_id=";".join(str(GENES[g][0]) for g in genes),
                         cell_type="larval olfactory receptor neuron (dorsal organ)"))
    subjects = pd.DataFrame(subj).set_index("Subject").sort_index()

    # 5. physiology_1: per-recording peak dF/F, long form. NaN in Data S1 = ORN not recorded in
    #    that recording (the 1e-11..1e-7 series of 2-heptanone and methyl salicylate record only
    #    Or85c resp. Or22c, which are NaN in the 1e-8..1e-4 series; hexyl acetate recordings
    #    cover varying ORN subsets); those cells are dropped. Exact zeros are kept as released.
    raw["Stimulus"] = [stimulus_id(oid[o], int(ld)) for o, ld in zip(raw["Odor"], raw["log10_dilution"])]
    raw["row"] = np.arange(len(raw))
    long = raw.melt(id_vars=["Stimulus", "Exp_ID", "row"], value_vars=orns, var_name="Subject",
                    value_name="response_dF_F")
    long = long.dropna(subset=["response_dF_F"])
    long["orn_order"] = long["Subject"].map({o: i for i, o in enumerate(orns)})
    long = long.sort_values(["row", "orn_order"])
    phys1 = long.rename(columns={"Exp_ID": "exp_id"})[["Stimulus", "Subject", "exp_id", "response_dF_F"]]
    phys1 = phys1.set_index("Stimulus")

    # 6. physiology_2: mean and SEM across recordings (as Figure2/functions/LoadData.m: mean and
    #    std(ddof=1)/sqrt(n) over non-NaN recordings; no fill-in of missing dilutions).
    g = long.groupby(["Stimulus", "Subject"], sort=False)["response_dF_F"]
    phys2 = pd.DataFrame({"response_dF_F_mean": g.mean(), "response_dF_F_sem": g.std(ddof=1) / np.sqrt(g.count()),
                          "n_recordings": g.count()}).reset_index()
    order = {s: i for i, s in enumerate(stimuli.index)}
    phys2["s_order"] = phys2["Stimulus"].map(order)
    phys2["orn_order"] = phys2["Subject"].map({o: i for i, o in enumerate(orns)})
    phys2 = phys2.sort_values(["s_order", "orn_order"]).drop(columns=["s_order", "orn_order"]).set_index("Stimulus")

    # 7. physiology_3: fitted log10(EC50) (units: log10 dilution) from the population MLE fit
    #    (Figure 3B). NaN = no EC50 (much lower sensitivity; set to zero sensitivity in the
    #    paper's PCA) -> kept as blank rows so absence of an estimate is explicit.
    ec = pd.read_csv(RAW_EC50, index_col=0)  # labels carry literal single quotes; stripped below
    ec.index = [s.strip().strip("'").strip() for s in ec.index]
    ec.columns = [c.strip().strip("'").strip() for c in ec.columns]
    ec.index = [NAME_FIXES.get(s, s) for s in ec.index]
    assert list(ec.index) == names and list(ec.columns) == orns
    e = ec.stack(future_stack=True).rename("ec50_log10_dilution").reset_index()
    e.columns = ["name", "Subject", "ec50_log10_dilution"]
    e.insert(0, "Stimulus", e["name"].map(oid))
    e["ec50_fitted"] = e["ec50_log10_dilution"].notna()
    phys3 = e.drop(columns=["name"]).set_index("Stimulus")

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)
    phys3.to_csv(HERE / "physiology_3.csv", **CSV_KW)


if __name__ == "__main__":
    main()
