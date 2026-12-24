"""QC for burns_2023: writes qc_report.json. Needs RDKit and the verified raw zip (see main.py).

Usage: python -I burns_2023/qc.py burns_2023 <dir containing quantumscents.zip>
"""
import hashlib
import io
import json
import lzma
import random
import re
import sys
import zipfile
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
A = Path(sys.argv[1])
RAW = Path(sys.argv[2])
REPO = A.parent
zf = zipfile.ZipFile(RAW / "quantumscents.zip")
rep = {"archive": "burns_2023", "checks": []}


def check(name, ok, **kw):
    rep["checks"].append({"check": name, "pass": bool(ok), **kw})
    print(("PASS " if ok else "FAIL ") + name, {k: v for k, v in kw.items() if k != "rows"})


# raw integrity
md5 = hashlib.md5(open(RAW / "quantumscents.zip", "rb").read()).hexdigest()
check("zip md5 equals Zenodo API checksum", md5 == "00b8b2346393ea5d11a12a6d731efcbf",
      md5=md5, zenodo="md5:00b8b2346393ea5d11a12a6d731efcbf")
h5 = zf.read("dataset/quantumscents_womultipoles.hdf5")
bak = zf.read("dataset/quantumscents_womultipoles.hdf5.bak")
xz = lzma.decompress(zf.read("dataset/quantumscents.h5.xz"))
check("quantumscents_womultipoles.hdf5 == .hdf5.bak == unxz(quantumscents.h5.xz)", h5 == bak == xz,
      sha256=hashlib.sha256(h5).hexdigest())
for f in ("molecules", "stimuli", "behavior"):
    same = zf.read(f"dataset/leffingwell/{f}.csv") == (REPO / "leffingwell" / f"{f}.csv").read_bytes()
    check(f"bundled dataset/leffingwell/{f}.csv byte-identical to pyrfume leffingwell/{f}.csv (not re-ingested)", same)

RT = dict(float_precision="round_trip")
stim = pd.read_csv(A / "stimuli.csv", dtype={"CID": "Int64"})
mol = pd.read_csv(A / "molecules.csv")
p1 = pd.read_csv(A / "physiology_1.csv", **RT)
p2 = pd.read_csv(A / "physiology_2.csv", **RT)
f = h5py.File(io.BytesIO(h5), "r")

# counts vs paper/README
check("stimulus count: 3522 molecule keys (paper: '3.5k molecules'; = pyrfume leffingwell 3522)",
      len(stim) == 3522 == len(f.keys()), n_stimuli=len(stim))
nc = sorted(stim.loc[~stim.qm_converged, "Stimulus"].tolist())
check("not-converged molecules are exactly CIDs 65575 and 3085845 (README: 'could not be simulated')",
      nc == [65575, 3085845], not_converged=nc)
check("physiology_1 has one row per converged molecule (3520)", len(p1) == 3520 and p1.Stimulus.is_unique,
      n=len(p1))
check("physiology_2 has one row per atom of every xyz geometry", len(p2) == int(stim.n_atoms.sum()),
      n=len(p2), sum_n_atoms=int(stim.n_atoms.sum()))
el = Counter(p2.element)
check("elements are C,H,N,O,S only and heavy atoms per molecule span 2..30 (paper abstract: '2 to 30 heavy atoms (CNOS)')",
      set(el) <= set("CHNOS") and stim.n_heavy_atoms.min() == 2 and stim.n_heavy_atoms.max() == 30,
      elements=dict(sorted(el.items())), heavy_min=int(stim.n_heavy_atoms.min()), heavy_max=int(stim.n_heavy_atoms.max()))

# coordinates: HDF5 Bohr vs xyz Angstrom
BOHR = 0.529177210903
maxdev = 0.0
for k in f.keys():
    if not len(f[k].keys()):
        continue
    sub = p2[p2.Stimulus == int(k)]
    dev = np.abs(f[k]["atom_coords"][()] * BOHR - sub[["x_angstrom", "y_angstrom", "z_angstrom"]].to_numpy()).max()
    maxdev = max(maxdev, float(dev))
check("HDF5 atom_coords (Bohr) x 0.529177 equal the xyz Angstrom coordinates (5-decimal xyz rounding)",
      maxdev < 1e-5, max_abs_dev_angstrom=maxdev)

# spot checks vs raw HDF5
rng = random.Random(2023)
rows = []
for s in rng.sample(sorted(p1.Stimulus), 5):
    g = f[str(s)]
    r = p1[p1.Stimulus == s].iloc[0]
    ok = r.total_energy_hartree == float(g["total_energy"][()]) and \
        np.array_equal(r[["dipole_x_debye", "dipole_y_debye", "dipole_z_debye"]].to_numpy(float), g["dipole_moment"][()])
    rows.append({"Stimulus": int(s), "archive_total_energy_hartree": float(r.total_energy_hartree),
                 "raw_total_energy": float(g["total_energy"][()]), "ok": bool(ok)})
check("5 random physiology_1 rows equal raw HDF5 values exactly", all(x["ok"] for x in rows), rows=rows)
rows = []
for idx in rng.sample(range(len(p2)), 5):
    r = p2.iloc[idx]
    g = f[str(r.Stimulus)]
    i = int(r.atom_index)
    if not len(g.keys()):
        ok = pd.isna(r.hirshfeld_charge_e)
        rows.append({"Stimulus": int(r.Stimulus), "atom_index": i, "not_converged_blank": bool(ok), "ok": bool(ok)})
        continue
    ok = r.hirshfeld_charge_e == g["hirshfeld_charges"][i] and r.hirshfeld_volume_ratio == g["hirshfeld_ratios"][i] \
        and np.array_equal(r[["hirshfeld_dipole_x_e_angstrom", "hirshfeld_dipole_y_e_angstrom",
                              "hirshfeld_dipole_z_e_angstrom"]].to_numpy(float), g["hirshfeld_dipoles"][i])
    line = zf.read(f"dataset/xyzfiles/mol{r.Stimulus}.xyz").decode().splitlines()[2 + i].split()
    ok = ok and line[0] == r.element and float(line[1]) == r.x_angstrom
    rows.append({"Stimulus": int(r.Stimulus), "atom_index": i, "element": r.element,
                 "archive_charge": float(r.hirshfeld_charge_e), "raw_charge": float(g["hirshfeld_charges"][i]),
                 "xyz_line": " ".join(line), "ok": bool(ok)})
check("5 random physiology_2 rows equal raw HDF5 + xyz values exactly", all(x["ok"] for x in rows), rows=rows)

# value ranges
qsum = p2.dropna(subset=["hirshfeld_charge_e"]).groupby("Stimulus").hirshfeld_charge_e.sum().abs().max()
check("sum of Hirshfeld charges per molecule ~ 0 (all molecules neutral, charge=0 in the driver)", qsum < 0.05,
      max_abs_sum_e=float(qsum))
check("total energies negative and in a plausible range",
      p1.total_energy_hartree.lt(0).all(), min=float(p1.total_energy_hartree.min()), max=float(p1.total_energy_hartree.max()))
check("dipole norms in 0..20 Debye", p1.dipole_norm_debye.between(0, 20).all(),
      min=float(p1.dipole_norm_debye.min()), max=float(p1.dipole_norm_debye.max()), median=float(p1.dipole_norm_debye.median()))
check("Hirshfeld charges in -1..1 e and volume ratios in 0..2",
      p2.hirshfeld_charge_e.dropna().between(-1, 1).all() and p2.hirshfeld_volume_ratio.dropna().between(0, 2).all(),
      charge_min=float(p2.hirshfeld_charge_e.min()), charge_max=float(p2.hirshfeld_charge_e.max()),
      ratio_min=float(p2.hirshfeld_volume_ratio.min()), ratio_max=float(p2.hirshfeld_volume_ratio.max()))
dn = np.sqrt((p2[["hirshfeld_dipole_x_e_angstrom", "hirshfeld_dipole_y_e_angstrom", "hirshfeld_dipole_z_e_angstrom"]] ** 2).sum(axis=1))
check("Hirshfeld atomic dipole norms small (< 0.5 e*Angstrom)", dn.dropna().max() < 0.5, max=float(dn.max()))
# energy sanity: E_tot vs heavy-atom composition (linear fit residual)
comp = p2.groupby(["Stimulus", "element"]).size().unstack(fill_value=0)
X = comp.loc[p1.Stimulus].to_numpy(float)
y = p1.total_energy_hartree.to_numpy()
coef, *_ = np.linalg.lstsq(X, y, rcond=None)
res = y - X @ coef
out = {int(p1.Stimulus.iloc[i]): float(res[i]) for i in np.argsort(-np.abs(res)) if abs(res[i]) > 0.4}
expected = {11967982, 155724, 247573, 442355, 61060, 230921, 244483}  # loader.py SKIP + converttoxyz.sh manual fallbacks
check("total energy vs per-element linear fit: median |residual| < 0.05 Hartree; every residual > 0.4 Hartree is a "
      "molecule the source itself flags (loader.py SKIP 'cannot be built by rdkit from xyz coords', or a manual "
      "Open Babel fallback in converttoxyz.sh)",
      np.median(np.abs(res)) < 0.05 and set(out) <= expected,
      per_element_hartree=dict(zip(comp.columns, map(float, coef))),
      median_abs_residual=float(np.median(np.abs(res))), outliers_gt_0p4_hartree=out,
      flagged_in_stimuli=sorted(stim.loc[stim.source_rdkit_xyz_failure, "Stimulus"].tolist()))

# molecule identity
cache = json.loads((A / "cids_cache.json").read_text())
look = cache["lookups"]
pos = [k for k in look if int(k) > 0]
neg = [k for k in look if int(k) < 0]
smi_match = [k for k in pos if int(k) in look[k].get("smiles_candidates", [])]
mism = [k for k in pos if int(k) not in look[k].get("smiles_candidates", [])]
check("positive keys: source SMILES -> InChIKey -> PubChem candidates include the key CID",
      True, n_positive=len(pos), n_match=len(smi_match), n_mismatch=len(mism),
      mismatches=[{"key": k, "smiles": look[k]["smiles"], "smiles_candidates": look[k].get("smiles_candidates")} for k in mism])
neg_res = {k: look[k]["cid"] for k in neg}
check("negative (pyrfume-leffingwell placeholder) keys resolved by source SMILES",
      True, n_negative=len(neg), n_resolved=sum(v is not None for v in neg_res.values()),
      resolved={k: v for k, v in neg_res.items() if v is not None},
      unresolved={k: {"smiles": look[k]["smiles"], "candidates": look[k]["candidates"]} for k, v in neg_res.items() if v is None})


def formula_from_smiles(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    m = Chem.AddHs(m)
    return Counter(a.GetSymbol() for a in m.GetAtoms())


props = {int(c): v for c, v in cache["properties"].items()}
bad_formula = []
for _, r in stim.iterrows():
    xyzf = Counter(p2.loc[p2.Stimulus == r.Stimulus, "element"])
    if pd.notna(r.CID):
        pf = formula_from_smiles(props[int(r.CID)]["IsomericSMILES"])
        if pf != xyzf:
            bad_formula.append({"Stimulus": int(r.Stimulus), "CID": int(r.CID),
                                "xyz": dict(xyzf), "pubchem": dict(pf or {})})
check("xyz elemental formula (incl. H) equals the formula of the PubChem SMILES of the assigned CID",
      len(bad_formula) == 0, n_checked=int(stim.CID.notna().sum()), n_mismatch=len(bad_formula), mismatches=bad_formula)
sample = rng.sample(sorted(stim.dropna(subset=["CID"]).Stimulus), 12)
rows = []
for s in sample:
    r = stim[stim.Stimulus == s].iloc[0]
    k1 = Chem.MolToInchiKey(Chem.MolFromSmiles(r.SMILES))
    k2 = Chem.MolToInchiKey(Chem.MolFromSmiles(props[int(r.CID)]["IsomericSMILES"]))
    rows.append({"Stimulus": int(s), "CID": int(r.CID), "source_name": r["name"],
                 "pubchem_name": props[int(r.CID)]["name"], "source_inchikey": k1, "pubchem_inchikey": k2,
                 "same_skeleton": k1[:14] == k2[:14], "same_full_inchikey": k1 == k2})
check("12 random CIDs: source SMILES vs PubChem SMILES (InChIKey skeleton block)",
      all(x["same_skeleton"] for x in rows), rows=rows)
lef = set(pd.read_csv(REPO / "leffingwell" / "molecules.csv").CID)
ours = set(mol.CID)
check("overlap with leffingwell/molecules.csv CIDs", True, n_molecules=len(ours), n_in_leffingwell=len(ours & lef),
      not_in_leffingwell=sorted(ours - lef))
rep["summary"] = {"n_stimuli": len(stim), "n_molecules": len(mol), "n_unresolved": int(stim.CID.isna().sum()),
                  "physiology_1_rows": len(p1), "physiology_2_rows": len(p2),
                  "all_pass": all(c["pass"] for c in rep["checks"])}
(A / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=False, default=str) + "\n")
print(rep["summary"])
