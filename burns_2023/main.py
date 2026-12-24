#!/usr/bin/env python
"""Processing workflow for burns_2023 (QuantumScents, Burns & Rogers 2023, J Chem Inf Model).

Regenerates every [processed] file in manifest.toml from the remote raw file quantumscents.zip
(Zenodo 10.5281/zenodo.8239854, 825,678,076 bytes). The zip is too large to commit (most of it is
trained chemprop models), so it is downloaded once into a cache outside the archive
(env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/burns_2023/), its sha256 is verified, and
the members below are read straight from the zip (no extraction to disk). Each member used is
also checked against a member-level sha256 (MEMBER_SHA256, XYZ_AGGREGATE_SHA256).

Members used:
- dataset/quantumscents_womultipoles.hdf5: one HDF5 group per molecule key with total_energy,
  dipole_moment, atom_coords, hirshfeld_charges, hirshfeld_dipoles, hirshfeld_ratios. It is
  byte-identical to dataset/quantumscents_womultipoles.hdf5.bak and to the decompressed
  dataset/quantumscents.h5.xz (checked in qc_report.json), so only this one is read.
- dataset/xyzfiles/mol<key>.xyz (3522 files): the Open Babel input geometries in Angstrom; they
  carry the element symbols (the HDF5 file does not) in the same atom order as the HDF5 arrays.
- dataset/leffingwell/stimuli.csv: a byte-identical copy of pyrfume-data leffingwell/stimuli.csv,
  read only for each key's source SMILES, name and CAS. The bundled Leffingwell odor labels
  (behavior.csv) are NOT used or redistributed here; they are already in leffingwell/.

Units (from the source calculation driver dataset/main.py, PySCF RKS PBE0/aug-cc-pVDZ):
total_energy = mf.e_tot (Hartree); dipole_moment = mf.dip_moment() (PySCF default unit Debye);
hirshfeld_charges = charge_eff (e); hirshfeld_dipoles = dipole_eff (atomic units, e*Bohr) times
0.529177 (so e*Angstrom); hirshfeld_ratios = V_eff / V_free (dimensionless); atom_coords in Bohr
(equal to the xyz Angstrom coordinates / 0.529177; verified in qc_report.json, so the committed
per-atom table gives the xyz Angstrom values).

Deterministic; runs offline given the cached zip and cids_cache.json (no PubChem access here).
Requires h5py (allowed for HDF5 sources by STANDARDS §10).
"""
import csv
import hashlib
import io
import json
import os
import urllib.request
import zipfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_NAME = "quantumscents.zip"
RAW_URL = "https://zenodo.org/records/8239854/files/quantumscents.zip?download=1"
RAW_SHA256 = "49b92432c95aa14bbfbff7cbf36a787f29032b0b3fd7b672d707966944f8a2c7"
RAW_SIZE = 825678076
RAW_DIR = Path(os.environ.get("PYRFUME_RAW_CACHE",
                              Path.home() / ".cache" / "pyrfume-data" / "burns_2023"))

H5_MEMBER = "dataset/quantumscents_womultipoles.hdf5"
LEFF_MEMBER = "dataset/leffingwell/stimuli.csv"
XYZ_PREFIX = "dataset/xyzfiles/"
MEMBER_SHA256 = {
    H5_MEMBER: "0413e5ed67eee4811f5bc486a244c393f9e43e0054f8ac5ff96f5fb11bc60403",
    LEFF_MEMBER: "ff4be9ba6a66523bc5a165ded09eee125ccb79d4988090d682b323d9331a44c8",
}
# sha256 over the lines "<member name>\t<member sha256>\n" of all 3522 xyz members, sorted by name.
XYZ_AGGREGATE_SHA256 = "f167cf3356d93d8545944b988bfc0904230d94cd829629403c905c1a79d2ffc2"

# Source documentation (README.md, dataset/loader.py): these two molecules did not converge in
# the QM calculation; their HDF5 groups are empty. They are kept as stimuli (geometry only).
NOT_CONVERGED = {"65575", "3085845"}
# Source dataset/loader.py SKIP list, reason given there: "cannot be built by rdkit from xyz coords".
# Their QM values are kept; stimuli.csv flags them (their total energies are also outliers
# against elemental composition, see qc_report.json, consistent with distorted input geometries).
SOURCE_LOADER_SKIP = {"11967982", "155724", "247573", "442355", "61060"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def open_raw_zip():
    """Download quantumscents.zip into RAW_DIR if absent, verify size and sha256, open it."""
    path = RAW_DIR / RAW_NAME
    if not path.exists():
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        print(f"downloading {RAW_URL} -> {path} ({RAW_SIZE / 1e6:.0f} MB)")
        urllib.request.urlretrieve(RAW_URL, tmp)
        tmp.rename(path)
    if path.stat().st_size != RAW_SIZE or sha256_file(path) != RAW_SHA256:
        raise SystemExit(f"{path}: size/sha256 mismatch; delete it and re-run")
    return zipfile.ZipFile(path)


def read_member(zf, name):
    data = zf.read(name)
    want = MEMBER_SHA256.get(name)
    if want and hashlib.sha256(data).hexdigest() != want:
        raise SystemExit(f"member {name}: sha256 mismatch")
    return data


def open_h5(zf):
    return h5py.File(io.BytesIO(read_member(zf, H5_MEMBER)), "r")


def read_keys(zf):
    """Molecule keys (HDF5 group names), sorted numerically."""
    with open_h5(zf) as f:
        return sorted(f.keys(), key=int)


def read_xyz(zf, keys):
    """key -> list of (element, x, y, z) strings; checks the aggregate member hash and titles."""
    names = sorted(n for n in zf.namelist() if n.startswith(XYZ_PREFIX) and n.endswith(".xyz"))
    agg = hashlib.sha256()
    out = {}
    for n in names:
        data = zf.read(n)
        agg.update(f"{n}\t{hashlib.sha256(data).hexdigest()}\n".encode())
        lines = data.decode("ascii").splitlines()
        key = n[len(XYZ_PREFIX) + 3:-4]  # mol<key>.xyz
        natoms = int(lines[0])
        if lines[1].strip() != f"cid={key}":
            raise SystemExit(f"{n}: title {lines[1]!r} does not match file name")
        out[key] = [tuple(line.split()[:4]) for line in lines[2:2 + natoms]]
        if len(out[key]) != natoms:
            raise SystemExit(f"{n}: expected {natoms} atoms")
    if agg.hexdigest() != XYZ_AGGREGATE_SHA256:
        raise SystemExit("xyz members: aggregate sha256 mismatch")
    if sorted(out, key=int) != keys:
        raise SystemExit("xyz file keys differ from HDF5 keys")
    return out


def read_leffingwell_ids(zf):
    """key -> (SMILES, name, CAS) from the bundled copy of pyrfume leffingwell/stimuli.csv."""
    text = read_member(zf, LEFF_MEMBER).decode("utf-8")
    return {r["Stimulus"]: (r["IsomericSMILES"].strip(), r["name"].strip(), (r["cas"] or "").strip())
            for r in csv.DictReader(io.StringIO(text))}


def main():
    cache = json.loads(CACHE.read_text())
    lookups, props = cache["lookups"], cache["properties"]
    zf = open_raw_zip()
    keys = read_keys(zf)
    xyz = read_xyz(zf, keys)
    leff = read_leffingwell_ids(zf)

    # molecules.csv: every resolved CID (each key is one stimulus molecule)
    cids = sorted({lookups[k]["cid"] for k in keys if lookups[k]["cid"] is not None})
    mol = pd.DataFrame([props[str(c)] for c in cids],
                       columns=["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"])
    mol.set_index("CID").to_csv(HERE / "molecules.csv", **CSV_KW)

    mol_rows, atom_rows, stim_rows = [], [], []
    with open_h5(zf) as f:
        for k in keys:
            g = f[k]
            atoms = xyz[k]
            converged = len(g.keys()) > 0
            if converged != (k not in NOT_CONVERGED):
                raise SystemExit(f"{k}: unexpected convergence state")
            smi, name, cas = leff[k]
            stim_rows.append({
                "Stimulus": int(k), "CID": lookups[k]["cid"], "name": name, "CAS": cas,
                "SMILES": smi, "n_atoms": len(atoms),
                "n_heavy_atoms": sum(a[0] != "H" for a in atoms),
                "qm_converged": converged,
                "source_rdkit_xyz_failure": k in SOURCE_LOADER_SKIP,
            })
            if converged:
                n = len(atoms)
                for ds, shape in (("atom_coords", (n, 3)), ("hirshfeld_charges", (n,)),
                                  ("hirshfeld_dipoles", (n, 3)), ("hirshfeld_ratios", (n,))):
                    if g[ds].shape != shape:
                        raise SystemExit(f"{k}/{ds}: shape {g[ds].shape} != {shape}")
                dip = g["dipole_moment"][()]
                mol_rows.append({
                    "Stimulus": int(k),
                    "total_energy_hartree": float(g["total_energy"][()]),
                    "dipole_x_debye": float(dip[0]), "dipole_y_debye": float(dip[1]),
                    "dipole_z_debye": float(dip[2]),
                    # derived here: Euclidean norm of the dipole vector
                    "dipole_norm_debye": float(np.sqrt(np.sum(np.square(dip)))),
                })
                q = g["hirshfeld_charges"][()]
                d = g["hirshfeld_dipoles"][()]
                r = g["hirshfeld_ratios"][()]
            for i, (el, x, y, z) in enumerate(atoms):
                row = {"Stimulus": int(k), "atom_index": i, "element": el,
                       "x_angstrom": x, "y_angstrom": y, "z_angstrom": z}
                if converged:
                    row.update(hirshfeld_charge_e=float(q[i]),
                               hirshfeld_dipole_x_e_angstrom=float(d[i, 0]),
                               hirshfeld_dipole_y_e_angstrom=float(d[i, 1]),
                               hirshfeld_dipole_z_e_angstrom=float(d[i, 2]),
                               hirshfeld_volume_ratio=float(r[i]))
                atom_rows.append(row)

    stim = pd.DataFrame(stim_rows).set_index("Stimulus")
    stim["CID"] = stim["CID"].astype("Int64")
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    pd.DataFrame(mol_rows).set_index("Stimulus").to_csv(HERE / "physiology_1.csv", **CSV_KW)
    atom_cols = ["Stimulus", "atom_index", "element", "x_angstrom", "y_angstrom", "z_angstrom",
                 "hirshfeld_charge_e", "hirshfeld_dipole_x_e_angstrom",
                 "hirshfeld_dipole_y_e_angstrom", "hirshfeld_dipole_z_e_angstrom",
                 "hirshfeld_volume_ratio"]
    pd.DataFrame(atom_rows, columns=atom_cols).set_index("Stimulus").to_csv(
        HERE / "physiology_2.csv", **CSV_KW)
    print(f"{len(stim)} stimuli, {len(mol)} molecules, {len(mol_rows)} molecule rows, "
          f"{len(atom_rows)} atom rows")


if __name__ == "__main__":
    main()
