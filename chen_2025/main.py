#!/usr/bin/env python
"""Processing workflow for chen_2025 (MORE-Q-G1: quantum-mechanical properties of 102 BOV molecules).

Regenerates every [processed] file in manifest.toml from MORE_Q_G1.hdf5 (Zenodo 13741197) and
cids_cache.json. Deterministic and offline (no network, no RDKit): molecule identities were rebuilt
from the xyz geometries once by build_cids_cache.py and frozen in cids_cache.json. See STANDARDS.md §10.

Only the 'OM' group of MORE_Q_G1.hdf5 (102 body-odour-volatilome molecules) is processed. The 'REC'
group (18 synthetic mucin-derived glycan receptors) and MORE-Q-G2/G3 (receptor dimers / graphene
complexes) are not odorant data and are not tabulated (see manifest extra).

Units are those of Table 2 of Chen et al. 2025 (Sci Data 12:324): energies eV; C6 Eh*a0^6; scalar and
rotational-frame dipoles D (dipole vectors e*a0 and isotropic quadrupole e*a0^2: see corrections below);
rotational constants MHz; nuclear/electronic quadrupole e*a0^2; total/isotropic quadrupole Buckingham;
polarisability a0^3; radius of gyration Angstrom; inertia amu*Angstrom^2; charges e; forces eV/Angstrom.
Tensor component order XX YY ZZ XY XZ YZ and vector order X Y Z (SI section 4.2).
Values are written exactly as stored in the HDF5 (float64, shortest round-trip repr, no rounding).
"""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
H5 = HERE / "MORE_Q_G1.hdf5"
H5_SHA256 = "b2a4ec9320ea24a160eac9fd5d73039a40cbdf98a9fd5fe12b8c787bcbb06975"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

ELEMENTS = {1: "H", 6: "C", 7: "N", 8: "O", 16: "S"}  # the only elements present (paper: H, C, N, O, S)

# HDF5 scalar key -> column name (unit in name), Table 2 of the paper.
SCALARS = [
    ("ePBE+D3", "e_total_pbe_d3_eV"),
    ("eNUC", "e_nuclear_repulsion_eV"),
    ("eELE", "e_electronic_eV"),
    ("e1E", "e_one_electron_eV"),
    ("e2E", "e_two_electron_eV"),
    ("ePE", "e_virial_potential_eV"),
    ("eKE", "e_virial_kinetic_eV"),
    ("eX", "e_exchange_eV"),
    ("eC", "e_correlation_eV"),
    ("eXC", "e_exchange_correlation_eV"),
    ("eD3", "e_d3_dispersion_eV"),
    ("eE6", "e_d3_e6_eV"),
    ("eE8", "e_d3_e8_eV"),
    ("eH", "e_homo_eV"),
    ("eL", "e_lumo_eV"),
    ("HLgap", "homo_lumo_gap_eV"),
    ("eAT", "e_atomisation_eV"),
    ("mC6", "c6_isotropic_Eh_bohr6"),
    ("DIP", "dipole_total_D"),
    # Table 2 gives Buckingham, but the stored value equals mean(diag(NQP+EQP)) to 7e-6 for all 102
    # molecules, i.e. it is in e*a0^2 (TQP = 1.34503*(NQP+EQP) is the Buckingham one). Unit corrected.
    ("mQP", "quadrupole_isotropic_e_bohr2"),
    ("mPOL", "polarizability_isotropic_bohr3"),
    ("RG", "radius_of_gyration_A"),
]
VEC = ["x", "y", "z"]
TENSOR = ["xx", "yy", "zz", "xy", "xz", "yz"]
# HDF5 vector/tensor key -> (column prefix, unit suffix, component labels)
COMPONENTS = [
    # Table 2 gives Debye for vEDIP/vNDIP/vDIP, but |vDIP| * 2.541746 = DIP (Debye) to within 0.02% for
    # all 102 molecules, so these three vectors are in atomic units e*a0 (as ORCA prints them). Unit corrected.
    # vRSDIP is in Debye as stated (|vRSDIP| = DIP to within 0.004%).
    ("vEDIP", "dipole_electronic", "e_bohr", VEC),
    ("vNDIP", "dipole_nuclear", "e_bohr", VEC),
    ("vDIP", "dipole_total", "e_bohr", VEC),
    ("vRS", "rotational_constant", "MHz", VEC),
    ("vRSDIP", "rotational_dipole", "D", VEC),
    ("NQP", "quadrupole_nuclear", "e_bohr2", TENSOR),
    ("EQP", "quadrupole_electronic", "e_bohr2", TENSOR),
    ("TQP", "quadrupole_total", "buckingham", TENSOR),
    ("mTPOL", "polarizability", "bohr3", TENSOR),
    ("IM", "inertia", "amu_A2", TENSOR),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def om_index(key):
    """'01_om' -> 1 (the BOV molecule number used in Fig. S1 of the paper's SI)."""
    return int(key.split("_")[0])


def main():
    assert sha256(H5) == H5_SHA256, "MORE_Q_G1.hdf5 does not match the Zenodo file"
    cache = json.loads(CACHE.read_text())
    derived, assign, props = cache["derived_identifiers"], cache["assignments"], cache["properties"]

    mol_rows, atom_rows, orb_rows, stim_rows = [], [], [], []
    with h5py.File(H5, "r") as f:
        oms = sorted(f["OM"], key=om_index)
        for om in oms:
            g = f["OM"][om]
            z = g["atNUM"][()]
            n = len(z)
            row = {"Stimulus": om, "n_atoms": n}
            for key, col in SCALARS:
                row[col] = float(g[key][()])
            for key, prefix, unit, labels in COMPONENTS:
                v = g[key][()]
                assert v.shape == (len(labels),), (om, key, v.shape)
                for lab, x in zip(labels, v):
                    row[f"{prefix}_{lab}_{unit}"] = float(x)
            row["n_orbital_energies"] = int(g["eORB"].shape[0])
            mol_rows.append(row)

            xyz, F = g["atXYZ"][()], g["vF"][()]
            q = {k: g[k][()] for k in ("muCHG", "loCHG", "maCHG")}
            assert xyz.shape == (n, 3) and F.shape == (n, 3) and all(a.shape == (n,) for a in q.values())
            for i in range(n):
                atom_rows.append({
                    "Stimulus": om, "atom": i + 1, "atomic_number": int(z[i]), "element": ELEMENTS[int(z[i])],
                    "x_A": float(xyz[i, 0]), "y_A": float(xyz[i, 1]), "z_A": float(xyz[i, 2]),
                    "charge_mulliken_e": float(q["muCHG"][i]), "charge_loewdin_e": float(q["loCHG"][i]),
                    "charge_mayer_e": float(q["maCHG"][i]),
                    "force_x_eV_per_A": float(F[i, 0]), "force_y_eV_per_A": float(F[i, 1]),
                    "force_z_eV_per_A": float(F[i, 2]),
                })

            eorb = g["eORB"][()]
            e_homo = float(g["eH"][()])
            for j, e in enumerate(eorb):
                # occupied = at or below the HOMO energy given by the source (eH); the window of
                # orbitals stored in eORB is the source's choice and is not defined in the paper.
                orb_rows.append({"Stimulus": om, "orbital": j + 1, "orbital_energy_eV": float(e),
                                 "occupied": bool(float(e) <= e_homo)})

            d, a = derived[om], assign[om]
            stim_rows.append({
                "Stimulus": om, "CID": a["cid"],
                "name": props[str(a["cid"])]["name"] if a["cid"] is not None else None,
                "bov_index": om_index(om), "formula": d["formula"], "n_atoms": n,
                "smiles_from_xyz": d["smiles_3d"], "inchikey_from_xyz": d["inchikey_3d"],
                "inchikey_nostereo_from_xyz": d["inchikey_nostereo"], "cid_rule": a["rule"],
            })

    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    phys1 = pd.DataFrame(mol_rows).set_index("Stimulus")
    phys2 = pd.DataFrame(atom_rows).set_index("Stimulus")
    phys3 = pd.DataFrame(orb_rows).set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    phys1.to_csv(HERE / "physiology_1.csv", **CSV_KW)
    phys2.to_csv(HERE / "physiology_2.csv", **CSV_KW)
    phys3.to_csv(HERE / "physiology_3.csv", **CSV_KW)


if __name__ == "__main__":
    main()
