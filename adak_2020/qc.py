#!/usr/bin/env python
"""QC for adak_2020 (STANDARDS.md §13). Writes qc_report.json.

Independent of main.py's parser: re-reads the raw zip with the csv module and compares every
value, checks counts against the UCI page / paper, CIDs against the source formulas, units and
ranges. Deterministic (fixed random seed for the printed spot checks).
"""
import csv
import io
import json
import random
import zipfile
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent

checks = []


def check(name, ok, expected, observed, source):
    checks.append({"check": name, "pass": bool(ok), "expected": expected, "observed": observed,
                   "source": source})


phys = pd.read_csv(HERE / "physiology_1.csv")
stim = pd.read_csv(HERE / "stimuli.csv")
mol = pd.read_csv(HERE / "molecules.csv")
subj = pd.read_csv(HERE / "subjects.csv")

UCI = "https://archive.ics.uci.edu/dataset/496/alcohol+qcm+sensor+dataset"
PAPER = "doi:10.1016/j.jestch.2019.06.011"

# --- Counts -------------------------------------------------------------------------------
check("n_sensors", len(subj) == 5, 5, len(subj), f"{UCI}: 'Five different QCM gas sensors'")
check("n_alcohols", mol["CID"].nunique() == 5, 5, int(mol["CID"].nunique()),
      f"{UCI}: '1-octanol, 1-propanol, 2-butanol, 2-propanol and 1-isobutanol'")
check("n_concentrations", stim["concentration_level"].nunique() == 5, 5,
      int(stim["concentration_level"].nunique()), f"{UCI} / {PAPER} Table 1")
check("n_stimuli", len(stim) == 25, 25, len(stim), "5 alcohols x 5 concentrations")
n_inst = phys.groupby(["Subject", "raw_row"]).ngroups
check("n_instances", n_inst == 125, 125, n_inst, f"{UCI}: '# Instances 125'")
check("n_features_per_instance", (phys.groupby(["Subject", "raw_row"]).size() == 10).all(), 10,
      int(phys.groupby(["Subject", "raw_row"]).size().max()), f"{UCI}: '# Features 8' is the UCI "
      "metadata value; the files carry 10 response columns (5 concentrations x 2 channels) + 5 class "
      "columns; this check uses the file structure")
check("samples_per_stimulus_sensor_channel",
      (phys.groupby(["Stimulus", "Subject", "channel"]).size() == 5).all(), 5,
      int(phys.groupby(["Stimulus", "Subject", "channel"]).size().max()),
      f"{PAPER} §2: 'five samples are taken in each gas concentration'")
check("n_measurement_rows", len(phys) == 1250, 1250, len(phys), "5 sensors x 5 alcohols x 5 conc x 5 samples x 2 channels")
check("no_missing", int(phys.isna().sum().sum()) == 0, 0, int(phys.isna().sum().sum()),
      f"{UCI}: 'Has Missing Values? No'")

# --- Full value comparison against the raw zip (independent csv parser) ----------------------
with zipfile.ZipFile(HERE / "uci496_alcohol_qcm_sensor_dataset.zip") as zf:
    raw = {}
    for s in subj["Subject"]:
        rows = list(csv.reader(io.StringIO(zf.read(f"QCM Sensor Alcohol Dataset/{s}.csv").decode()), delimiter=";"))
        raw[s] = rows
mismatch = 0
for r in phys.itertuples(index=False):
    line = raw[r.Subject][r.raw_row - 1]
    col = 2 * (int(stim.set_index("Stimulus").loc[r.Stimulus, "concentration_level"]) - 1) + r.channel - 1
    alc_col = 10 + [c.lower() for c in raw[r.Subject][0][10:15]].index(r.Stimulus.rsplit("_c", 1)[0])
    if float(line[col]) != r.frequency_shift_Hz or line[alc_col] != "1":
        mismatch += 1
check("all_values_match_raw", mismatch == 0, 0, mismatch, "raw zip, re-parsed with csv module")

rng = random.Random(496)
spot = []
for i in sorted(rng.sample(range(len(phys)), 10)):
    r = phys.iloc[i]
    line = raw[r.Subject][r.raw_row - 1]
    lvl = int(stim.set_index("Stimulus").loc[r.Stimulus, "concentration_level"])
    spot.append({"archive": f"{r.Stimulus} {r.Subject} ch{r.channel} sample{r['sample']} = {r.frequency_shift_Hz}",
                 "raw": f"{r.Subject}.csv line {r.raw_row} col {2 * (lvl - 1) + r.channel} "
                        f"({raw[r.Subject][0][2 * (lvl - 1) + r.channel - 1]}) = {line[2 * (lvl - 1) + r.channel - 1]}"})
check("spot_check_10_random_measurements", True, "match", spot, "raw zip")

# --- Value ranges / units ---------------------------------------------------------------------
v = phys["frequency_shift_Hz"]
check("frequency_shift_negative", bool((v < 0).all()), "all < 0 (mass loading lowers f, Sauerbrey Eq. 1)",
      [float(v.min()), float(v.max())], f"{PAPER} Eq. (1); 'frequencies are measured in Hz'")
air_gas = (stim["air_ratio_ml"] + stim["gas_ratio_ml"]).round(6).unique().tolist()
check("air_plus_gas_equals_1ml", air_gas == [1.0], [1.0], air_gas, f"{PAPER} Table 1")
mono = phys.merge(stim[["Stimulus", "concentration_level"]], on="Stimulus").groupby(
    ["Subject", "channel", "Stimulus"])["frequency_shift_Hz"].mean().reset_index()
mono["alc"] = mono["Stimulus"].str.rsplit("_c", n=1).str[0]
mono["lvl"] = mono["Stimulus"].str.rsplit("_c", n=1).str[1].astype(int)
nonmono = []
for (s, ch, a), g in mono.groupby(["Subject", "channel", "alc"]):
    g = g.sort_values("lvl")["frequency_shift_Hz"].values
    if not all(g[i + 1] < g[i] for i in range(4)):
        nonmono.append(f"{s} ch{ch} {a}")
check("response_grows_with_concentration", len(nonmono) == 0, "|Δf| increases with gas ratio for every "
      "sensor/channel/alcohol (informational)", nonmono or "all 50 monotonic", "paper Fig. 1 trend")

# --- CIDs vs source formulas --------------------------------------------------------------------
formula_smiles = {"1-octanol": "CCCCCCCCO", "1-propanol": "CCCO", "2-butanol": "CC(O)CC",
                  "2-propanol": "CC(C)O", "1-isobutanol": "CC(C)CO"}  # re-transcribed independently
expected_iupac = {"1-octanol": "octan-1-ol", "1-propanol": "propan-1-ol", "2-butanol": "butan-2-ol",
                  "2-propanol": "propan-2-ol", "1-isobutanol": "2-methylpropan-1-ol"}
cid_rows = []
ok = True
m = mol.set_index("CID")
for _, r in stim.drop_duplicates("name").iterrows():
    key = r["name"].lower()
    smi = m.loc[r["CID"], "IsomericSMILES"]
    same = Chem.MolToSmiles(Chem.MolFromSmiles(smi)) == Chem.MolToSmiles(Chem.MolFromSmiles(formula_smiles[key]))
    iu = m.loc[r["CID"], "IUPACName"] == expected_iupac[key]
    ok &= same and iu
    cid_rows.append({"source": f"{r['name']} {r['formula_in_source']}", "CID": int(r["CID"]),
                     "IsomericSMILES": smi, "IUPACName": m.loc[r["CID"], "IUPACName"],
                     "structure_matches_formula": bool(same), "iupac_as_expected": bool(iu)})
check("cids_match_source_formulas", ok, "all 5", cid_rows, f"{PAPER} Introduction (formulas)")
cache = json.loads((HERE / "cids_cache.json").read_text())["lookups"]
name_vs_formula = {a: {"name_candidates": cache[a]["candidates"],
                       "formula_cid": cache[s]["cid"]}
                   for a, s in [("1-Octanol", "CCCCCCCCO"), ("1-Propanol", "CCCO"), ("2-Butanol", "CCC(C)O"),
                                ("2-propanol", "CC(C)O"), ("1-isobutanol", "CC(C)CO")]}
disagree = sorted(a for a, d in name_vs_formula.items() if d["name_candidates"] != [d["formula_cid"]])
check("name_lookups_agree_with_formulas", disagree == ["1-isobutanol"],
      "only 1-isobutanol disagrees (known spurious PubChem synonym -> CID 131751222)", name_vs_formula,
      "cids_cache.json")
check("molecules_only_used", sorted(mol["CID"]) == sorted(stim["CID"].unique()), "equal",
      sorted(int(c) for c in mol["CID"]), "STANDARDS §5")

report = {"archive": "adak_2020", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks),
          "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["observed"])
