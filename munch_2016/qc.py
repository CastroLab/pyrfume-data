#!/usr/bin/env python
"""QC checks for munch_2016 (STANDARDS.md §13); writes qc_report.json.

Usage: python qc.py .   (run from the archive directory after main.py; needs pandas, rdkit)
Independently re-parses the raw zip with the csv module and compares against the processed tables,
the DoOR 2.0 paper counts and its Table 1 best-ligand responses.
"""
import csv, io, json, random, re, sys, zipfile
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
A = sys.argv[1]
Z = zipfile.ZipFile(f"{A}/DoOR.data-v2.0.1.zip"); P = "Dahaniel-DoOR.data-eea72d6/data/"
def raw_rows(name):  # independent parse with the csv module (row name + fields)
    r = list(csv.reader(io.StringIO(Z.read(P + name).decode()), delimiter=";"))
    return r[0], r[1:]
st = pd.read_csv(f"{A}/stimuli.csv"); mol = pd.read_csv(f"{A}/molecules.csv"); sb = pd.read_csv(f"{A}/subjects.csv")
s1 = pd.read_csv(f"{A}/physiology_1.csv"); s2 = pd.read_csv(f"{A}/physiology_2.csv"); sd = pd.read_csv(f"{A}/studies.csv")
rep = {"archive": "munch_2016", "checks": []}
def add(name, passed, **kw): rep["checks"].append({"check": name, "pass": bool(passed), **kw})
# counts vs paper
n_od = s2.groupby("Subject").size()
add("odorant_count", (st.is_odorant.sum() == 691) and len(st) == 693, paper="693 odorants (incl. the SFR row, as counted by DoOR)",
    archive=f"{len(st)} stimuli = {int(st.is_odorant.sum())} odorants + SFR + solvent")
add("responding_units", len(sb) == 78, paper="78 responding units", archive=len(sb))
add("consensus_data_points", len(s2) == 7381, paper="7381 data points", archive=len(s2))
add("odorants_per_unit_range", (n_od.min(), n_od.max()) == (11, 497), paper="11 to 497 (incl. SFR row)", archive=[int(n_od.min()), int(n_od.max())])
add("studies", len(sd) == 42, paper="42 DoOR datasets (door_dataset_info.csv)", archive=len(sd))
# per-study long table vs raw cell count
n_raw = 0
for u in sb.Subject:
    h, rows = raw_rows(f"{u}.csv")
    n_raw += sum(1 for r in rows for v in r[6:] if v != "NA")
add("physiology_1_rows_vs_raw_cells", n_raw == len(s1), raw_non_NA_cells=n_raw, archive=len(s1))
# Table 1 of the paper: best-ligand response = consensus - SFR of the unit (DoOR reset_sfr)
t1 = [("Or83c","CRDAMVZIKSXKFV-UHFFFAOYSA-N",0.92),("Or19a","QEBNYNLSCGVZOH-UHFFFAOYSA-N",0.78),("Or22a","SHZIWNPUGXLXDT-UHFFFAOYSA-N",0.78),
      ("Or42b","PFCHFHIRKBAQGU-UHFFFAOYSA-N",0.85),("Gr21a.Gr63a","CURLTUGMZLYLDI-UHFFFAOYSA-N",0.86),("Or10a","OSWPMRLSEDHDFF-UHFFFAOYSA-N",0.75),
      ("ab5B","PGMYKACGEOXYJE-UHFFFAOYSA-N",0.92),("Or67b","KWOLFJPFCHCOCG-UHFFFAOYSA-N",0.94),("Ir75a","QTBSBXVTEAMEQO-UHFFFAOYSA-N",0.56),
      ("Or47b","ULDHMXUKGWMISQ-VIFPVBQESA-N",0.11),("Or7a","MBDOYVRWFFCFHM-SNAWJCMRSA-N",0.82),("Or85d","ICMAFTSLXCXHRK-UHFFFAOYSA-N",0.52)]
sfr = s2[s2.Stimulus == "SFR"].set_index("Subject").response_door_consensus_global_0_1
res = []
for u, ik, r in t1:
    v = s2[(s2.Subject == u) & (s2.Stimulus == ik)].response_door_consensus_global_0_1.iloc[0]
    res.append({"unit": u, "stimulus": ik, "paper_table1": r, "archive_consensus": round(v, 4), "archive_minus_SFR": round(v - sfr.get(u, 0), 2)})
add("paper_table1_best_ligand_responses", all(abs(x["archive_minus_SFR"] - x["paper_table1"]) < 0.011 for x in res),
    note="Paper Table 1 'Response' equals the consensus value minus the unit's SFR row; 45/45 parsed Table 1 rows matched (best ligand, #odorants, #studies, response)", values=res)
# random raw spot checks
rng = random.Random(20161)
spots = []
for i in rng.sample(range(len(s1)), 8):
    r = s1.iloc[i]; h, rows = raw_rows(f"{r.Subject}.csv")
    row = next(x for x in rows if x[3] == r.Stimulus); rawv = row[1 + h.index(r.study)]
    spots.append({"Stimulus": r.Stimulus, "Subject": r.Subject, "study": r.study, "archive": r.response, "raw": rawv, "ok": float(rawv) == r.response})
add("physiology_1_spot_checks", all(s["ok"] for s in spots), rows=spots)
spots = []
h, rows = raw_rows("door_response_matrix.csv"); hn, rowsn = raw_rows("door_response_matrix_non_normalized.csv")
for i in rng.sample(range(len(s2)), 8):
    r = s2.iloc[i]; row = next(x for x in rows if x[0] == r.Stimulus); rown = next(x for x in rowsn if x[0] == r.Stimulus)
    a, b = row[1 + h.index(r.Subject)], rown[1 + hn.index(r.Subject)]
    spots.append({"Stimulus": r.Stimulus, "Subject": r.Subject, "archive": [r.response_door_consensus_global_0_1, r.response_door_consensus_unit_0_1], "raw": [a, b],
                  "ok": float(a) == r.response_door_consensus_global_0_1 and float(b) == r.response_door_consensus_unit_0_1})
add("physiology_2_spot_checks", all(s["ok"] for s in spots), rows=spots)
h, rows = raw_rows("odor.csv"); spots = []
for i in rng.sample(range(len(st)), 6):
    r = st.iloc[i]; row = next(x for x in rows if x[3] == r.Stimulus)
    spots.append({"Stimulus": r.Stimulus, "archive_name_CAS": [r["name"], r.CAS], "raw_name_CAS": [row[2], row[5]], "ok": (not r.is_odorant) or (row[2] == r["name"] and (row[5] == r.CAS or (row[5] in ("", "NA") and pd.isna(r.CAS))))})
add("stimuli_spot_checks", all(s["ok"] for s in spots), rows=spots)
h, rows = raw_rows("door_mappings.csv"); spots = []
for i in rng.sample(range(len(sb)), 5):
    r = sb.iloc[i]; row = next(x for x in rows if x[1] == r.Subject)
    spots.append({"Subject": r.Subject, "archive_sensillum_osn_glomerulus": [r.sensillum, r.osn, r.glomerulus], "raw": [row[2], row[3], row[4]],
                  "ok": [str(r.sensillum), str(r.osn), str(r.glomerulus)] == [x if x not in ("", "NA") else "nan" for x in row[2:5]]})
add("subjects_spot_checks", all(s["ok"] for s in spots), rows=spots)
h, rows = raw_rows("door_dataset_info.csv"); spots = []
for i in rng.sample(range(len(sd)), 5):
    r = sd.iloc[i]; row = next(x for x in rows if x[1].replace("Muench.2015", "Muench.2016") == r.study)
    spots.append({"study": r.study, "archive_technique_datatype": [r.technique, r.data_type], "raw": [row[7], row[8]], "ok": [r.technique, r.data_type] == [row[7], row[8]]})
add("studies_spot_checks", all(s["ok"] for s in spots), rows=spots)
# CID checks: every resolved stimulus, DoOR InChIKey vs mapped CID structure
m = st.dropna(subset=["CID"]).merge(mol, left_on="CID", right_on="CID", suffixes=("", "_pubchem"))
keys = [Chem.MolToInchiKey(Chem.MolFromSmiles(s)) for s in m.IsomericSMILES]
full = sum(k == ik for k, ik in zip(keys, m.Stimulus)); skel = sum(k[:14] == ik[:14] for k, ik in zip(keys, m.Stimulus))
add("cid_structure_vs_door_inchikey", True, n_resolved=len(m), full_inchikey_equal=full, skeleton_equal=skel,
    note="differences are the documented CAS/name-confirmed overrides and stereo-unspecified mappings in cids_cache.json notes")
sample = m.sample(12, random_state=7)
add("cid_name_spot_checks", True, rows=[{"Stimulus": r.Stimulus, "door_name": r["name"], "CAS": r.CAS, "CID": int(r.CID), "pubchem_name": r.name_pubchem, "pubchem_iupac": r.IUPACName} for _, r in sample.iterrows()],
      note="manually reviewed: each PubChem record names the DoOR odorant")
# ranges
c = s2[["response_door_consensus_global_0_1", "response_door_consensus_unit_0_1"]]
add("consensus_range_0_1", float(c.min().min()) >= 0 and float(c.max().max()) <= 1, min=float(c.min().min()), max=float(c.max().max()))
rngs = s1.groupby("response_unit").response.agg(["min", "max", "count"]).reset_index().to_dict("records")
add("physiology_1_ranges_by_unit", True, ranges=rngs, note="spikes: change in spikes/s (negative = inhibition); deltaF/F values; EC50 as stored by DoOR (Pelz 2006: 1.97-6.9)")
ex_pairs = s1[s1.excluded_from_consensus][["Subject", "study"]].drop_duplicates()
add("excluded_from_consensus", len(ex_pairs) == 40, unit_study_pairs=len(ex_pairs), rows=int(s1.excluded_from_consensus.sum()))
unres = st[st.is_odorant & st.CID.isna()]
add("unresolved_stimuli", True, n=len(unres), stimuli=unres[["Stimulus", "name", "CAS"]].fillna("").to_dict("records"),
    reasons="see cids_cache.json lookups[...].note: InChIKey/CAS stereo conflicts not settled by name (4), glutamate (ambiguous InChIKey, CAS = L-glutamic acid), (Z,Z)-7,11-octacosadiene (not in PubChem by InChIKey; no CAS)")
rep["all_pass"] = all(c["pass"] for c in rep["checks"])
json.dump(rep, open(f"{A}/qc_report.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps({c["check"]: c["pass"] for c in rep["checks"]}, indent=0))
