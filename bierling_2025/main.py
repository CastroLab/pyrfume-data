#!/usr/bin/env python
"""Processing workflow for bierling_2025.

Bierling et al. (2025) Sci Data 12:347, "A dataset of laymen olfactory perception for 74
mono-molecular odors"; data: Zenodo record 15657278 (version 3 of concept 11472537).

Regenerates every [processed] file in manifest.toml from the committed [raw] xlsx files.
Deterministic; runs offline (CIDs come from cids_cache.json, see build_cids_cache.py).
See STANDARDS.md §10.
"""
import ast
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_SHA256 = {
    "data.xlsx": "d0cc26661065d40d11301f707b3e9f778e1ffc1c6c6e75bd0ef7bb0eb4dd9167",
    "odors.xlsx": "605d00d0375ecd8284b1258db25745e600e1c2fbd185730d6ac42fcf4917ea33",
    "intensity_piloting.xlsx": "cc20c73e31dc8c661110b252f01ffb9c5948143aca188e9ce4022ad6754ee88d",
    "free_descriptions_translated.xlsx": "88527dbeb9dd9972ad4e3de6aab553bc27fd9d8c893f621ebdc58b680b3c9e49",
    "variables-dictionary.xlsx": "c921d8cfad6874bfc139f245ee2995d36dca3cd6322506717950217d63afc20b",
}

VAS = ["pleasant", "intensive", "familiar", "warm", "cold", "irritating", "edible", "disgusting"]
LABELS = ["sweet", "sour", "fruit", "spices", "bakery", "garlic", "fish", "burnt", "decayed",
          "grass", "wood", "chemical", "flower", "musky", "sweaty", "ammonia/urinous"]
# Columns that are constant per participant (checked below) vs. per measurement occasion.
SUBJECT_COLS = ["inclusion", "excl_reason", "study", "odor_set", "radom_group", "days_storage",
                "days_diff", "age", "sex", "school", "profession", "covid19", "smoking",
                "thr", "discr", "ident", "tdi"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_raw():
    for f, digest in RAW_SHA256.items():
        got = sha256(HERE / f)
        if got != digest:
            raise SystemExit(f"{f}: sha256 {got} != expected {digest}")


def norm_text(s):
    """Trim and collapse internal whitespace of a metadata string (not used on measurements)."""
    return " ".join(str(s).split()) if pd.notna(s) else s


def stim_key(molcode, conc, vol_ml):
    """Stimulus ID for a (molecule, concentration, volume) not used in the main study."""
    c = conc.replace("/", "-").replace(" ", "")
    return f"{molcode}_{c}_{vol_ml:g}ml"


def parse_conc(raw):
    """odor:solvent parts as given in the source ('1/100' = 1 part odorant + 100 parts
    dipropylene glycol, per variables-dictionary.xlsx). Mass-based notations ('1/1g', '10/1g',
    '2g/10ml') are kept only in concentration_raw because the source does not define their
    units; 'undiluted' means neat odorant."""
    if raw == "undiluted":
        return None, True
    m = re.fullmatch(r"(\d+)/(\d+)", raw)
    if m:
        return int(m.group(1)) / int(m.group(2)), False
    return None, False


def parse_ml(v):
    m = re.fullmatch(r"(\d+(?:\.\d+)?)\s*ml", str(v).strip())
    return float(m.group(1))


# --------------------------------------------------------------------------------------------
# Molecules
# --------------------------------------------------------------------------------------------
def choose_cid(cache, cas, smiles, names, src_cid):
    """Decide one molecule's CID from the frozen lookups (STANDARDS.md §5; never hand-pick).

    odors.xlsx gives a PubChem CID, a CAS number, a SMILES, a common name and an IUPAC name.
    1. The source CID is accepted when at least one independent source identifier (CAS synonym,
       SMILES->InChIKey, or common/IUPAC name synonym lookup) returns that same CID.
    2. Otherwise, if the CAS and SMILES lookups both return the same single CID, that CID is
       used (two source identifiers agree; the source CID is recorded as a discrepancy).
    3. Otherwise the molecule is unresolved (CID blank).
    """
    lk = cache["lookups"]
    src = lk[f"CID:{src_cid}"]["cid"]
    sets = {"cas": set(lk[cas]["candidates"]), "smiles": set(lk[smiles]["candidates"])}
    for n in names:
        sets[f"name:{n}"] = set(lk[f"name:{n}"]["candidates"])
    if src is not None:
        conf = [k for k, v in sets.items() if src in v]
        if conf:
            return src, "source_cid confirmed by " + "+".join(conf)
    if len(sets["cas"]) == 1 and sets["cas"] == sets["smiles"]:
        (c,) = sets["cas"]
        return c, f"cas+smiles agree on {c}; source CID {src_cid} not confirmed by any identifier"
    return None, f"conflict: source CID {src_cid}; " + "; ".join(f"{k}->{sorted(v)}" for k, v in sets.items())


def build_stimuli(cache):
    odors = pd.read_excel(HERE / "odors.xlsx", dtype=str)
    odors = odors.apply(lambda s: s.map(norm_text))
    # odor_group 10 (patients) is a verbatim copy of odor_group 9; 0 = the two anchor odors
    # used in every set. Rows of group 10 add no stimuli.
    odors = odors[odors["odor_group"] != "10"].copy()
    odors["volume_ml"] = odors["volume_final"].map(parse_ml)
    # 4Isoprop (cuminol, set 3) reacted with the containers and was replaced by PEA before any
    # testing (paper, "Odor molecule selection"); it appears in neither data.xlsx nor the pilot.
    odors = odors[odors["molcode"] != "4Isoprop"]

    rows = []
    for (mc, conc, vol), g in odors.groupby(["molcode", "concentration_final", "volume_ml"], sort=True):
        r = g.iloc[0]
        rows.append(dict(molcode=mc, concentration_raw=conc, volume_ml=vol,
                         odor_sets=";".join(sorted(g["odor_group"], key=int)),
                         name=r["name"], CAS=r["cas"], source_cid=int(r["cid"]),
                         source_smiles=r["SMILES"], source_iupac_name=r["IUPAC names"],
                         purity=float(r["purity"]), catalogue=r["catalogue"]))
    st = pd.DataFrame(rows)
    # Stimulus ID = the source's molcode. Only 2-phenylethanol (PEA) was used at two final
    # concentrations (sets 1 and 3: 1/10; sets 9/10: 1/100), so its IDs carry the dilution.
    n = st.groupby("molcode")["molcode"].transform("size")
    st["Stimulus"] = [m if k == 1 else stim_key(m, c, v).rsplit("_", 1)[0]
                      for m, c, v, k in zip(st.molcode, st.concentration_raw, st.volume_ml, n)]
    st["used_in"] = "main"
    # PEA in odor set 2: data.xlsx has 35 set-2 participants with PEA instead of Decalact. This
    # substitution is not listed in odors.xlsx or the paper, so its concentration is unknown.
    pea = st[st.molcode == "PEA"].iloc[0].to_dict()
    pea.update(Stimulus="PEA_set2", concentration_raw=None, volume_ml=None, odor_sets="2")
    st = pd.concat([st, pd.DataFrame([pea])], ignore_index=True)
    return st


# --------------------------------------------------------------------------------------------
def main():
    verify_raw()
    cache = json.loads((HERE / "cids_cache.json").read_text())
    st = build_stimuli(cache)

    # ---- main study data -------------------------------------------------------------------
    d = pd.read_excel(HERE / "data.xlsx").copy()
    d["odor_set"] = d["odor_set"].astype(str)
    d["session"] = d["sampling_group"].where(d["study"] == "retest", "main")  # test / retest / main

    # Map (odor_set, molcode) -> Stimulus. Retest odors are the main-study substances (paper:
    # "a selection of six odors"); odors.xlsx lists no separate retest concentrations.
    single = st[st.molcode != "PEA"].set_index("molcode")["Stimulus"].to_dict()

    def to_stim(oset, mc):
        if mc == "PEA":
            return {"1": "PEA_1-10", "3": "PEA_1-10", "9": "PEA_1-100", "2": "PEA_set2"}[oset]
        return single[mc]
    d["Stimulus"] = [to_stim(o, m) for o, m in zip(d.odor_set, d.molcode)]
    assert d.groupby(["code", "session", "Stimulus"]).size().max() == 1

    # ---- subjects --------------------------------------------------------------------------
    first = d[d["session"].isin(["main", "test"])]
    Q_COLS = [c for c in d.columns[d.columns.get_loc("subj_olfperf"):] if c not in
              {"thr", "discr", "ident", "tdi", "free_description", *VAS, *LABELS, "Stimulus", "session"}]
    const = d.groupby("code")[SUBJECT_COLS].nunique(dropna=False).max()
    assert (const <= 1).all(), const[const > 1]
    per_sess = first.groupby("code")[Q_COLS].nunique(dropna=False).max()
    assert (per_sess <= 1).all()

    subj = first.drop_duplicates("code").set_index("code")
    sg = d.drop_duplicates("code").set_index("code")["sampling_group"].replace({"test": "retest"})
    subjects = pd.DataFrame(index=subj.index)
    subjects["study"] = subj["study"]
    subjects["sampling_group"] = sg
    subjects["odor_set"] = subj["odor_set"]
    subjects["random_group"] = subj["radom_group"]  # source column name is misspelt 'radom_group'
    subjects["included"] = subj["inclusion"].map({1: True, 0: False})
    subjects["excl_reason"] = subj["excl_reason"]
    subjects["days_storage"] = subj["days_storage"].astype("Int64")
    subjects["days_diff"] = subj["days_diff"].astype("Int64")
    subjects["age"] = subj["age"].astype("Int64")
    subjects["sex"] = subj["sex"].map({0: "female", 1: "male", 2: "other"})  # dictionary coding
    subjects["school"] = subj["school"]
    subjects["profession"] = subj["profession"]
    subjects["covid19"] = subj["covid19"].map({1: True, 0: False})
    subjects["smoking"] = subj["smoking"]
    # Sniffin' Sticks scores (thr can be fractional) and all questionnaire items/scores, with
    # the source's variable names (defined in variables-dictionary.xlsx).
    subjects = pd.concat([subjects, subj[["thr", "discr", "ident", "tdi"] + Q_COLS]], axis=1)
    subjects["questionnaire_session"] = subj["session"]
    # Pilot participants (intensity_piloting.xlsx codes 1..100) are a separate numbering.
    pilot = pd.read_excel(HERE / "intensity_piloting.xlsx", dtype={"code": int})
    pil_ids = [f"pilot{c:03d}" for c in sorted(pilot["code"].unique())]
    pil = pd.DataFrame(index=pd.Index(pil_ids, name="code"))
    pil["study"] = "pilot"
    pil["sampling_group"] = "pilot"
    subjects = pd.concat([subjects, pil])
    subjects.index.name = "Subject"
    for c in subjects.columns:
        if subjects[c].dtype == float and (subjects[c].dropna() % 1 == 0).all():
            subjects[c] = subjects[c].astype("Int64")

    # Second measurement occasion of the 60 retest participants: self-rated olfactory
    # performance and all questionnaires were filled in again; kept in a separate table so
    # subjects.csv stays one row per person.
    rt = d[d["session"] == "retest"].drop_duplicates("code").set_index("code")[Q_COLS].copy()
    # Only subj_olfperf and PHQ-4 were collected again at the retest occasion; every other
    # questionnaire column is empty there and is dropped from this table.
    retest_cols = ["subj_olfperf"] + [c for c in Q_COLS if c.startswith("phq4_")]
    assert rt.drop(columns=retest_cols).isna().all().all()
    rt = rt[retest_cols]
    rt.index.name = "Subject"
    for c in rt.columns:
        if rt[c].dtype == float and (rt[c].dropna() % 1 == 0).all():
            rt[c] = rt[c].astype("Int64")
    rt = rt.sort_index()

    # ---- behavior_1: ratings ---------------------------------------------------------------
    b1 = d[["Stimulus", "code", "session", "odor_order"]].rename(columns={"code": "Subject"}).copy()
    for c in VAS:
        b1[f"{c}_1_100"] = d[c].astype("Int64")
    for c in LABELS:
        b1[c.replace("/", "_")] = d[c].map({1: True, 0: False}).astype("boolean")
    val_cols = [c for c in b1.columns if c not in ("Stimulus", "Subject", "session", "odor_order")]
    # Rows without any rating are evaluations the participant skipped; they carry no
    # measurement here (their free descriptions, if any, are in behavior_2).
    b1 = b1[b1[val_cols].notna().any(axis=1)]
    b1["odor_order"] = b1["odor_order"].astype("Int64")
    b1 = b1.sort_values(["Stimulus", "Subject", "session"]).set_index("Stimulus")

    # ---- behavior_2: standardized free descriptions ---------------------------------------
    tr = pd.read_excel(HERE / "free_descriptions_translated.xlsx", dtype=str)
    tmap = tr.drop_duplicates(["free_description", "translation"])
    assert tmap["free_description"].is_unique
    tmap = tmap.set_index("free_description")["translation"]
    recs = []
    for stim, code, sess, fd in zip(d.Stimulus, d.code, d.session, d.free_description):
        if pd.isna(fd):
            continue
        terms = ast.literal_eval(fd)  # source stores a Python list literal of German terms
        for i, t in enumerate(terms, start=1):
            recs.append((stim, code, sess, i, t, tmap.get(t)))
    b2 = pd.DataFrame(recs, columns=["Stimulus", "Subject", "session", "term_index",
                                     "description_de", "description_en"])
    b2 = b2.sort_values(["Stimulus", "Subject", "session", "term_index"]).set_index("Stimulus")

    # ---- behavior_3: intensity piloting ----------------------------------------------------
    p = pilot.copy()
    p["concentration"] = p["concentration"].map(norm_text)
    p["volume_ml"] = p["volume"].map(parse_ml)
    final = st[st.Stimulus != "PEA_set2"].set_index(["molcode", "concentration_raw", "volume_ml"])["Stimulus"]
    new = []
    sid = []
    for mc, conc, vol in zip(p.molcode, p.concentration, p.volume_ml):
        key = (mc, conc, vol)
        if key in final.index:
            sid.append(final[key])
        else:
            s = stim_key(mc, conc, vol)
            sid.append(s)
            new.append(dict(Stimulus=s, molcode=mc, concentration_raw=conc, volume_ml=vol))
    p["Stimulus"] = sid
    # Note: the pilot file's 'cas' column contains spreadsheet fill-down artefacts
    # (e.g. 119-84-6 ... 119-84-15 for Dihydro, 540-18-1 ... 540-18-10 for Amybut) and a typo
    # for Decen (10519-22-2 vs 10519-33-2); it is therefore not used. Stimuli are matched by
    # molcode to odors.xlsx.
    b3 = pd.DataFrame({"Stimulus": p["Stimulus"], "Subject": [f"pilot{c:03d}" for c in p["code"]],
                       "pilot_group": p["odor_group"].astype(str),
                       "intensive_1_100": p["intensity"].astype("Int64")})
    b3 = b3.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")

    # pilot-only stimuli inherit molecule metadata from the same molcode
    meta_cols = ["name", "CAS", "source_cid", "source_smiles", "source_iupac_name", "purity", "catalogue"]
    meta = st.drop_duplicates("molcode").set_index("molcode")[meta_cols]
    newdf = pd.DataFrame(new).drop_duplicates("Stimulus")
    newdf = newdf.join(meta, on="molcode")
    newdf["used_in"] = "pilot"
    newdf["odor_sets"] = None
    st = pd.concat([st, newdf], ignore_index=True)
    pilot_used = set(b3.index)
    st.loc[st.Stimulus.isin(pilot_used) & (st.used_in == "main"), "used_in"] = "main;pilot"

    # ---- CIDs ------------------------------------------------------------------------------
    dec = {}
    for mc, cas, smi, nm, iu, src in st.drop_duplicates("molcode")[
            ["molcode", "CAS", "source_smiles", "name", "source_iupac_name", "source_cid"]].itertuples(index=False):
        dec[mc] = choose_cid(cache, cas, smi, sorted({nm, iu}), src)
    st["CID"] = st["molcode"].map({k: v[0] for k, v in dec.items()}).astype("Int64")
    ratio = st["concentration_raw"].map(lambda c: parse_conc(c) if isinstance(c, str) else (None, None))
    st["concentration_ratio_odor_solvent"] = [r[0] for r in ratio]
    st["undiluted"] = pd.array([r[1] for r in ratio], dtype="boolean")
    # Solvent per variables-dictionary.xlsx (Dipropylenglycol); none for undiluted odorants and
    # for PEA_set2, whose preparation is unknown.
    st["solvent"] = ["dipropylene glycol" if (pd.notna(u) and not u) else None for u in st["undiluted"]]
    st = st[["Stimulus", "CID", "name", "CAS", "molcode", "concentration_raw",
             "concentration_ratio_odor_solvent", "undiluted", "solvent", "volume_ml", "purity",
             "odor_sets", "used_in", "source_cid", "source_smiles", "source_iupac_name", "catalogue"]]
    st = st.sort_values("Stimulus").set_index("Stimulus")

    props = cache["properties"]
    cids = sorted(int(c) for c in st["CID"].dropna().unique())
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # every stimulus referenced by a measurement table exists and vice versa
    used = set(b1.index) | set(b2.index) | set(b3.index)
    assert used == set(st.index), (used ^ set(st.index))

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.sort_index().to_csv(HERE / "subjects.csv", **CSV_KW)
    rt.to_csv(HERE / "subjects_retest_session.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    b3.to_csv(HERE / "behavior_3.csv", **CSV_KW)
    (HERE / "cid_decisions.json").write_text(json.dumps(
        {mc: {"cid": cid, "reason": why} for mc, (cid, why) in sorted(dec.items())},
        indent=1, sort_keys=True) + "\n")
    for mc, (cid, why) in sorted(dec.items()):
        if cid is None or not why.startswith("source_cid confirmed"):
            print(f"{mc}: {why}")


if __name__ == "__main__":
    main()
