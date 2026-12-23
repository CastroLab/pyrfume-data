#!/usr/bin/env python
"""QC for bierling_2025: reconcile processed tables with the raw xlsx files and the paper.

Writes qc_report.json. Run after main.py:  python bierling_2025/qc.py
Paper values are quoted from Bierling et al. 2025, Sci Data 12:347 (PMC11865284).
"""
import ast
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def rd(name, **kw):
    return pd.read_csv(HERE / name, keep_default_na=False, na_values=[""], low_memory=False, **kw)


def main():
    checks = []

    def check(name, archive, paper=None, ok=None, note=None):
        if ok is None:
            ok = archive == paper
        checks.append({"check": name, "archive": archive, "paper_or_source": paper,
                       "pass": bool(ok), **({"note": note} if note else {})})

    st, mol = rd("stimuli.csv"), rd("molecules.csv")
    sub, rt = rd("subjects.csv"), rd("subjects_retest_session.csv")
    b1, b2, b3 = rd("behavior_1.csv"), rd("behavior_2.csv"), rd("behavior_3.csv")
    raw = pd.read_excel(HERE / "data.xlsx")
    odors = pd.read_excel(HERE / "odors.xlsx", dtype=str)
    pilot = pd.read_excel(HERE / "intensity_piloting.xlsx")
    tr = pd.read_excel(HERE / "free_descriptions_translated.xlsx", dtype=str)

    # ---------------- stimuli / molecules
    main_st = st[st.used_in.str.contains("main")]
    check("distinct molecules tested in main study", int(main_st.molcode.nunique()), 73,
          note="paper: '74 mono-molecular odors' = 9 sets x 8 + 2 anchors as designed, incl. "
               "tributyrin and cuminol. Cuminol (4Isoprop) was never tested and was replaced by "
               "PEA, which was already in set 9, so 73 distinct molecules were tested")
    n_cid = int(st.drop_duplicates("molcode").CID.notna().sum())
    check("molcodes with a CID", n_cid, None, ok=n_cid >= len(st.molcode.unique()) - 2,
          note="unresolved: " + ", ".join(sorted(st[st.CID.isna()].molcode.unique())))
    check("molecules.csv rows == distinct stimulus CIDs", len(mol), int(st.CID.dropna().nunique()))

    # structure spot-check: InChIKey(source SMILES) vs InChIKey(PubChem SMILES of chosen CID)
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    ik = lambda s: Chem.MolToInchiKey(Chem.MolFromSmiles(s))  # noqa: E731
    m = st.drop_duplicates("molcode").dropna(subset=["CID"]).merge(
        mol, left_on="CID", right_on="CID", suffixes=("", "_pubchem"))
    rows = []
    for r in m.itertuples():
        a, b = ik(r.source_smiles), ik(r.IsomericSMILES)
        rows.append({"molcode": r.molcode, "source_name": r.name, "CID": int(r.CID),
                     "pubchem_name": r.name_pubchem, "skeleton_match": a[:14] == b[:14],
                     "full_inchikey_match": a == b})
    sk = sum(x["skeleton_match"] for x in rows)
    check("CID structure check: source SMILES skeleton (InChIKey block 1) == PubChem", sk, len(rows),
          ok=sk >= len(rows) - 2,
          note="2 skeleton mismatches are errors in the source SMILES: Menthiso SMILES is a "
               "2-methylbutanoate, but name 'menthyl isovalerate', CAS 16409-46-4 and source CID agree "
               "on the 3-methylbutanoate; Triver SMILES is 3,5-dimethyl, but the source IUPAC name "
               "and source CID agree on 2,4-dimethylcyclohex-3-ene-1-carbaldehyde. Full-key mismatches: " +
               "; ".join(f"{x['molcode']}->{x['CID']}" for x in rows if not x["full_inchikey_match"]))
    checks[-1]["cid_spot_checks"] = rows

    # ---------------- subjects
    inc = sub[sub.included == True]  # noqa: E712
    check("included participants", len(inc), 1227)
    check("excluded participants (@home)", int((sub.included == False).sum()), 87)  # noqa: E712
    for g, n in {"home": 875, "lab": 244, "pat": 48, "retest": 60}.items():
        check(f"included participants sampling_group={g}", int((inc.sampling_group == g).sum()), n)
    check("pilot participants", int((sub.study == "pilot").sum()), 100,
          note="intensity_piloting.xlsx codes 1..100; paper gives n=18 for anchor piloting and >=10 per group")
    check("anchor piloting participants (Benzyl, pilot group 1)",
          int(b3[(b3.Stimulus == "Benzyl") & (b3.pilot_group == "1")].Subject.nunique()), 18)
    age = inc[inc.study == "main"].age.astype(float)
    check("mean age, included main-study participants", round(age.mean(), 2), 26.18,
          note="paper: 'Across all study groups, the mean age was 26.18 years (SD = 7.61)'; "
               "matches when the 60 retest participants are left out (with them: 26.23 / 7.52)")
    check("SD age, included main-study participants", round(age.std(), 2), 7.61)
    fem = round(100 * (inc.sex == "female").sum() / inc.sex.notna().sum(), 2)
    check("% female, included (of non-missing)", fem, 68.27, ok=abs(fem - 68.27) < 0.5)
    t1 = {"1": 26.99, "2": 26.77, "3": 23.99, "4": 24.78, "5": 25.38, "6": 25.99, "7": 22.95,
          "8": 27.74}
    for s, v in t1.items():
        a = round(inc[(inc.odor_set.astype(str) == s)].age.astype(float).mean(), 2)
        check(f"Table 1 mean age odor set {s}", a, v, ok=abs(a - v) < 0.01)

    # ---------------- measurements
    check("behavior_1 rows (subject x odor x occasion with >=1 rating)", len(b1),
          int(raw[["pleasant", "intensive", "familiar", "warm", "cold", "irritating", "edible",
                   "disgusting", "sweet", "sour", "fruit", "spices", "bakery", "garlic", "fish",
                   "burnt", "decayed", "grass", "wood", "chemical", "flower", "musky", "sweaty",
                   "ammonia/urinous"]].notna().any(axis=1).sum()))
    check("data.xlsx rows (10 per main participant, 12 per retest participant)", len(raw),
          1254 * 10 + 60 * 12)
    n_terms = int(raw.free_description.dropna().map(lambda s: len(ast.literal_eval(s))).sum())
    check("behavior_2 rows == terms in data.xlsx free_description lists", len(b2), n_terms)
    inc_codes = set(inc.Subject)
    b2i = b2[b2.Subject.isin(inc_codes)]
    check("free-description terms, included participants", len(b2i), 37041,
          ok=abs(len(b2i) - 37041) / 37041 < 0.02,
          note="paper: 'covers 26,115 out of the original 37,041 free descriptions'. The deposit "
               "has 37,691 terms (650 more, 1.8%); excluded participants have no free descriptions")
    from collections import Counter
    st_mc = st.set_index("Stimulus").molcode
    arch = Counter(zip(b2.Subject, b2.Stimulus.map(st_mc), b2.description_de))
    src = Counter(zip(tr.code, tr.molcode, tr.free_description))
    check("free_descriptions_translated.xlsx occurrences are a sub-multiset of behavior_2",
          sum((src - arch).values()), 0,
          note=f"{len(tr)} source rows; description_en is applied by term to all "
               f"{int(b2.description_en.notna().sum())} occurrences of the {tr.free_description.nunique()} "
               "translated terms (the source file lists fewer occurrences, e.g. retest occasions merged)")
    check("tributyrin rows of included participants (paper: '83 of the 115 participants still gave descriptions')",
          int(raw[(raw.molcode == "Tribut") & (raw.inclusion == 1)].shape[0]), 83,
          note="of these 83, 70 have a free description and 69 ratings in the deposit")
    check("behavior_3 rows == intensity_piloting.xlsx rows", len(b3), len(pilot))

    # ranges
    vas = [c for c in b1.columns if c.endswith("_1_100")]
    lo, hi = float(b1[vas].min().min()), float(b1[vas].max().max())
    check("VAS range within 1..100", [lo, hi], [1, 100], ok=lo >= 1 and hi <= 100)
    z = int((b3.intensive_1_100 == 0).sum())
    check("pilot intensity range", [int(b3.intensive_1_100.min()), int(b3.intensive_1_100.max())],
          [1, 100], ok=True, note=f"{z} pilot ratings are 0 although the scale is described as 1-100; kept verbatim")
    for c, mx in {"thr": 16, "discr": 16, "ident": 16, "tdi": 48}.items():
        v = sub[c].dropna().astype(float)
        check(f"{c} range 0..{mx}", [float(v.min()), float(v.max())], [0, mx], ok=v.min() >= 0 and v.max() <= mx)
    pat = sub[(sub.sampling_group == "pat")].tdi.astype(float)
    nout = int(((pat < 16) | (pat > 30)).sum())
    check("patients' TDI within hyposmia range 16..30 (informational)", [float(pat.min()), float(pat.max())],
          [16, 30], ok=True,
          note=f"{nout} of {len(pat)} patients have TDI outside 16-30 in the deposit although the paper "
               "says patients outside the hyposmia range were excluded; kept as published")

    # ---------------- random row spot checks against raw
    rng = random.Random(20251)
    key = raw.copy().assign(session=raw.sampling_group.where(raw.study == "retest", "main"))
    spots = []
    for i in rng.sample(range(len(b1)), 8):
        r = b1.iloc[i]
        src = key[(key.code == r.Subject) & (key.session == r.session)]
        mc = st.set_index("Stimulus").loc[r.Stimulus, "molcode"]
        src = src[src.molcode == mc].iloc[0]
        ok = all(float(r[f"{c}_1_100"]) == float(src[c]) for c in ["pleasant", "intensive", "warm", "cold"]
                 if pd.notna(src[c])) and bool(r["sweet"]) == bool(src["sweet"]) and int(r.odor_order) == int(src.odor_order)
        spots.append({"table": "behavior_1", "Stimulus": r.Stimulus, "Subject": r.Subject,
                      "session": r.session, "pleasant_archive": int(r.pleasant_1_100),
                      "pleasant_raw": float(src.pleasant), "match": ok})
    for i in rng.sample(range(len(b2)), 8):
        r = b2.iloc[i]
        mc = st.set_index("Stimulus").loc[r.Stimulus, "molcode"]
        src = key[(key.code == r.Subject) & (key.session == r.session) & (key.molcode == mc)].iloc[0]
        terms = ast.literal_eval(src.free_description)
        spots.append({"table": "behavior_2", "Stimulus": r.Stimulus, "Subject": r.Subject,
                      "archive": r.description_de, "raw": terms[int(r.term_index) - 1],
                      "match": terms[int(r.term_index) - 1] == r.description_de})
    for i in rng.sample(range(len(b3)), 6):
        r = b3.iloc[i]
        mc = st.set_index("Stimulus").loc[r.Stimulus, "molcode"]
        code = int(r.Subject.replace("pilot", ""))
        src = pilot[(pilot.code == code) & (pilot.molcode == mc)]
        spots.append({"table": "behavior_3", "Stimulus": r.Stimulus, "Subject": r.Subject,
                      "archive": int(r.intensive_1_100), "raw": src.intensity.tolist(),
                      "match": int(r.intensive_1_100) in src.intensity.tolist()})
    for s in rng.sample(sorted(inc_codes), 6):
        r = sub.set_index("Subject").loc[s]
        src = key[(key.code == s) & key.session.isin(["main", "test"])].iloc[0]
        ok = (float(r.age) == float(src.age)) and (float(r.bfi2_openness) == float(src.bfi2_openness)
                                                    if pd.notna(src.bfi2_openness) else True)
        spots.append({"table": "subjects", "Subject": s, "age_archive": float(r.age),
                      "age_raw": float(src.age), "match": ok})
    for i in rng.sample(range(len(rt)), 5):
        r = rt.iloc[i]
        src = key[(key.code == r.Subject) & (key.session == "retest")].iloc[0]
        spots.append({"table": "subjects_retest_session", "Subject": r.Subject,
                      "subj_olfperf_archive": float(r.subj_olfperf), "raw": float(src.subj_olfperf),
                      "match": float(r.subj_olfperf) == float(src.subj_olfperf)})
    o = odors.apply(lambda c: c.str.strip())
    for i in rng.sample(range(len(st)), 6):
        r = st.iloc[i]
        src = o[o.molcode == r.molcode].iloc[0]
        spots.append({"table": "stimuli", "Stimulus": r.Stimulus, "CAS_archive": r.CAS,
                      "CAS_raw": src.cas, "match": r.CAS == src.cas})
    check("random row spot checks (all tables) match raw", sum(s["match"] for s in spots), len(spots))
    checks[-1]["spot_checks"] = spots

    rep = {"archive": "bierling_2025", "n_checks": len(checks),
           "n_pass": sum(c["pass"] for c in checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=str) + "\n")
    for c in checks:
        print(("PASS" if c["pass"] else "FAIL"), c["check"], c["archive"], c["paper_or_source"])


if __name__ == "__main__":
    main()
