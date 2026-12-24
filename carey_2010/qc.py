#!/usr/bin/env python
"""QC for carey_2010 (STANDARDS §13). Run after main.py; reads the tables and raw files from main.py's
build directory ($PYRFUME_BUILD_DIR/carey_2010, default ~/.cache/pyrfume-data/carey_2010, or --out DIR)
and writes qc_report.json there, never into the repository.

qc_report.json is a local artifact: link-only archives commit no data-derived files (§12.2); its
results are pasted into the PR body / README.

Checks: counts vs the paper; independent re-read of random cells from the xls; consistency of the
Supp. Table 2b symbols with 2c minus the diluent response; receptor kurtosis vs Supp. Table 3a;
statements in the text; CID spot checks; value ranges.
"""
import argparse
import json
import os
import random
import re
import subprocess
from pathlib import Path

import pandas as pd
import xlrd

HERE = Path(__file__).resolve().parent
B = R = None  # build dir and raw dir, set in main()
checks = []


def check(name, ok, **kw):
    checks.append({"check": name, "pass": bool(ok), **kw})


def main(argv=None):
    global B, R
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, help="main.py build directory (default $PYRFUME_BUILD_DIR/%s)" % HERE.name)
    a = ap.parse_args(argv)
    default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data"))
    B = (a.out or default / HERE.name).expanduser().resolve()
    R = B / "raw"
    st = pd.read_csv(B / "stimuli.csv", index_col=0)
    ph = pd.read_csv(B / "physiology_1.csv", float_precision="round_trip")
    sub = pd.read_csv(B / "subjects.csv", index_col=0)
    mol = pd.read_csv(B / "molecules.csv", index_col=0)
    mix = pd.read_csv(B / "mixtures.csv")
    od = st[st.stimulus_type == "odourant"]

    check("odourants == 110 ('a chemically diverse panel of 110 odourants')", len(od) == 110, archive=len(od), paper=110)
    check("diluent controls == 3 (Supp. Table 2c/2d rows H2O, paraffin oil, 100% ethanol)",
          (st.stimulus_type == "diluent").sum() == 3, archive=int((st.stimulus_type == "diluent").sum()), paper=3)
    check("receptors == 50 ('Fifty of the 72 cloned AgOr receptors were functional')", len(sub) == 50, archive=len(sub), paper=50)
    n_od = int(ph.Stimulus.isin(od.index).sum())
    check("odourant x receptor rows == 5500 ('a data set of 5500 odourant-receptor combinations')", n_od == 5500,
          archive=n_od, paper=5500)
    check("total rows == 113 x 50", len(ph) == 5650 and not ph.duplicated(["Stimulus", "Subject"]).any(), archive=len(ph))
    nh = int(od.tested_in_hallem_2006.sum())
    check("tested_in_hallem_2006 == 53 ('Fifty-three of the 110 odourants were previously tested')", nh == 53, archive=nh, paper=53)
    sol = od.solvent.value_counts().to_dict()
    check("solvents per Methods: 10 water, 3 ethanol, 97 paraffin oil", sol == {"paraffin oil": 97, "water": 10, "ethanol": 3}, archive=sol)
    cids = int(od.CID.notna().sum())
    check("odourants with CID == 109 (+ 1 mixture)", cids == 109 and od.Mixture.notna().sum() == 1, archive=cids)
    check("no CID used by two odourants", not od.CID.dropna().duplicated().any())
    used = set(st.CID.dropna().astype(int)) | set(mix.CID.dropna().astype(int))
    check("molecules.csv == CIDs used", used == set(mol.index), n_molecules=len(mol))

    # independent re-read of 20 random cells from the xls (sheets 2c, 2d, 2b)
    book = xlrd.open_workbook(R / "NIHMS171208-supplement-3.xls")
    c, d, b = (book.sheet_by_name(f"Supplementary Table 2{x}") for x in "cdb")
    hdr = {re.sub(r"\s", "", c.cell_value(2, j)): j for j in range(1, c.ncols)}
    rows_c = {str(c.cell_value(i, 0)).replace("\xa0", " ").strip(): i for i in range(3, c.nrows)}
    rng = random.Random(2010)
    sample = ph.sample(20, random_state=2010)
    mism, shown = [], []
    for _, r in sample.iterrows():
        name = st.loc[r.Stimulus, "name"]
        i, j = rows_c[name], hdr[r.Subject]
        xls = (c.cell_value(i, j), d.cell_value(i, j), b.cell_value(i, j) if i < 113 else None)
        arc = (r.delta_firing_rate_Hz, r.delta_firing_rate_Hz_sem, r.raw_response_symbol if isinstance(r.raw_response_symbol, str) else None)
        if xls != arc:
            mism.append([name, r.Subject, xls, arc])
        shown.append({"stimulus": name, "receptor": r.Subject, "xls_2c": xls[0], "xls_2d": xls[1], "xls_2b": xls[2],
                      "archive": list(arc)})
    check("20 random physiology rows equal an independent xlrd re-read of Supp. Table 2b/2c/2d", not mism,
          mismatches=mism, rows=shown[:8])
    del rng

    # Supp. Table 2b symbol vs (2c - diluent response of the odourant's solvent), same receptor
    m = ph.pivot(index="Stimulus", columns="Subject", values="delta_firing_rate_Hz")
    cat = ph.pivot(index="Stimulus", columns="Subject", values="response_category")
    dil = {"water": "H2O", "paraffin oil": "paraffin oil", "ethanol": "100% ethanol"}
    dil_id = {v: k for k, v in st.name.items() if st.loc[k, "stimulus_type"] == "diluent"}
    corr = m.loc[od.index] - m.loc[[dil_id[dil[s]] for s in od.solvent]].values
    bins = [(-1e9, 50, "lt50"), (50, 100, "50_100"), (100, 150, "100_150"), (150, 200, "150_200"), (200, 1e9, "ge200")]
    n_ok = n_tot = 0
    bad = []
    for s in od.index:
        for r in m.columns:
            k = cat.loc[s, r]
            if k == "inhibited":
                continue
            v = corr.loc[s, r]
            exp = next(lab for lo, hi, lab in bins if lo <= v < hi)
            n_tot += 1
            if exp == k:
                n_ok += 1
            else:
                bad.append([st.loc[s, "name"], r, round(float(v), 3), k])
    check("Supp. Table 2b bins agree with 2c minus diluent (non-inhibited cells; >= 99%)", n_ok / n_tot >= 0.99,
          agree=n_ok, total=n_tot, disagreements=bad[:20],
          note="2c is a mean over sensilla; the authors subtracted diluent per recording, so cells near a bin edge can differ")
    inh = (cat.loc[od.index] == "inhibited")
    n_neg = int((corr[inh] < 0).sum().sum())
    check("cells marked inhibited have a negative diluent-subtracted mean (2c - diluent)", n_neg == int(inh.sum().sum()),
          n_inhibited=int(inh.sum().sum()), n_negative=n_neg,
          positive=[[st.loc[s, "name"], r, round(float(corr.loc[s, r]), 3), round(float(m.loc[s, r]), 3)]
                    for s in od.index for r in m.columns if inh.loc[s, r] and corr.loc[s, r] >= 0])

    # Supp. Table 3a: receptor kurtosis (diluent-subtracted tuning curves over 110 odourants)
    txt = subprocess.run(["pdftotext", "-layout", str(R / "NIHMS171208-supplement-2.pdf"), "-"],
                         capture_output=True, check=True).stdout.decode()
    t3 = txt[re.search(r"^Supplementary Table 3\b", txt, flags=re.M).start():]
    kpaper = {g[0]: float(g[1]) for g in re.findall(r"^\s+(AgOr\d+)\s+(-?\d+\.\d+)", t3, flags=re.M)}
    diffs = {r: round(float(corr[r].kurt()) - k, 3) for r, k in kpaper.items()}
    worst = max(abs(v) for v in diffs.values())
    check("receptor kurtosis of (2c - diluent) matches Supp. Table 3a within 0.5", worst <= 0.5,
          n_receptors=len(kpaper), max_abs_diff=worst,
          examples={r: [kpaper[r], round(float(corr[r].kurt()), 2)] for r in list(kpaper)[:6]})

    # text: "no AgOr showed even a modest response of 50 spikes/second to any carboxylic acid or to any amine"
    acid_amine = od.index[od.chemical_class.isin(["acid", "amine"])]
    strong = int((corr.loc[acid_amine] >= 50).sum().sum())
    check("no acid/amine x AgOr diluent-subtracted response >= 50 spikes/s (main text)", strong == 0,
          n_acid_amine_odourants=len(acid_amine), n_ge50=strong)

    # ranges
    check("SEM >= 0 everywhere", bool((ph.delta_firing_rate_Hz_sem >= 0).all()), min=float(ph.delta_firing_rate_Hz_sem.min()))
    check("mean responses within [-100, 400] spikes/s", bool(ph.delta_firing_rate_Hz.between(-100, 400).all()),
          min=float(ph.delta_firing_rate_Hz.min()), max=float(ph.delta_firing_rate_Hz.max()))
    top = ph.loc[ph.delta_firing_rate_Hz.idxmax()]
    check("strongest response recorded", True, stimulus=st.loc[top.Stimulus, "name"], receptor=top.Subject,
          value=float(top.delta_firing_rate_Hz))

    # CID spot checks (expected CIDs verified by structure against the printed name/CAS by the author)
    expect = {"(-)-carvone": 439570, "(+)-carvone": 16724, "(-)-fenchone": 82229, "(+)-fenchone": 1201521,
              "L(+)-lactic-acid": 107689, "E2-hexenal": 5281168, "Z3-hexenol": 5281167, "Z2-hexenol": 5324489,
              "5α-androst-16-one": 6852393, "5α-androsten-3α-ol": 101989, "2-acetylthiophene": 6920,
              "methyl-octanoate": 8091, "4-methylphenol": 2879, "1-octen-3-ol": 18827, "indole": 798,
              "geranyl-acetate": 1549026}
    by_name = dict(zip(st.name, st.CID))
    wrong = {n: [e, by_name.get(n)] for n, e in expect.items() if by_name.get(n) != e}
    check("16 CID spot checks (stereo: carvones, fenchones, L-lactic acid, E/Z hexenal/hexenols)", not wrong, wrong=wrong,
          smiles={n: mol.loc[e, "IsomericSMILES"] for n, e in expect.items()})
    unres = st[st.CID.isna() & st.Mixture.isna()].name.tolist()
    check("unresolved stimuli listed", unres == ["paraffin oil"], unresolved=unres)

    rep = {"archive": "carey_2010", "n_checks": len(checks), "n_failed": sum(not c["pass"] for c in checks), "checks": checks}
    (B / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n")
    print(f"{rep['n_checks']} checks, {rep['n_failed']} failed")
    for c_ in checks:
        print(("PASS " if c_["pass"] else "FAIL ") + c_["check"])


if __name__ == "__main__":
    main()
