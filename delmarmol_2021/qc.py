#!/usr/bin/env python
"""QC for delmarmol_2021 -> qc_report.json (STANDARDS §13).

Run after main.py:  python delmarmol_2021/qc.py

Independent re-extraction: every table row is re-read from the SI PDF with pdfplumber
(pdfminer text layer, independent of the poppler `pdftotext` used by main.py) and the full
tuple (all mean ± SEM pairs + N) of every archive row must match one PDF row, and vice versa.
pdfplumber is a QC-only dependency (main.py does not need it).
"""
import json
import re
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PDF = HERE / "41586_2021_3794_MOESM1_ESM.pdf"
PAIR = re.compile(r"(-?\d+\.\d{3})\*?\s*±\s*(\d+\.\d{3})")
VALUE_COLS = {
    "S1": ["activity_index", "log10_ec50_M", "max_dF_F_norm"],
    "S2": ["baseline_norm", "activity_index", "log10_ec50_M", "max_dF_F_norm"],
    "S4": ["baseline_norm", "activity_index", "log10_ec50_M", "max_dF_F_norm"],
    "S11": ["activity_index", "log10_ec50_M"],
}
TABLE_PAGES = list(range(4, 13)) + [19, 20]  # PDF pages holding Supplementary Tables 1-6, 10, 11

checks = []


def check(name, ok, **detail):
    checks.append({"check": name, "pass": bool(ok), **detail})


def row_key(r, tab):
    cols = VALUE_COLS.get(tab, VALUE_COLS["S1"])
    out = []
    for c in cols:
        out += [f"{r[c]:.3f}", f"{r[c + '_sem']:.3f}"]
    return tuple(out) + (str(int(r["n_biological_replicates"])),)


def pdf_rows():
    import pdfplumber
    rows = Counter()
    labels = {}
    with pdfplumber.open(PDF) as pdf:
        for pno in TABLE_PAGES:
            text = pdf.pages[pno - 1].extract_text() or ""
            for line in text.splitlines():
                pairs = PAIR.findall(line)
                if len(pairs) < 2:
                    continue
                m = re.search(r"(\d+)\s*$", line)
                key = tuple(x for p in pairs for x in p) + (m.group(1),)
                rows[key] += 1
                labels.setdefault(key, []).append(" ".join(line[:PAIR.search(line).start()].split()))
    return rows, labels


def main():
    st = pd.read_csv(HERE / "stimuli.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    sb = pd.read_csv(HERE / "subjects.csv")
    ph = pd.read_csv(HERE / "physiology_1.csv")
    ph["tab"] = ph["source_table"].str.extract(r"^(S\d+)")[0]

    # 1. Counts vs paper
    check("n_stimuli == 54 (Supp. Tables 1/6; 'panel of 54 small molecule ligands', Fig. 1b legend)",
          len(st) == 54, archive=len(st), paper=54)
    exp = {"S1": 54, "S2": 25, "S3": 6, "S4": 6, "S5a": 40, "S5b": 40, "S6": 54, "S10a": 13,
           "S10b": 13, "S11a": 17, "S11b": 17}
    got = ph["source_table"].value_counts().to_dict()
    check("rows per source table equal printed table lengths", got == exp, archive=got, paper=exp)
    check("total measurement rows == 285", len(ph) == 285, archive=len(ph), paper=sum(exp.values()))
    n_mut5 = sb["Subject"].str.match(r"MhOR5_").sum()
    n_mut1 = sb["Subject"].str.match(r"MhOR1_").sum()
    check("MhOR5 mutants == 24 (Supp. Table 2)", n_mut5 == 24, archive=int(n_mut5), paper=24)
    check("MhOR1 mutants == 13 (12 in Supp. Table 10 + M231I in Supp. Table 11)", n_mut1 == 13,
          archive=int(n_mut1), paper=13)
    check("subjects == 44 (MhOR5+24, MhOR1+13, 5 Orco/AgOR28 constructs of Supp. Table 3)",
          len(sb) == 44, archive=len(sb), paper=44)

    # 2. Independent full re-extraction with pdfplumber
    pdf, pdf_labels = pdf_rows()
    arch = Counter(row_key(r, t) for (_, r), t in zip(ph.iterrows(), ph["tab"]))
    missing_in_pdf = arch - pdf
    missing_in_arch = pdf - arch
    check("every archive row (all values + N) matches a PDF row (pdfplumber re-extraction)",
          not missing_in_pdf, n_archive_rows=sum(arch.values()), unmatched=[list(k) for k in missing_in_pdf])
    check("every PDF table row is in the archive", not missing_in_arch,
          n_pdf_rows=sum(pdf.values()), unmatched=[list(k) for k in missing_in_arch])

    # Row labels: the PDF line carrying each archive row's values must start with that row's
    # ligand name (ligand tables), mutation (mutant tables) or construct (Supp. Table 3).
    stim_name = dict(zip(st["Stimulus"], st["name"]))
    bad = []
    for (_, r), t in zip(ph.iterrows(), ph["tab"]):
        if t in ("S2", "S4", "S10"):
            exp_label = "wild-type" if "_" not in r["Subject"] else r["Subject"].split("_", 1)[1]
        elif t == "S3":
            exp_label = sb.set_index("Subject").loc[r["Subject"], "source_name"].split(" / ")[0]
        else:
            exp_label = stim_name[r["Stimulus"]].split(" monosodium")[0]  # MSG name wraps
        got = pdf_labels.get(row_key(r, t), [])
        if not any(g.startswith(exp_label) for g in got):
            bad.append({"source_table": r["source_table"], "source_row": int(r["source_row"]),
                        "expected": exp_label, "pdf_labels": got})
    check("row label in PDF (pdfplumber) matches archive stimulus / subject for every row", not bad, mismatches=bad)

    # 3. Spot checks typed from the rendered PDF pages (value as printed vs archive)
    spots = [
        ("S1", "eugenol", "MhOR5", {"activity_index": 5.701, "log10_ec50_M": -5.702, "max_dF_F_norm": 1.000, "n_biological_replicates": 122}),
        ("S1", "denatonium benzoate", "MhOR5", {"activity_index": -0.035, "log10_ec50_M": -3.963, "log10_value_is_ic50": True, "max_dF_F_norm": -0.009}),
        ("S1", "VUAA1", "MhOR5", {"log10_ec50_M": -4.814, "log10_value_is_ic50": True, "n_biological_replicates": 7}),
        ("S2", "eugenol", "MhOR5_Y91A", {"baseline_norm": 1.275, "activity_index": 9.811, "log10_ec50_M": -4.589, "max_dF_F_norm": 2.133, "n_biological_replicates": 6}),
        ("S3", "acetophenone", "AbOrco_Q472A+AgOR28", {"activity_index": 4.290, "activity_index_sem": 0.652, "log10_ec50_M": -3.989, "max_dF_F_norm": 1.068, "n_biological_replicates": 7}),
        ("S4", "DEET", "MhOR5_M209A", {"baseline_norm": 3.965, "activity_index": 0.895, "log10_ec50_M": -5.243, "max_dF_F_norm": 0.173, "n_biological_replicates": 9}),
        ("S5a", "octanoic acid", "MhOR5_M209V", {"activity_index": 0.070, "max_dF_F_norm": -0.035}),
        ("S5b", "(±)-geosmin", "MhOR5_I213M", {"activity_index": 4.259, "log10_ec50_M": -5.202, "max_dF_F_norm": 0.816}),
        ("S6", "1-octanol", "MhOR1", {"activity_index": 8.261, "log10_ec50_M": -4.010, "max_dF_F_norm": 2.057, "n_biological_replicates": 7}),
        ("S6", "VUAA1", "MhOR1", {"activity_index": 0.196, "max_dF_F_norm": 0.019, "max_dF_F_norm_sem": 0.098}),
        ("S10a", "eugenol", "MhOR1_G169A", {"activity_index": -0.123, "max_dF_F_norm": -0.062}),
        ("S10b", "1-octanol", "MhOR1_G169A", {"activity_index": 2.019, "log10_ec50_M": -5.403, "n_biological_replicates": 3}),
        ("S11b", "methyl benzoate", "MhOR1_M231I", {"activity_index": 7.111, "activity_index_sem": 0.626, "log10_ec50_M": -2.000}),
        ("S11a", "eugenol", "MhOR1", {"activity_index": 4.058, "log10_ec50_M": -4.087, "n_biological_replicates": 15}),
    ]
    name2stim = dict(zip(st["name"], st["Stimulus"]))
    for tab, lig, subj, vals in spots:
        r = ph[(ph.source_table == tab) & (ph.Stimulus == name2stim[lig]) & (ph.Subject == subj)]
        ok = len(r) == 1 and all((r.iloc[0][k] == v) if isinstance(v, bool) else abs(r.iloc[0][k] - v) < 1e-9
                                 for k, v in vals.items())
        check(f"spot value {tab} {subj} x {lig}", ok, paper=vals,
              archive={k: (r.iloc[0][k].item() if hasattr(r.iloc[0][k], "item") else r.iloc[0][k]) for k in vals} if len(r) == 1 else None)

    # 4. Ranges / units
    ec = ph["log10_ec50_M"]
    check("log10 EC50 within [-6, -2] M (highest tested 5e-4 M; -2 assigned when unfittable)",
          ec.between(-6, -2).all(), min=float(ec.min()), max=float(ec.max()))
    check("all SEMs >= 0", (ph.filter(like="_sem") .fillna(0) >= 0).all().all())
    check("N >= 3", (ph["n_biological_replicates"] >= 3).all(), min=int(ph["n_biological_replicates"].min()))
    n_ic50 = int(ph["log10_value_is_ic50"].sum())
    check("IC50-flagged values are exactly the two inhibitors of Supp. Table 1 (asterisks)", n_ic50 == 2, n=n_ic50)
    check("assigned -2 log EC50 rows counted", True, n=int(ph["log10_ec50_assigned_not_fitted"].sum()))

    # 5. Internal consistency: Activity Index = -log(EC50) x max dF/F (Methods). AI is the mean of
    # per-replicate products, so small differences are expected; large ones are reported, not fixed.
    sub = ph.dropna(subset=["max_dF_F_norm"])
    pred = -sub["log10_ec50_M"] * sub["max_dF_F_norm"]
    dev = (sub["activity_index"] - pred).abs()
    big = sub[dev > 0.1].assign(predicted=pred[dev > 0.1].round(3))
    check("activity index vs -log(EC50)*max dF/F: rows deviating > 0.1 (source values, reported only)",
          True, n_rows_checked=len(sub), n_deviating=len(big),
          deviating=big[["source_table", "Subject", "Stimulus", "activity_index", "log10_ec50_M",
                         "max_dF_F_norm", "predicted"]].to_dict("records"))

    # 6. Cross-table repeats (same curve printed in two tables)
    key = ["Subject", "Stimulus"]
    vc = ["activity_index", "activity_index_sem", "log10_ec50_M", "log10_ec50_M_sem",
          "max_dF_F_norm", "max_dF_F_norm_sem", "n_biological_replicates"]
    rep = []
    for (s, k), g in ph.groupby(key):
        if len(g) > 1:
            same = g[vc].round(6).drop_duplicates()
            rep.append({"Subject": s, "Stimulus": int(k), "tables": g["source_table"].tolist(),
                        "identical_values": len(same) == 1})
    check("subject x stimulus pairs printed in more than one table (kept, one row per table)", True,
          n_pairs=len(rep), pairs=rep)

    # 7. CIDs: every stimulus with name, CAS, CID and PubChem name (all 54 checked by eye)
    m = st.merge(mol, on="CID", how="left", suffixes=("", "_pubchem"))
    unres = st[st["CID"].isna()]
    check("52 of 54 stimuli resolved via CAS; the 2 unresolved are the documented stereo conflicts",
          len(unres) == 2 and unres["identifier_note"].str.startswith("unresolved").all(),
          unresolved=unres[["Stimulus", "name", "CAS", "identifier_note"]].to_dict("records"))
    check("molecules.csv CIDs == stimuli CIDs", set(mol["CID"]) == set(st["CID"].dropna().astype(int)))
    check("CID table (source name, CAS, CID, PubChem name, SMILES) for manual review", True,
          rows=m[["Stimulus", "name", "CAS", "CID", "name_pubchem", "IsomericSMILES"]].to_dict("records"))

    import subprocess
    import pdfplumber
    poppler = subprocess.run(["pdftotext", "-v"], capture_output=True, text=True).stderr.splitlines()[0]
    report = {"archive": "delmarmol_2021", "tools": {"main.py extraction": poppler,
              "qc re-extraction": f"pdfplumber {pdfplumber.__version__}"}, "n_checks": len(checks),
              "n_failed": sum(not c["pass"] for c in checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
    print(f"{len(checks)} checks, {report['n_failed']} failed")
    for c in checks:
        if not c["pass"]:
            print("FAIL", c["check"])


if __name__ == "__main__":
    main()
