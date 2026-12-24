#!/usr/bin/env python
"""QC for ibarrasoria_2017: reconcile processed tables with the raw workbooks and the paper.

Writes qc_report.json. Deterministic (fixed random seed). Run after main.py.
Paper values are quoted from the article text (PMC5404925.1.xml, Results).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import main as M

HERE = Path(__file__).resolve().parent
SEED = 20171


def check(name, paper, archive, ok=None, note=""):
    ok = (paper == archive) if ok is None else ok
    return {"check": name, "paper_or_raw": paper, "archive": archive, "pass": bool(ok), "note": note}


def main():
    st = pd.read_csv(HERE / "stimuli.csv")
    mx = pd.read_csv(HERE / "mixtures.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    sb = pd.read_csv(HERE / "subjects.csv")
    p1 = pd.read_csv(HERE / "physiology_1.csv")
    p2 = pd.read_csv(HERE / "physiology_2.csv")
    cache = json.loads((HERE / "cids_cache.json").read_text())
    e5, e6 = M.read_expr(M.FIG5), M.read_expr(M.FIG6)
    d5, d6 = M.read_de_fig5(), M.read_de_fig6()
    out = []

    # --- counts vs paper ---
    out.append(check("n_stimuli (4 odor conditions + 2 controls)", 6, len(st)))
    out.append(check("n_odorants (Methods: heptanal, (R)-carvone, eugenol, acetophenone)", 4,
                     len(mol)))
    out.append(check("n_subjects = OR gene models in source workbooks", len(e5), len(sb)))
    out.append(check("physiology_1 rows = genes x 4 comparisons", len(e5) * 4, len(p1)))
    out.append(check("physiology_2 rows = genes x 36 animals", len(e5) * 36, len(p2)))
    out.append(check("animals per group (paper: n = 6)", 6,
                     int(p2.groupby("Stimulus")["sample"].nunique().min()),
                     ok=(p2.groupby("Stimulus")["sample"].nunique() == 6).all()))

    sig = p1[p1["padj_bh"] < 0.05]
    by = sig.groupby("Stimulus")["Subject"].nunique().to_dict()
    out.append(check("Fig 5 DE ORs, mix vs control (paper: 36 OR genes, FDR < 5%)", 36,
                     by.get("mix4_24wk", 0)))
    out.append(check("Fig 6 DE ORs, (R)-carvone (paper: 15)", 15, by.get("carvone_10wk", 0)))
    out.append(check("Fig 6 DE ORs, heptanal (paper: 20)", 20, by.get("heptanal_10wk", 0)))
    out.append(check("Fig 6 DE ORs, both (paper: 24)", 24, by.get("carvone_heptanal_10wk", 0)))
    s6 = sig[sig["Stimulus"].isin(["carvone_10wk", "heptanal_10wk", "carvone_heptanal_10wk"])]
    out.append(check("Fig 6 DE ORs in at least one condition (paper: 43)", 43, s6["Subject"].nunique()))
    # paper: "of which 32 (74.4%) are upregulated"; direction per gene taken from its significant rows
    up = s6.groupby("Subject")["log2_fold_change"].apply(lambda v: bool((v > 0).all()))
    out.append(check("Fig 6 upregulated among the 43 (paper: 32)", 32, int(up.sum())))
    sym = sb.set_index("Subject")["gene_symbol"]
    both = set(sig[sig.Stimulus == "carvone_10wk"].Subject) & set(sig[sig.Stimulus == "heptanal_10wk"].Subject)
    out.append(check("Fig 6 ORs DE with both carvone alone and heptanal alone (paper: only Olfr538)",
                     ["Olfr538"], sorted(sym[list(both)].tolist())))
    shared = set(sig[sig.Stimulus == "carvone_heptanal_10wk"].Subject) & (
        set(sig[sig.Stimulus == "carvone_10wk"].Subject) | set(sig[sig.Stimulus == "heptanal_10wk"].Subject))
    out.append(check("Fig 6 'both' DE ORs shared with single-odorant groups (paper: 15)", 15, len(shared)))

    # --- group means recomputed vs the source's *_mean columns ---
    for fig, expr, groups in (("fig5", e5, M.FIG5_GROUPS), ("fig6", e6, M.FIG6_GROUPS)):
        for g, stim in groups.items():
            src = expr.set_index("source_gene_id")[f"{g}_mean"]
            arch = p2[p2.Stimulus == stim].groupby("Subject")["normalized_expression"].mean()
            diff = float((arch - src.reindex(arch.index)).abs().max())
            out.append(check(f"{fig} {g}_mean recomputed from physiology_2 (max abs diff)", 0.0,
                             diff, ok=diff < 1e-6))

    # --- value ranges ---
    out.append(check("p_value in [0,1]", True, bool(p1.p_value.dropna().between(0, 1).all())))
    out.append(check("padj_bh in [0,1] and >= p_value", True,
                     bool(p1.padj_bh.dropna().between(0, 1).all()
                          and (p1.dropna(subset=["padj_bh"]).eval("padj_bh >= p_value - 1e-12")).all())))
    out.append(check("normalized_expression >= 0, no blanks", True,
                     bool((p2.normalized_expression >= 0).all() and p2.normalized_expression.notna().all())))
    out.append(check("|log2_fold_change| < 10", True, bool(p1.log2_fold_change.abs().max() < 10),
                     note=f"max |log2FC| = {p1.log2_fold_change.abs().max():.3f}"))
    out.append(check("blank stats only where source has 'NA'", True,
                     bool(p1.log2_fold_change.isna().sum() == (int(d5.log2FC.isna().sum())
                          + sum(int(d6[(k, 'log2FC')].isna().sum()) for k in M.FIG6_DE)))))

    # --- random spot checks against the raw workbooks ---
    rng = np.random.default_rng(SEED)
    spots = []
    for i in rng.choice(len(p1), 8, replace=False):
        r = p1.iloc[int(i)]
        if r.Stimulus == "mix4_24wk":
            src = d5.set_index("source_gene_id").loc[r.Subject]
            raw_v = (src["log2FC"], src["padj"])
        else:
            lab = {v: k for k, v in M.FIG6_DE.items()}[r.Stimulus]
            src = d6.set_index("source_gene_id").loc[r.Subject]
            raw_v = (src[(lab, "log2FC")], src[(lab, "padj")])
        ok = all((pd.isna(a) and pd.isna(b)) or a == b for a, b in zip(raw_v, (r.log2_fold_change, r.padj_bh)))
        spots.append({"table": "physiology_1", "Stimulus": r.Stimulus, "Subject": r.Subject,
                      "raw_log2FC_padj": [None if pd.isna(v) else float(v) for v in raw_v],
                      "archive_log2FC_padj": [None if pd.isna(v) else float(v) for v in (r.log2_fold_change, r.padj_bh)],
                      "pass": bool(ok)})
    inv5 = {v: k for k, v in M.FIG5_GROUPS.items()}
    inv6 = {v: k for k, v in M.FIG6_GROUPS.items()}
    for i in rng.choice(len(p2), 8, replace=False):
        r = p2.iloc[int(i)]
        fig, col = r["sample"].split("_", 1)
        expr = e5 if fig == "fig5" else e6
        raw_v = float(expr.set_index("source_gene_id").loc[r.Subject, col])
        spots.append({"table": "physiology_2", "Stimulus": r.Stimulus, "Subject": r.Subject,
                      "sample": r["sample"], "raw": raw_v, "archive": float(r.normalized_expression),
                      "pass": raw_v == float(r.normalized_expression)
                      and col.rstrip("0123456789") == (inv5 if fig == "fig5" else inv6)[r.Stimulus]})
    for i in rng.choice(len(sb), 5, replace=False):
        r = sb.iloc[int(i)]
        src = e5.set_index("source_gene_id").loc[r.Subject]
        ok = (src.gene == r.gene_symbol and int(src.start) == r.start_grcm38 and int(src.end) == r.end_grcm38
              and src.strand == r.strand and str(src.chr) == str(r.chromosome))
        spots.append({"table": "subjects", "Subject": r.Subject, "raw": [src.gene, str(src.chr), int(src.start)],
                      "archive": [r.gene_symbol, str(r.chromosome), int(r.start_grcm38)], "pass": bool(ok)})
    out.append(check("random spot checks vs raw (21 rows)", True, all(s["pass"] for s in spots)))

    # --- CID spot checks (all 4) ---
    expect_iupac = {"heptanal": "heptanal", "(R)-carvone": "(5R)-2-methyl-5-prop-1-en-2-ylcyclohex-2-en-1-one",
                    "acetophenone": "1-phenylethanone",
                    "eugenol": "2-methoxy-4-prop-2-enylphenol"}
    cid_checks = []
    for name, lk in cache["lookups"].items():
        cid = lk["cid"]
        p = cache["properties"].get(str(cid), {}) if cid else {}
        cid_checks.append({"source_name": name, "cid": cid, "via": lk["via"],
                           "iupac": p.get("IUPACName"), "smiles": p.get("IsomericSMILES"),
                           "pass": cid is not None and p.get("IUPACName") == expect_iupac[name]})
    out.append(check("all 4 CIDs match expected IUPAC names (stereo for (R)-carvone)", True,
                     all(c["pass"] for c in cid_checks)))
    out.append(check("mixture components reference molecules.csv", True,
                     bool(set(mx.CID) <= set(mol.CID))))

    report = {"archive": "ibarrasoria_2017", "all_pass": all(c["pass"] for c in out),
              "checks": out, "spot_checks": spots, "cid_checks": cid_checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    print(json.dumps({"all_pass": report["all_pass"],
                      "failed": [c for c in out if not c["pass"]]}, indent=1, default=str))


if __name__ == "__main__":
    main()
