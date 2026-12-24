#!/usr/bin/env python
"""QC for villiere_2019: counts vs article/Zenodo description, spot checks of processed rows against
the raw xlsx read independently with openpyxl (cell by cell), value ranges. Writes qc_report.json.

Run after main.py. Deterministic (fixed random seed). Offline.
"""
import json
import random
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
XLSX = HERE / "Dataset.characterization.flavor.wines_Zenodo_06April2018.xlsx"
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


def main():
    rd = lambda n, **k: pd.read_csv(HERE / n, keep_default_na=False, na_values=[""], **k)  # noqa: E731
    st, mol, mx, sb = rd("stimuli.csv"), rd("molecules.csv"), rd("mixtures.csv"), rd("subjects.csv")
    b1, b2, p1 = rd("behavior_1.csv"), rd("behavior_2.csv"), rd("physicochemical_1.csv")
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    ws = {n: list(wb[n].iter_rows(values_only=True)) for n in wb.sheetnames}

    # ---- counts vs article (Data in Brief 24:103725) and Zenodo description
    wines = st[st.stimulus_type == "wine"]
    zones = st[st.stimulus_type == "gco_odorant_zone"]
    check("n_wines", len(wines) == 16, f"archive {len(wines)} vs article 16 (8 PN + 8 CF)")
    check("n_grape_varieties", wines.grape_variety.value_counts().to_dict() == {"Pinot Noir": 8, "Cabernet Franc": 8},
          wines.grape_variety.value_counts().to_dict())
    check("n_sensory_descriptors", b1.descriptor.nunique() == 33, f"archive {b1.descriptor.nunique()} vs article Table 2: 33")
    check("n_panelists", b1.Subject.nunique() == 16, f"archive {b1.Subject.nunique()} vs article: 16 trained panelists")
    reps = b1.groupby("modality").rep.max().to_dict()
    check("repetitions", reps == {"orthonasal": 3, "retronasal": 2}, f"archive {reps} vs article: 3 ortho, 2 retro")
    n_cols = {"orthonasal": 1584, "retronasal": 1056}
    got = (b1.groupby("modality").size() // 16).to_dict()
    check("sensory_columns", got == n_cols, f"archive conditions {got} vs Zenodo description {n_cols} (2640 total)")
    check("n_behavior_1_rows", len(b1) == 16 * 2640, f"{len(b1)} = 16 wines x 2640 conditions")
    check("n_gco_judges", b2.Subject.nunique() == 8, f"archive {b2.Subject.nunique()} vs article: 8 experienced judges")
    check("n_gco_zones", len(zones) == 81, f"archive {len(zones)} vs Zenodo description: 81 odor-active compounds (729 columns = 81 x 9)")
    ident = zones.identification.value_counts().to_dict()
    check("gco_zone_kinds", ident.get("unidentified", 0) == 34,
          f"{ident}; article/Zenodo: 34 zones named by apex index; List_GC-MS-O names 49 CAS-identified compounds")
    check("n_behavior_2_rows", len(b2) == 81 * 16 * 8, f"{len(b2)} = 81 zones x 16 wines x 8 judges")
    check("n_vocs", p1.CAS.nunique() == 45 and len(p1) == 720, f"{p1.CAS.nunique()} VOCs (article Table 3: 45), {len(p1)} rows")

    # GC-O detections: totals vs the source Number_of_detection columns (read independently)
    g = ws["GC-MS-O"]
    hdr = g[0]
    ndet_cols = [i for i, h in enumerate(hdr) if h and h.endswith("_Number_of_detection")]
    src_total = sum(int(r[i]) for r in g[1:17] for i in ndet_cols)
    check("gco_total_detections", int(b2.detected.sum()) == src_total,
          f"archive {int(b2.detected.sum())} vs source sum of Number_of_detection {src_total}")

    # ---- spot checks against raw cells
    rng = random.Random(20191103)
    sens = ws["Sensory_descriptive_analysis"]
    shdr = sens[0]
    wrow = {r[0]: r for r in sens[1:17]}
    for _ in range(8):
        r = b1.iloc[rng.randrange(len(b1))]
        mod = {"orthonasal": "ortho", "retronasal": "retro"}[r.modality]
        tok = r.descriptor.title().replace(" ", "")
        col = f"Senso_{mod}_{r.Subject[4:]}_{tok}_r{r.rep}"
        src = wrow[r.Stimulus][shdr.index(col)]
        check("spot_behavior_1", float(src) == r.intensity_0_10, f"{r.Stimulus} {col}: raw {src} vs archive {r.intensity_0_10}")
    nz = b1[b1.intensity_0_10 > 0]  # most ratings are 0; check non-zero ones too
    for _ in range(6):
        r = nz.iloc[rng.randrange(len(nz))]
        mod = {"orthonasal": "ortho", "retronasal": "retro"}[r.modality]
        col = f"Senso_{mod}_{r.Subject[4:]}_{r.descriptor.title().replace(' ', '')}_r{r.rep}"
        src = wrow[r.Stimulus][shdr.index(col)]
        check("spot_behavior_1_nonzero", float(src) == r.intensity_0_10, f"{r.Stimulus} {col}: raw {src} vs archive {r.intensity_0_10}")
    check("share_zero_ratings", True, f"{(b1.intensity_0_10 == 0).mean():.3f} of ratings are 0 (descriptor not perceived)")
    grow = {r[0]: r for r in g[1:17]}
    for _ in range(8):
        r = b2.iloc[rng.randrange(len(b2))]
        key = zones.set_index("Stimulus").loc[r.Stimulus, "source_id"]
        col = f"{key}_Odor_descriptor_{r.Subject[4:]}"
        src = grow[r.Wine][hdr.index(col)]
        ok = (src is None and not r.detected) or (src is not None and r.detected and src.strip() == r.raw_odor_descriptor)
        check("spot_behavior_2", ok, f"{r.Wine} {col}: raw {src!r} vs archive detected={r.detected} {r.raw_odor_descriptor!r}")
    # also spot-check detected rows specifically (most rows are non-detections)
    det = b2[b2.detected]
    for _ in range(5):
        r = det.iloc[rng.randrange(len(det))]
        key = zones.set_index("Stimulus").loc[r.Stimulus, "source_id"]
        col = f"{key}_Odor_descriptor_{r.Subject[4:]}"
        src = grow[r.Wine][hdr.index(col)]
        check("spot_behavior_2_detected", src is not None and src.strip() == r.raw_odor_descriptor,
              f"{r.Wine} {col}: raw {src!r} vs archive {r.raw_odor_descriptor!r}")
    v = ws["VOC_quantification"]
    vrow = {r[0]: r for r in v[3:19]}
    for _ in range(8):
        r = p1.iloc[rng.randrange(len(p1))]
        j = [str(x) for x in v[0]].index(r.CAS) if r.CAS in [str(x) for x in v[0]] else None
        if j is None:  # source header spelled differently (should not happen: all 45 headers are valid CAS)
            check("spot_physicochemical_1", False, f"{r.CAS} not in header")
            continue
        src = vrow[r.Stimulus][j]
        check("spot_physicochemical_1", float(src) == r.concentration_ug_L_headspace and int(v[1][j]) == r.quant_ion_mz,
              f"{r.Stimulus} {r.CAS} ({r.compound}): raw {src} ug/L, ion {v[1][j]} vs archive "
              f"{r.concentration_ug_L_headspace}, ion {r.quant_ion_mz}")
    fac = {r[0]: r for r in ws["Experimental _factors"][1:17]}
    for w in rng.sample(sorted(fac), 5):
        a = wines.set_index("Stimulus").loc[w]
        s = fac[w]
        check("spot_stimuli_wine", (a.grape_variety, int(a.vintage), a.pdo) == (s[1], int(s[2]), s[3].strip()),
              f"{w}: raw {s[1:]} vs archive {(a.grape_variety, int(a.vintage), a.pdo)}")

    # ---- article Table 4 vs archive LRIs (independent spot values quoted from the article text)
    t4 = {"GCO_431-03-8": 979, "GCO_24683-00-9": 1540, "GCO_3268-49-3": 1470, "GCO_108-39-4|106-44-5": 2080,
          "GCO_123-07-9|620-17-7": 2179, "GCO_74-93-1": 700}
    zl = zones.set_index("Stimulus")
    for sid, lri in t4.items():
        got = zl.lri_apex.get(sid)
        check("lri_vs_article_table4", got == lri, f"{sid}: article {lri} vs archive {got}")

    # ---- ranges and units
    check("intensity_range", b1.intensity_0_10.between(0, 10).all(),
          f"min {b1.intensity_0_10.min()}, max {b1.intensity_0_10.max()} (article: 14 cm line scale -> 0-10)")
    check("concentration_positive", (p1.concentration_ug_L_headspace > 0).all(),
          f"min {p1.concentration_ug_L_headspace.min()}, max {p1.concentration_ug_L_headspace.max()} ug/L headspace")
    check("no_missing_values", b1.intensity_0_10.notna().all() and p1.concentration_ug_L_headspace.notna().all(), "")
    check("descriptor_blank_iff_not_detected", (b2.odor_descriptor.isna() == ~b2.detected).all(), "")

    # ---- molecules
    cids = set(mol.CID)
    used = set(st.CID.dropna().astype(int)) | set(mx.CID.dropna().astype(int)) | set(p1.CID.dropna().astype(int))
    check("molecules_equal_used", cids == used, f"{len(cids)} molecules; used by stimuli/mixtures/VOC table {len(used)}")
    check("all_voc_resolved", p1.CID.notna().all(), f"{p1.CID.isna().sum()} VOC rows without CID")
    names = mol.set_index("CID").name.to_dict()
    pairs = sorted({(int(c), n) for c, n in zip(p1.CID, p1.compound)} |
                   {(int(c), n) for c, n in zip(st.CID, st.name) if pd.notna(c)} |
                   {(int(c), n) for c, n in zip(mx.CID, mx.name) if pd.notna(c)})
    check("cid_name_table", True, "; ".join(f"{c} {n} -> {names[c]}" for c, n in pairs))
    check("subjects", len(sb) == 24, f"{len(sb)} = 16 panelists + 8 GC-O judges")

    rep = {"archive": HERE.name, "all_pass": all(c["pass"] for c in checks), "n_checks": len(checks), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: rep[k] for k in ("all_pass", "n_checks")}))
    for c in checks:
        if not c["pass"]:
            print("FAIL", c)


if __name__ == "__main__":
    main()
