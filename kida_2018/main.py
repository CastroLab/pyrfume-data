#!/usr/bin/env python
"""Processing workflow for kida_2018.

Kida H, Fukutani Y, Mainland JD, et al. (2018) Vapor detection and discrimination with a panel
of odorant receptors. Nat Commun 9:4556. doi:10.1038/s41467-018-06806-w (CC BY 4.0).

Regenerates every [processed] file in manifest.toml from the [raw] Supplementary Data workbooks.
Deterministic and offline: molecules come from cids_cache.json (built by build_cids_cache.py with
the offline PubChem bulk resolver). See STANDARDS.md §10.

Supplementary file map (from the article's "Description of Additional Supplementary Files",
41467_2018_6806_MOESM2_ESM.docx): MOESM3 = Suppl. Data 1, MOESM4 = SD2, MOESM5 = SD3, MOESM6 = SD4,
MOESM7 = SD5, MOESM8 = SD6, MOESM9 = SD7, MOESM10 = SD8, MOESM11 = SD9, MOESM12 = SD10,
MOESM13 = SD11.
"""
import json
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

SD1 = "41467_2018_6806_MOESM3_ESM.xlsx"   # Dual-Glo luciferase, liquid, 0/1/10/100 uM, triplicate
SD2 = "41467_2018_6806_MOESM4_ESM.xlsx"   # GloSensor, liquid 50 uM, time courses (mean, s.e.m.)
SD3 = "41467_2018_6806_MOESM5_ESM.xlsx"   # GloSensor, vapor, 7 odorants x 6 dilutions
SD5 = "41467_2018_6806_MOESM7_ESM.xlsx"   # GloSensor, vapor 10^-2, AC and EG analogs
SD9 = "41467_2018_6806_MOESM11_ESM.xlsx"  # GloSensor, vapor 10^-2, +/- Ces1d co-expression

# Odorants. code = the paper's abbreviation (Fig. 1a, Fig. 6, Suppl. Fig. 25), except BeA
# (benzyl acetate): Suppl. Data 9 labels it "BA", which in Suppl. Data 5 means benzaldehyde;
# Suppl. Data 10 labels it "BeA", which we adopt to keep codes unique.
# name = the paper's own spelling; it is the key into cids_cache.json["lookups"].
ODORANTS = {
    "AC": "acetophenone",
    "CH": "cyclohexanone",
    "EG": "eugenol",
    "HP": "heptanal",
    "2H": "2-heptanone",
    "MB": "methyl benzoate",
    "AA": "N-amyl acetate",
    "MAC": "4-methyl acetophenone",
    "PP": "propiophenone",
    "BA": "benzaldehyde",
    "HAC": "2-hydroxy acetophenone",
    "MS": "methyl salicylate",
    "ME": "menthone",
    "MMP": "2-methoxy-4-methyl phenol",
    "GU": "guaiacol",
    "MIEG": "methyl isoeugenol",
    "MEG": "methyl eugenol",
    "EGA": "eugenol acetate",
    "EV": "ethyl vanillin",
    "BeA": "benzyl acetate",
}
# Suppl. Data 1 sheet names -> code
SD1_SHEETS = {"acetophenone": "AC", "cyclohexanone": "CH", "Eugenol": "EG", "heptanal": "HP",
              "2-heptanone": "2H", "methyl benzoate": "MB", "N-amyl acetate": "AA"}
# Estimated saturated vapor concentration of the undiluted odorant [ppm], Supplementary Table 1
# (SI PDF 41467_2018_6806_MOESM1_ESM.pdf p. 29; the table is an image, so values are transcribed).
SAT_VAPOR_PPM = {"AC": 522, "CH": 6579, "EG": 29.1, "HP": 4631, "2H": 5066, "MB": 500, "AA": 4605}

# Suppl. Data 3 block labels -> log10 dilution (v/v in mineral oil); "10^-∞" is mineral oil alone.
DILUTIONS = {"10^0": 0, "10^-2": -2, "10^-4": -4, "10^-6": -6, "10^-8": -8, "10^-∞": None}

# Suppl. Data 9 block labels -> (odorant code, Ces1d co-expressed).
# "EG_+Ces1d" is the Ces1d counterpart of eugenol acetate (EGA), not eugenol: Suppl. Data 10 compares
# OR-only vs Ces1d only for eugenol acetate, benzyl acetate and N-amyl acetate; Suppl. Fig. 26B plots
# "eugenol acetate + ces1d"; and normalized AUC (sum - 20) of Olfr979 in this block vs block "EGA"
# gives the 2.8-fold change quoted in the Results. Treated as a label typo in the source.
SD9_BLOCKS = {"EGA": ("EGA", False), "EG_+Ces1d": ("EGA", True), "BA": ("BeA", False),
              "BA+Ces1d": ("BeA", True), "NAA": ("AA", False), "NAA + Ces1d": ("AA", True)}

# GloSensor receptor labels carry the common alias in parentheses: Olfr2(I7), Olfr73(MOR-EG),
# Olfr124(SR1), Olfr160(M72). pCI is the empty-vector control.
VECTOR = "pCI"

# Suppl. Data 1, acetophenone sheet: "Olf1079'" is a typo for Olfr1079' (every other entry uses the
# Olfr prefix and Olfr1079' is listed on the next row of the same sheet).
SD1_NAME_FIX = {"Olf1079'": "Olfr1079'"}


def stim_liquid(code, uM, solvent):
    return f"{code}_liq_{uM:g}uM_{solvent}"


def stim_vapor(code, log10):
    return f"{code}_vap_1e{log10}"


BLANK_CD293 = "blank_liq_cd293"
BLANK_MO = "blank_vap_mineral_oil"


def receptor_symbol(raw):
    """Source receptor label -> (Subject, alias). Strips the trailing prime used in Suppl. Data 1
    (meaning not documented by the source) and the parenthesised alias used in the GloSensor data."""
    s = SD1_NAME_FIX.get(raw, raw).strip()
    m = re.match(r"^(Olfr\d+)'?(?:\((.*)\))?$", s)
    if m:
        return m.group(1), (m.group(2) or None)
    if s == VECTOR:
        return VECTOR, None
    raise ValueError(f"unexpected receptor label {raw!r}")


def load_sheets(path):
    wb = openpyxl.load_workbook(HERE / path, read_only=True, data_only=True)
    out = {ws.title: [list(r) for r in ws.iter_rows(values_only=True)] for ws in wb.worksheets}
    wb.close()
    return out


# ---------------------------------------------------------------- Suppl. Data 1 (luciferase)
def parse_sd1():
    rows = []
    for sheet, grid in load_sheets(SD1).items():
        code = SD1_SHEETS[sheet]
        hdr = grid[0]
        assert hdr[0] == "raw data" and [str(h) for h in hdr[1:13]] == \
            ["0 uM"] * 3 + ["1 uM"] * 3 + ["10 uM"] * 3 + ["100 uM"] * 3, (sheet, hdr[:13])
        entry = 0
        for r in grid[1:]:
            if r[0] is None:
                # trailing rows hold only '#DIV/0!' in the source's derived fold-change columns
                assert all(v is None for v in r[1:13]), (sheet, r[:13])
                continue
            entry += 1
            raw_name = str(r[0]).strip()
            subj, _ = receptor_symbol(raw_name)
            for j in range(12):
                conc = [0, 1, 10, 100][j // 3]
                val = r[1 + j]
                assert isinstance(val, (int, float)), (sheet, raw_name, j, val)
                rows.append({
                    "Stimulus": BLANK_CD293 if conc == 0 else stim_liquid(code, conc, "cd293"),
                    "Subject": subj,
                    "raw_receptor_label": raw_name,
                    "odorant_sheet": code,
                    "entry": entry,
                    "concentration_uM": conc,
                    "rep": j % 3 + 1,
                    "luc_firefly_per_renilla": float(val),
                })
    df = pd.DataFrame(rows)
    order = list(ODORANTS)
    df["_o"] = df["odorant_sheet"].map(order.index)
    df = df.sort_values(["_o", "entry", "concentration_uM", "rep"]).drop(columns="_o")
    return df


# ---------------------------------------------------------------- GloSensor time courses
def parse_traces(grid):
    """Parse one GloSensor sheet: blocks of 20 time points (0..1710 s) with a label above column 1
    of the block; receptor labels in column B; a mean section followed by an 's.e.m.' section.
    Returns long-form rows (block_label, receptor_label, time_s, mean, sem)."""
    grid = [list(r) + [None] * (200 - len(r)) for r in grid]
    sem_row = [i for i, r in enumerate(grid) if isinstance(r[0], str) and r[0].strip().lower().startswith("s.e.m")]
    assert len(sem_row) == 1, sem_row
    sem_row = sem_row[0]
    # header row of the mean section: the first row whose time cells (0, 90, ...) are present
    hdr_i = next(i for i, r in enumerate(grid) if r[2] == 0 and r[3] == 90)
    hdr = grid[hdr_i]
    blocks = []
    for c, v in enumerate(hdr):
        if c >= 1 and isinstance(v, str) and v.strip() and hdr[c + 1] == 0:
            times = hdr[c + 1:c + 21]
            assert times == list(range(0, 1800, 90)), (v, times)
            blocks.append((v, c))
    sem_hdr = grid[sem_row]
    for _, c in blocks:  # the s.e.m. section uses the same column layout
        assert sem_hdr[c + 1:c + 21] == list(range(0, 1800, 90)), (c, sem_hdr[c + 1:c + 21])

    def section(lo, hi):
        out = {}
        for r in grid[lo:hi]:
            if isinstance(r[1], str) and r[1].strip():
                assert r[1] not in out, r[1]
                out[r[1].strip()] = r
        return out

    mean = section(hdr_i + 1, sem_row)
    sem = section(sem_row + 1, len(grid))
    assert list(mean) == list(sem), (list(mean), list(sem))
    assert len(mean) == 32, len(mean)
    rows = []
    for label, c in blocks:
        for rec in mean:
            for k in range(20):
                m, s = mean[rec][c + 1 + k], sem[rec][c + 1 + k]
                rows.append((label, rec, 90 * k,
                             float(m) if m is not None else np.nan,
                             float(s) if s is not None else np.nan))
    return rows


def trace_frame(rows, extra):
    df = pd.DataFrame(rows, columns=["block", "raw_receptor_label", "time_s",
                                     "luminescence_norm_mean", "luminescence_norm_sem"])
    df["Subject"] = df["raw_receptor_label"].map(lambda x: receptor_symbol(x)[0])
    for k, f in extra.items():
        df[k] = df.apply(f, axis=1)
    return df


def parse_sd2():
    (grid,) = load_sheets(SD2).values()
    df = trace_frame(parse_traces(grid), {"Stimulus": lambda r: stim_liquid(r["block"], 50, "hbss")})
    assert set(df["block"]) == set(SD1_SHEETS.values())
    cols = ["Stimulus", "Subject", "raw_receptor_label", "time_s", "luminescence_norm_mean",
            "luminescence_norm_sem"]
    return df[cols]


def parse_sd3():
    out = []
    for sheet, grid in load_sheets(SD3).items():
        assert sheet in SD1_SHEETS.values(), sheet
        df = trace_frame(parse_traces(grid), {})
        assert set(df["block"]) == set(DILUTIONS), set(df["block"])
        df["odorant_sheet"] = sheet
        df["dilution_log10_v_v"] = df["block"].map(DILUTIONS).astype("Int64")
        df["Stimulus"] = [BLANK_MO if DILUTIONS[b] is None else stim_vapor(sheet, DILUTIONS[b])
                          for b in df["block"]]
        out.append(df)
    df = pd.concat(out, ignore_index=True)
    cols = ["Stimulus", "Subject", "raw_receptor_label", "odorant_sheet", "dilution_log10_v_v",
            "time_s", "luminescence_norm_mean", "luminescence_norm_sem"]
    return df[cols]


def parse_sd5():
    out = []
    for sheet, grid in load_sheets(SD5).items():
        df = trace_frame(parse_traces(grid), {})
        assert set(df["block"]) <= set(ODORANTS), set(df["block"])
        df["experiment"] = {"AC analogous": "AC_analogs", "EG analogous": "EG_analogs"}[sheet]
        df["Stimulus"] = df["block"].map(lambda b: stim_vapor(b, -2))
        out.append(df)
    df = pd.concat(out, ignore_index=True)
    cols = ["Stimulus", "Subject", "raw_receptor_label", "experiment", "time_s",
            "luminescence_norm_mean", "luminescence_norm_sem"]
    return df[cols]


def parse_sd9():
    (grid,) = load_sheets(SD9).values()
    df = trace_frame(parse_traces(grid), {})
    assert set(df["block"]) == set(SD9_BLOCKS), set(df["block"])
    df["Stimulus"] = df["block"].map(lambda b: stim_vapor(SD9_BLOCKS[b][0], -2))
    df["ces1d_coexpressed"] = df["block"].map(lambda b: SD9_BLOCKS[b][1])
    df = df.rename(columns={"block": "raw_condition_label"})
    cols = ["Stimulus", "Subject", "raw_receptor_label", "ces1d_coexpressed", "raw_condition_label",
            "time_s", "luminescence_norm_mean", "luminescence_norm_sem"]
    return df[cols]


# ---------------------------------------------------------------- tables
def molecules_and_cids():
    cache = json.loads(CACHE.read_text())
    assert cache["resolver"] == "pubchem_bulk"
    cid = {code: cache["lookups"][name]["cid"] for code, name in ODORANTS.items()}
    used = sorted({c for c in cid.values() if c is not None})
    mol = pd.DataFrame([cache["properties"][str(c)] for c in used])
    mol = mol[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]].set_index("CID")
    return mol.sort_index(), cid


def stimuli_table(cid, used):
    recs = []

    def add(stim, code, phase, conc_uM=None, dil=None, solvent=None):
        recs.append({
            "Stimulus": stim,
            "CID": cid.get(code) if code else None,
            "name": ODORANTS[code] if code else {"cd293": "no odor (CD293 medium alone)",
                                                 "mineral oil": "no odor (mineral oil alone)"}[solvent],
            "abbreviation": code,
            "phase": phase,
            "concentration_uM": conc_uM,
            "dilution_log10_v_v": dil,
            "solvent": solvent,
            "sat_vapor_ppm_undiluted": SAT_VAPOR_PPM.get(code) if phase == "vapor" else None,
        })

    add(BLANK_CD293, None, "liquid", 0, None, "cd293")
    add(BLANK_MO, None, "vapor", None, None, "mineral oil")
    for code in ODORANTS:
        for uM in (1, 10, 100):
            add(stim_liquid(code, uM, "cd293"), code, "liquid", uM, None, "cd293")
        add(stim_liquid(code, 50, "hbss"), code, "liquid", 50, None, "hbss")
        for d in (0, -2, -4, -6, -8):
            # 10^0 = undiluted odorant: no solvent
            add(stim_vapor(code, d), code, "vapor", None, d, None if d == 0 else "mineral oil")
    st = pd.DataFrame(recs)
    st = st[st["Stimulus"].isin(used)].copy()
    st["CID"] = st["CID"].astype("Int64")
    st["concentration_uM"] = st["concentration_uM"].astype("Float64")
    st["dilution_log10_v_v"] = st["dilution_log10_v_v"].astype("Int64")
    st["sat_vapor_ppm_undiluted"] = st["sat_vapor_ppm_undiluted"].astype("Float64")
    return st.set_index("Stimulus").sort_index()


def subjects_table(tables):
    aliases = {}
    for t in tables:
        for lab in t["raw_receptor_label"].unique():
            s, a = receptor_symbol(lab)
            if a:
                aliases.setdefault(s, set()).add(a)
            else:
                aliases.setdefault(s, set())
    recs = []
    for s, al in aliases.items():
        is_vec = s == VECTOR
        recs.append({
            "Subject": s,
            "gene_symbol": None if is_vec else s,
            "species": None if is_vec else "Mus musculus",
            "target_type": "empty vector control (pCI)" if is_vec else "olfactory receptor",
            # source writes MOR-EG in traces and mOR-EG in the statistics workbooks/paper text
            "alias": ";".join(sorted(al)) if al else None,
            "construct": "pCI, empty vector" if is_vec else "Rho-tag (first 20 aa of human rhodopsin) N-terminal, pCI vector",
        })
    sb = pd.DataFrame(recs)
    sb["_k"] = sb["Subject"].map(lambda s: (1, 0) if s == VECTOR else (0, int(s[4:])))
    return sb.sort_values("_k").drop(columns="_k").set_index("Subject")


def main():
    p1 = parse_sd1()
    p2 = parse_sd2()
    p3 = parse_sd3()
    p4 = parse_sd5()
    p5 = parse_sd9()
    tables = [p1, p2, p3, p4, p5]
    keys = {2: ["Stimulus", "Subject", "time_s"],
            3: ["Stimulus", "odorant_sheet", "Subject", "time_s"],
            4: ["Stimulus", "experiment", "Subject", "time_s"],
            5: ["Stimulus", "ces1d_coexpressed", "Subject", "time_s"]}
    for i, k in keys.items():
        tables[i - 1].sort_values(k, inplace=True, kind="mergesort")
    used = set().union(*[set(t["Stimulus"]) for t in tables])

    molecules, cid = molecules_and_cids()
    stimuli = stimuli_table(cid, used)
    assert set(stimuli.index) == used, used - set(stimuli.index)
    subjects = subjects_table(tables)
    # Keep only molecules actually referenced by a stimulus
    molecules = molecules.loc[sorted(set(stimuli["CID"].dropna().astype(int)))]

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    for i, t in enumerate(tables, 1):
        t.set_index("Stimulus").to_csv(HERE / f"physiology_{i}.csv", **CSV_KW)


if __name__ == "__main__":
    main()
