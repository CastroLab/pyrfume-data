#!/usr/bin/env python
"""Link-only workflow for comte_2026 (STANDARDS.md §12.2).

Source data: SSR_SpicOR5_SpicOR75.xlsx in the GitHub repository named in the article's Data
availability statement, https://github.com/chemosim-lab/Data_Phero_SpicOR5-75 . The repository has
no license, so no data are committed to pyrfume-data; this script downloads the file (pinned to a
full commit SHA, sha256-verified) and builds the standard tables locally.

    python main.py [OUT_DIR]

Downloads go to $COMTE_2026_DIR (default ~/pyrfume_downloads/comte_2026/); tables are written to
OUT_DIR (default $COMTE_2026_DIR/build/). Needs network only for the one download; molecules come
from cids_cache.json (built by build_cids_cache.py), so no PubChem access. Deterministic.

Outputs (STANDARDS §§5-9):
  molecules.csv     CID, MolecularWeight, IsomericSMILES, IUPACName, name
  stimuli.csv       Stimulus (compound code + dose), CID, name, compound_code, abbreviation, CAS,
                    dose_ug_on_cartridge, solvent
  subjects.csv      Subject (receptor), gene_symbol, species, expression_system, genotype
  physiology_1.csv  per-fly SSR responses, long form (one row per stimulus x receptor x fly)
  physiology_2.csv  per stimulus x receptor x experiment summary: recomputed mean/SEM over all
                    flies plus the mean/SEM/n exactly as reported in the xlsx summary block
"""
import hashlib
import json
import math
import os
import re
import sys
import urllib.request
import warnings
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True  # keep the archive directory free of __pycache__
sys.path.insert(0, str(HERE))
from panel import CONTROLS, PANEL  # noqa: E402

REPO = "chemosim-lab/Data_Phero_SpicOR5-75"
COMMIT = "703877c36ff53be264f5933c6e456f7e3c7ff808"
RAW = {
    "SSR_SpicOR5_SpicOR75.xlsx": (
        f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/SSR_SpicOR5_SpicOR75.xlsx",
        "bd4af5100d7c59a46ad8e15df97a91972d7ef03aaf020238c8f950932d5e36c2", 110330),
}
DOWNLOAD_DIR = Path(os.environ.get("COMTE_2026_DIR", "~/pyrfume_downloads/comte_2026")).expanduser()
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Sheet -> (receptor, experiment). Note the trailing space in "Dose response OR5 " (as in source).
SHEETS = {
    "Screen panel OR5": ("SpicOR5", "screen"),
    "Dose response OR5 ": ("SpicOR5", "dose_response"),
    "Screen panel OR75": ("SpicOR75", "screen"),
    "Dose response OR75": ("SpicOR75", "dose_response"),
}
SOLVENT = "hexane"  # Methods: "All compounds tested were diluted in hexane."
SCREEN_DOSE = "10"  # screen sheets: "Tested compound (10 µg on cartridge)"; cVA is 10 ug in all sheets
EXPRESSION = "Drosophila melanogaster at1 OSNs (Or67d-GAL4; endogenous DmelOR67d replaced)"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch():
    DOWNLOAD_DIR.mkdir(parents=True, exist_ok=True)
    for name, (url, digest, size) in RAW.items():
        p = DOWNLOAD_DIR / name
        if not p.exists():
            print(f"downloading {url}")
            tmp = p.with_suffix(p.suffix + ".part")
            with urllib.request.urlopen(url, timeout=60) as r, open(tmp, "wb") as fh:
                fh.write(r.read())
            tmp.rename(p)
        got = sha256(p)
        if got != digest or p.stat().st_size != size:
            sys.exit(f"{p}: sha256 {got} / {p.stat().st_size} bytes, expected {digest} / {size} bytes")
    return DOWNLOAD_DIR / "SSR_SpicOR5_SpicOR75.xlsx"


def norm_dose(txt):
    """'0,001' -> '0.001' (source uses decimal commas)."""
    v = txt.strip().replace(",", ".")
    float(v)
    return v


def parse_label(label, experiment):
    """Source stimulus label -> (compound code, dose string or None)."""
    s = re.sub(r"\s+", " ", str(label)).strip()
    if s.lower() in ("blank", "blanc"):  # 'blanc' (French) in the screen sheets = empty cartridge
        return "blank", None
    if s.lower() == "hexane":
        return "hexane", None
    if s == "cVA":
        return "cVA", SCREEN_DOSE
    m = re.fullmatch(r"cva \((\d+) ug\)", s, re.I)
    if m:
        return "cVA", norm_dose(m[1])
    m = re.fullmatch(r"(P\d+) / (.+)", s)
    if m and experiment == "screen":
        code, abbr = m[1], m[2]
        if PANEL[code]["abbr"] != abbr:
            raise ValueError(f"label {s!r}: abbreviation differs from panel.py {PANEL[code]['abbr']!r}")
        return code, SCREEN_DOSE
    # Dose-response labels give only the panel number, e.g. ' 14 (0,001 ug)' = P14 at 1 ng.
    m = re.fullmatch(r"(\d+) \(([\d,]+) ug\)", s)
    if m and experiment == "dose_response":
        return f"P{int(m[1])}", norm_dose(m[2])
    raise ValueError(f"unparsed stimulus label {label!r}")


def stim_id(code, dose):
    return code if dose is None else f"{code}_{dose}ug"


def read_sheet(ws, receptor, experiment):
    """Return (summary rows, per-fly rows) from one sheet.

    Layout: after the header row, rows hold the summary (B label, C mean, D repeats, E SEM; M label, N..U per-fly
    values F#1..F#8, V SEM). Then blocks headed 'Fly k' in column B, with per-recording rows
    (D label, E file number, F 'Before Stim', G 'After Stim', H 'After-Before' in spikes/s).
    """
    rows = list(ws.iter_rows(min_row=1, max_col=22, values_only=True))
    head = next(i for i, r in enumerate(rows) if r[1] is not None)  # first non-empty row = header
    assert rows[head][1] in ("Tested compound (10 µg on cartridge)", "Compound"), rows[head][1]
    summary, flies, fly, genotype = [], [], None, None
    for r in rows[head + 1:]:
        b, d = r[1], r[3]
        if isinstance(b, str) and b.startswith("Fly "):
            fly = int(b.split()[1])
            genotype = re.sub(r"\s+", " ", str(d)).strip()
            assert r[4:8] == ("File Number", "Before Stim", "After Stim", "After-Before"), r[4:8]
            continue
        if fly is None:
            if b is None:
                continue
            assert r[12] == b, (r[12], b)  # left and right summary blocks list the same stimuli
            summary.append({"label": b, "mean": r[2], "n": r[3], "sem": r[4], "per_fly": list(r[13:21]),
                            "sem_right": r[21]})
        elif d is not None:
            flies.append({"label": d, "fly": fly, "genotype": genotype, "file": str(r[4]),
                          "before": r[5], "after": r[6], "net": r[7]})
    for s in summary + flies:
        s["code"], s["dose"] = parse_label(s["label"], experiment)
        s["Stimulus"], s["Subject"], s["experiment"] = stim_id(s["code"], s["dose"]), receptor, experiment
    return summary, flies


def main():
    out = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else DOWNLOAD_DIR / "build"
    xlsx = fetch()
    cache = json.loads((HERE / "cids_cache.json").read_text(encoding="utf-8"))
    with warnings.catch_warnings():
        # openpyxl drops an unreadable conditional-formatting rule; cell values are unaffected.
        warnings.simplefilter("ignore", UserWarning)
        wb = openpyxl.load_workbook(xlsx, data_only=True, read_only=False)
    assert list(wb.sheetnames) == list(SHEETS), wb.sheetnames

    summaries, flies, genotypes = [], [], {}
    for sheet, (receptor, experiment) in SHEETS.items():
        s, f = read_sheet(wb[sheet], receptor, experiment)
        summaries += s
        flies += f
        genotypes.setdefault(receptor, set()).update(x["genotype"] for x in f)

    # ---- consistency checks against the source's own formulas ----
    fly_vals = {}
    for f in flies:
        # Source formula (e.g. 'Dose response OR5 '!H31: =(G31-F31)*2): net = 2 x (after - before).
        assert f["net"] == 2 * (f["after"] - f["before"]), f
        key = (f["Subject"], f["experiment"], f["Stimulus"])
        assert f["fly"] not in fly_vals.setdefault(key, {}), ("duplicate", key, f["fly"])
        fly_vals[key][f["fly"]] = f["net"]
    # The summary block's per-fly columns F#1..F#8 are typed values, not formulas, and in a few cells
    # differ from the per-fly recording blocks. physiology_1 keeps the recording blocks (they carry
    # file numbers and before/after counts); differences are counted in physiology_2 and printed.
    diffs = {}
    for s in summaries:
        key = (s["Subject"], s["experiment"], s["Stimulus"])
        assert sorted(fly_vals[key]) == list(range(1, 9)), key
        d = [k for k in range(1, 9) if fly_vals[key][k] != s["per_fly"][k - 1]]
        diffs[key] = len(d)
        for k in d:
            print(f"note: {key} fly {k}: recording block {fly_vals[key][k]} vs summary F#{k} {s['per_fly'][k - 1]}")
    assert len(fly_vals) == len(summaries)

    # ---- stimuli ----
    stim = {}
    for s in summaries:
        code, dose = s["code"], s["dose"]
        if code == "blank":
            row = dict(CID=None, name="blank (empty stimulus cartridge)", compound_code="blank",
                       abbreviation="blank", CAS="", dose_ug_on_cartridge=None, solvent="")
        else:
            ent = PANEL.get(code) or CONTROLS[code]
            ident = ent.get("abbr", code)
            cid = cache["lookups"][ident]["cid"]
            row = dict(CID=cid, name=ent["full"], compound_code=code, abbreviation=ent.get("abbr", code),
                       CAS=ent.get("cas", ""), dose_ug_on_cartridge=None if dose is None else float(dose),
                       solvent="" if code == "hexane" else SOLVENT)
        stim[s["Stimulus"]] = row
    order = {"blank": (0, 0), "hexane": (1, 0), "cVA": (2, 0)}

    def skey(sid):
        code = sid.split("_")[0]
        dose = stim[sid]["dose_ug_on_cartridge"] or 0.0
        return order.get(code, (3, int(code[1:]) if code.startswith("P") else 0)), dose

    stimuli = pd.DataFrame([dict(Stimulus=k, **stim[k]) for k in sorted(stim, key=skey)]).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # ---- molecules (from the frozen cache only) ----
    cids = sorted({int(c) for c in stimuli["CID"].dropna()})
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids])[
        ["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]].set_index("CID").sort_index()

    # ---- subjects ----
    subjects = pd.DataFrame([
        dict(Subject=r, gene_symbol=r, species="Spodoptera picta", expression_system=EXPRESSION,
             genotype=";".join(sorted(genotypes[r])))
        for r in ("SpicOR5", "SpicOR75")]).set_index("Subject")

    # ---- physiology_1: per fly ----
    exp_order = {"screen": 0, "dose_response": 1}
    sid_rank = {k: i for i, k in enumerate(stimuli.index)}
    p1 = pd.DataFrame([{
        "Stimulus": f["Stimulus"], "Subject": f["Subject"], "experiment": f["experiment"], "fly": f["fly"],
        "fly_id": f"{f['Subject']}_{f['experiment']}_F{f['fly']}", "recording_file": f["file"],
        "before_stim_raw": f["before"], "after_stim_raw": f["after"], "net_firing_rate_Hz": f["net"],
    } for f in flies])
    p1 = p1.sort_values(["Subject", "experiment", "Stimulus", "fly"],
                        key=lambda c: c.map(exp_order) if c.name == "experiment" else
                        (c.map(sid_rank) if c.name == "Stimulus" else c)).set_index("Stimulus")

    # ---- physiology_2: summary ----
    rows = []
    for s in summaries:
        v = [fly_vals[(s["Subject"], s["experiment"], s["Stimulus"])][k] for k in range(1, 9)]
        n = len(v)
        mean = sum(v) / n
        sd = math.sqrt(sum((x - mean) ** 2 for x in v) / (n - 1))
        rows.append({
            "Stimulus": s["Stimulus"], "Subject": s["Subject"], "experiment": s["experiment"], "n_flies": n,
            "mean_net_firing_rate_Hz": mean, "sem_net_firing_rate_Hz": sd / math.sqrt(n),
            "source_mean_net_firing_rate_Hz": s["mean"], "source_sem_net_firing_rate_Hz": s["sem"],
            "source_n_reported": s["n"],
            "n_flies_differing_from_source_summary": diffs[(s["Subject"], s["experiment"], s["Stimulus"])],
        })
    p2 = pd.DataFrame(rows)
    p2 = p2.sort_values(["Subject", "experiment", "Stimulus"],
                        key=lambda c: c.map(exp_order) if c.name == "experiment" else
                        (c.map(sid_rank) if c.name == "Stimulus" else c)).set_index("Stimulus")

    out.mkdir(parents=True, exist_ok=True)
    molecules.to_csv(out / "molecules.csv", **CSV_KW)
    stimuli.to_csv(out / "stimuli.csv", **CSV_KW)
    subjects.to_csv(out / "subjects.csv", **CSV_KW)
    p1.to_csv(out / "physiology_1.csv", **CSV_KW)
    p2.to_csv(out / "physiology_2.csv", **CSV_KW)
    print(f"wrote {out}: {len(molecules)} molecules, {len(stimuli)} stimuli, {len(subjects)} subjects, "
          f"{len(p1)} per-fly rows, {len(p2)} summary rows")


if __name__ == "__main__":
    main()
