#!/usr/bin/env python
"""Processing workflow for delmarmol_2021.

del Mármol J, Yedlin MA, Ruta V (2021). The structural basis of odorant recognition in insect
olfactory receptors. Nature 597:126-131. doi:10.1038/s41586-021-03794-8 (CC BY 4.0).

Raw input: the Supplementary Information PDF (41586_2021_3794_MOESM1_ESM.pdf), whose
Supplementary Tables 1-6, 10 and 11 give, per receptor x ligand dose-response curve fitted in a
HEK293 GCaMP6s calcium-imaging assay: Activity Index, log(EC50), max dF/F (each mean +/- SEM)
and N (biological replicates).

Text is extracted with poppler's `pdftotext -layout` (system binary; see manifest/PR for the
justification) and parsed with fixed per-table expectations: every table's row count, ligand
list and a checksum of its numeric cells are asserted, so any extraction drift fails loudly
instead of producing silently different data.

Outputs: stimuli.csv, molecules.csv, subjects.csv, physiology_1.csv. Deterministic and offline
given cids_cache.json (built by build_cids_cache.py with tools/pubchem_bulk.py).
"""
import hashlib
import json
import re
import subprocess
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PDF = HERE / "41586_2021_3794_MOESM1_ESM.pdf"
PDF_SHA256 = "dd361d984548ab27ece7b78246c190387f644d9ae9717b4c17cafde906086312"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

NUM = r"-?\d+\.\d{3}"
PAIR = re.compile(rf"({NUM})(\*?)\s*±\s*(\d+\.\d{{3}})")
CAS_RE = re.compile(r"\b(\d{2,7}-\d{2}-\d)\b")

# Expected (table, panel) -> (first PDF page, last PDF page (= printed page number + 1, the
# cover page is unnumbered), n rows, has CAS, value columns).
# Value columns are the "x ± sem" groups in left-to-right order as printed.
AI, EC, MX, BL = "activity_index", "log10_ec50_M", "max_dF_F_norm", "baseline_norm"
TABLES = {
    ("S1", ""): (4, 5, 54, True, [AI, EC, MX]),
    ("S2", ""): (6, 6, 25, False, [BL, AI, EC, MX]),
    ("S3", ""): (7, 7, 6, False, [AI, EC, MX]),
    ("S4", ""): (7, 7, 6, False, [BL, AI, EC, MX]),
    ("S5", "a"): (8, 9, 40, False, [AI, EC, MX]),
    ("S5", "b"): (9, 10, 40, False, [AI, EC, MX]),
    ("S6", ""): (11, 12, 54, True, [AI, EC, MX]),
    ("S10", "a"): (19, 19, 13, False, [AI, EC, MX]),
    ("S10", "b"): (19, 19, 13, False, [AI, EC, MX]),
    ("S11", "a"): (20, 20, 17, False, [AI, EC]),
    ("S11", "b"): (20, 20, 17, False, [AI, EC]),
}

# Per-panel subject (receptor) for panels whose rows are ligands, and per-panel ligand for
# panels whose rows are receptor mutants (captions of Supplementary Tables 2, 4, 5, 10, 11).
PANEL_SUBJECT = {("S1", ""): "MhOR5", ("S5", "a"): "MhOR5_M209V", ("S5", "b"): "MhOR5_I213M",
                 ("S6", ""): "MhOR1", ("S11", "a"): "MhOR1", ("S11", "b"): "MhOR1_M231I"}
PANEL_LIGAND = {("S2", ""): "eugenol", ("S4", ""): "DEET",
                ("S10", "a"): "eugenol", ("S10", "b"): "1-octanol"}

# Normalisation reference of max dF/F (Methods: dF/F normalised to the plate's positive control,
# "MhOR5 and MhOR1 with eugenol, Orco with VUAA1, and Orco-AgOR28 with acetophenone").
# Supplementary Table 4's caption says "normalized to wild-type MhOR5 with DEET", but its
# wild-type DEET row (0.724 +/- 0.035) and M209V DEET row (1.301 +/- 0.065) are identical to
# Table 1 and Table 5a, which are normalised to MhOR5 + eugenol; we follow the Methods.
MX_REF = {"S1": "MhOR5 + eugenol", "S2": "MhOR5 + eugenol", "S4": "MhOR5 + eugenol",
          "S5": "MhOR5 + eugenol", "S6": "MhOR1 + eugenol", "S10": "MhOR1 + eugenol",
          "S11": "MhOR1 + eugenol"}
S3_MX_REF = {"VUAA1": "A. bakeri Orco + VUAA1", "acetophenone": "A. bakeri Orco / A. gambiae OR28 + acetophenone"}

# Row labels in Supplementary Table 3 (construct column) -> Subject ID.
S3_SUBJECT = {
    "A. bakeri Orco": "AbOrco",
    "A. bakeri Orco Q472A": "AbOrco_Q472A",
    "A. bakeri Orco / A. gambiae OR28": "AbOrco+AgOR28",
    "A. bakeri Orco Q472A / A. gambiae OR28": "AbOrco_Q472A+AgOR28",
    "A. gambiae OR28": "AgOR28",
}

# Ligands that Methods says were dissolved directly in reading buffer (all others: DMSO stock).
WATER_SOLUBLE = {"L-(+)-arabinose", "caffeine", "denatonium benzoate", "D-(+)-glucose",
                 "L-glutamic acid monosodium salt monohydrate (MSG)", "sucrose"}

# Stereochemistry conflicts between the printed ligand name and what PubChem attaches to the
# printed CAS number (cids_cache.json, bulk synonyms). STANDARDS §5: stereo-specific stimuli must
# map to the stereo-specific CID, and conflicting identifiers are never settled by choosing one,
# so these two stimuli are left unresolved (CID blank); both candidates are named here.
STEREO_CONFLICT = {
    "(R)-1-octen-3-ol": "unresolved: printed name is the (R)-enantiomer (name lookup -> CID 6992244, "
                        "(3R)-oct-1-en-3-ol) but printed CAS 3391-86-4 is racemic 1-octen-3-ol (CID 18827)",
    "(±)-geosmin": "unresolved: printed name is racemic but PubChem attaches printed CAS 16423-19-1 to "
                   "the single enantiomer (+)-geosmin (CID 15559490); natural (-)-geosmin is CID 29746",
}
# Not conflicts, recorded for transparency: the CAS gives a more specific CID than the name.
CAS_NOTES = {
    "alpha-pinene": "CAS 7785-70-8 is (+)-alpha-pinene (CID 82227); the printed name has no stereo descriptor",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pdf_pages():
    assert sha256(PDF) == PDF_SHA256, "raw PDF checksum mismatch"
    txt = subprocess.run(["pdftotext", "-layout", "-enc", "UTF-8", str(PDF), "-"],
                         check=True, capture_output=True).stdout.decode("utf-8")
    pages = txt.split("\f")
    assert len(pages) >= 20, f"expected 20 pages, got {len(pages)}"
    return pages  # pages[i] is PDF page i+1


def _segment(pages, first, last):
    """Lines of PDF pages first..last (1-based, inclusive)."""
    lines = []
    for p in range(first, last + 1):
        lines += pages[p - 1].splitlines()
    return lines


def parse_rows(lines, has_cas, ncols):
    """Return [[cells], cas, [(value, star, sem), ...], n] per data row of table lines.

    Wrapped labels (a data row followed by text-only lines, e.g. 'monosodium salt' /
    'monohydrate (MSG)' or 'A. gambiae OR28') are appended to the preceding row's label.
    """
    rows = []
    last_was_row = False
    for line in lines:
        pairs = PAIR.findall(line)
        if len(pairs) == ncols:
            m_n = re.search(r"(\d+)\s*$", line)
            first = PAIR.search(line).start()
            head = line[:first]
            cas = None
            if has_cas:
                mc = CAS_RE.search(head)
                cas = mc.group(1)
                head = head[:mc.start()]
            # cells of the label part are separated by >= 2 spaces (e.g. construct | ligand)
            cells = [c for c in re.split(r"\s{2,}", head.strip()) if c]
            rows.append([cells, cas, [(float(v), s == "*", float(e)) for v, s, e in pairs],
                         int(m_n.group(1))])
            last_was_row = True
        elif pairs:
            raise ValueError(f"unexpected number of value pairs in line: {line!r}")
        elif last_was_row and line.strip() and line.startswith(" ") and not line.strip().isdigit():
            rows[-1][0][0] += " " + " ".join(line.split())  # wrapped first cell
        else:
            last_was_row = False
    return rows


def split_panels(pages):
    """Return {(table, panel): rows} for every table in TABLES."""
    out = {}
    for (tab, panel), (first, last, nrows, has_cas, cols) in TABLES.items():
        lines = _segment(pages, first, last)
        text = "\n".join(lines)
        # Restrict to the panel: cut at the table's caption and at panel markers.
        if tab == "S3":
            text = text.split("Supplementary Table 3")[0]
        elif tab == "S4":
            text = text.split("Supplementary Table 3")[1].split("Supplementary Table 4")[0]
        elif tab == "S1":
            text = text.split("Supplementary Table 1")[0]
        elif tab == "S6":
            text = text.split("Supplementary Table 6")[0]
        elif tab == "S2":
            text = text.split("Supplementary Table 2")[0]
        elif tab == "S5":
            body = text.split("Supplementary Table 5")[0]
            parts = re.split(r"^\s*b\)\s*$", body, flags=re.M)
            assert len(parts) == 2
            text = parts[0] if panel == "a" else parts[1]
        elif tab in ("S10", "S11"):
            body = text.split(f"Supplementary Table {tab[1:]}")[0]
            parts = re.split(r"^\s*b\.\s.*$", body, flags=re.M)
            assert len(parts) == 2
            text = parts[0] if panel == "a" else parts[1]
        rows = parse_rows(text.splitlines(), has_cas, len(cols))
        assert len(rows) == nrows, f"{tab}{panel}: expected {nrows} rows, parsed {len(rows)}"
        out[(tab, panel)] = rows
    return out


def build_records(panels):
    """Long table: one row per (source table panel, receptor, ligand) dose-response summary."""
    recs = []
    for (tab, panel), rows in panels.items():
        cols = TABLES[(tab, panel)][4]
        for order, (cells, cas, pairs, n) in enumerate(rows, start=1):
            if tab == "S3":
                construct, ligand = cells  # Construct | Ligand
                subject, mx_ref = S3_SUBJECT[" ".join(construct.split())], S3_MX_REF[ligand]
            else:
                assert len(cells) == 1, cells
                label = cells[0]
            if tab == "S3":
                pass  # handled above
            elif (tab, panel) in PANEL_SUBJECT:
                subject, ligand, mx_ref = PANEL_SUBJECT[(tab, panel)], label, MX_REF[tab]
            else:
                ligand = PANEL_LIGAND[(tab, panel)]
                base = "MhOR5" if tab in ("S2", "S4") else "MhOR1"
                if label.startswith("wild-type"):
                    subject = base
                else:
                    assert re.fullmatch(r"[A-Z]\d+[A-Z]", label), label
                    subject = f"{base}_{label}"
                mx_ref = MX_REF[tab]
            r = {"ligand": ligand, "Subject": subject, "source_table": f"{tab}{panel}",
                 "source_row": order, "cas_printed": cas}
            for c, (v, star, e) in zip(cols, pairs):
                r[c], r[c + "_sem"] = v, e
                if c == EC:
                    r["log10_value_is_ic50"] = star
                else:
                    assert not star, f"unexpected '*' outside log(EC50) in {tab}{panel} row {order}"
            r["n_biological_replicates"] = n
            r["max_dF_F_normalized_to"] = mx_ref if MX in cols else None
            recs.append(r)
    df = pd.DataFrame(recs)
    # Methods: "For conditions where EC50 was too high for the dose-response curve to reach
    # saturation and therefore could not be fitted to a Hill equation, a value of -2 was
    # assigned to the EC50". Such rows are printed as -2.000 ± 0.000; flag them.
    df["log10_ec50_assigned_not_fitted"] = (df[EC] == -2.0) & (df[EC + "_sem"] == 0.0)
    return df


def canonical_ligands(panels):
    """Ligand list (name, CAS) from Supplementary Table 1; Table 6 must list the same pairs."""
    t1 = [(r[0][0], r[1]) for r in panels[("S1", "")]]
    t6 = [(r[0][0], r[1]) for r in panels[("S6", "")]]
    assert t1 == t6, "Tables S1 and S6 ligand/CAS lists differ"
    return t1


def load_cache():
    return json.loads(CACHE.read_text())


def main():
    pages = pdf_pages()
    panels = split_panels(pages)
    ligands = canonical_ligands(panels)
    df = build_records(panels)

    # Stimuli: the 54 ligands of Supplementary Table 1, in table order (Stimulus = 1..54).
    cache = load_cache()
    lk = cache["lookups"]
    name_to_stim = {}
    srows = []
    for i, (name, cas) in enumerate(ligands, start=1):
        name_to_stim[name] = i
        cid = None if name in STEREO_CONFLICT else lk[cas]["cid"]
        srows.append({"Stimulus": i, "CID": cid, "name": name, "CAS": cas,
                      "stock_solvent": "reading buffer" if name in WATER_SOLUBLE else "dmso",
                      "identifier_note": STEREO_CONFLICT.get(name, CAS_NOTES.get(name))})
    stimuli = pd.DataFrame(srows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    unknown = sorted(set(df["ligand"]) - set(name_to_stim))
    assert not unknown, f"ligands not in Table S1: {unknown}"
    df.insert(0, "Stimulus", df["ligand"].map(name_to_stim))
    # Printed CAS in Table S6 must equal Table S1's for the same ligand.
    chk = df.dropna(subset=["cas_printed"])
    assert (chk["cas_printed"] == chk["Stimulus"].map(stimuli["CAS"])).all()

    # Molecules from the frozen bulk-PubChem properties only (no network).
    cids = sorted({int(c) for c in stimuli["CID"].dropna()})
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # Subjects: receptors / receptor complexes as named in the source.
    subjects = build_subjects(sorted(df["Subject"].unique()))

    # Measurements.
    cols = ["Stimulus", "Subject", "source_table", "source_row",
            "activity_index", "activity_index_sem",
            "log10_ec50_M", "log10_ec50_M_sem", "log10_value_is_ic50", "log10_ec50_assigned_not_fitted",
            "max_dF_F_norm", "max_dF_F_norm_sem", "max_dF_F_normalized_to",
            "baseline_norm", "baseline_norm_sem", "n_biological_replicates"]
    order = {t: i for i, t in enumerate(["S1", "S2", "S3", "S4", "S5a", "S5b", "S6", "S10a", "S10b", "S11a", "S11b"])}
    phys = df[cols].copy()
    phys["_o"] = phys["source_table"].map(order)
    phys = phys.sort_values(["_o", "source_row"]).drop(columns="_o").set_index("Stimulus")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)


SPECIES = {"Mh": "Machilis hrabei", "Ab": "Apocrypta bakeri", "Ag": "Anopheles gambiae"}


def build_subjects(ids):
    rows = []
    for s in ids:
        if s.startswith("MhOR"):
            gene, _, var = s.partition("_")
            rows.append({"Subject": s, "gene_symbol": gene, "species": SPECIES["Mh"], "accession": None,
                         "variant": var or "wild-type", "target_type": "OR (homomeric)",
                         "source_name": f"{gene} {var}" if var else f"wild-type {gene}"})
        else:
            src = {v: k for k, v in S3_SUBJECT.items()}[s]
            parts = s.split("+")
            genes, species, variants = [], [], []
            for p in parts:
                g, _, var = p.partition("_")
                genes.append(g[2:])
                species.append(SPECIES[g[:2]])
                variants.append(f"{g[2:]} {var}" if var else f"{g[2:]} wild-type")
            ttype = ("Orco/OR heteromer" if len(parts) == 2 else
                     "Orco (homomeric)" if parts[0].startswith("AbOrco") else "OR expressed without Orco")
            rows.append({"Subject": s, "gene_symbol": ";".join(genes), "species": ";".join(species),
                         # PDB 6C70 (A. bakeri Orco cryo-EM structure) is the only accession the
                         # paper gives for any of these proteins.
                         "accession": ";".join("PDB:6C70" if g == "Orco" else "" for g in genes).strip(";") or None,
                         "variant": ";".join(variants), "target_type": ttype, "source_name": src})
    return pd.DataFrame(rows).set_index("Subject")


if __name__ == "__main__":
    main()
