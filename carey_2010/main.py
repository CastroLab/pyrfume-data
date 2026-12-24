#!/usr/bin/env python
"""Processing workflow for carey_2010 (link-only archive, STANDARDS.md §12.2).

Carey AF, Wang G, Su CY, Zwiebel LJ, Carlson JR (2010) Odourant reception in the malaria mosquito
Anopheles gambiae. Nature 464:66-71. doi:10.1038/nature08834. PMC2833235 (NIH author manuscript).

The source files are not openly licensed, so they are NOT committed. This script downloads them
from the PMC Open Access bucket (if absent), verifies their sha256, and builds the standard tables

    molecules.csv, stimuli.csv, mixtures.csv, subjects.csv, physiology_1.csv

in a build directory OUTSIDE the repository, so a run never leaves data files in the git tree.

Usage
    python main.py                 # raw files to $PYRFUME_BUILD_DIR/carey_2010/raw/, tables to
                                   # $PYRFUME_BUILD_DIR/carey_2010/ (default ~/.cache/pyrfume-data)
    python main.py --out DIR       # same, into DIR (raw files go to DIR/raw/)
    python main.py --in-place      # committed-archive mode: raw files to ./raw/, tables to ./
                                   # Refused while manifest.toml says license_class = "link_only".

Inputs
- NIHMS171208-supplement-3.xls: Supplementary Table 2a-d (50 AgOrs x 110 odourants + 3 diluents).
- NIHMS171208-supplement-2.pdf: Supplementary Figures 1-8 and Supplementary Tables 1 and 3;
  Supplementary Table 1 gives the CAS number, chemical class and literature flags of each odourant.
  Parsed with poppler `pdftotext -layout` (tested with 24.02.0).

Deterministic; runs offline once the raw files and cids_cache.json are present. Requires pandas,
xlrd and poppler-utils (pdftotext).
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import tomllib
import unicodedata
import urllib.request
from pathlib import Path

import pandas as pd
import xlrd

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
MANIFEST = HERE / "manifest.toml"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com/PMC2833235.1/"
RAW = {
    "NIHMS171208-supplement-3.xls": ("d700ebcc7adf5c431d092b9cce99ea47b7283e8ba7a8282a3bb27c0d5bf558b7", 392704),
    "NIHMS171208-supplement-2.pdf": ("f080d869d0859f94b07104d4b180ca498e6fd0d8c9d64f4885b9111f9debb1b8", 5673414),
}
XLS, PDF = "NIHMS171208-supplement-3.xls", "NIHMS171208-supplement-2.pdf"

N_RECEPTORS, N_ODOURANTS = 50, 110
DILUENTS = ["H2O", "paraffin oil", "100% ethanol"]  # Supp. Table 2c/2d rows after the 110 odourants

# Methods ("Odour stimuli"): "Ammonia, cadaverine, putrescine, acetic acid, propanoic acid, butanoic acid,
# isobutyric acid, isovaleric acid, L(+)-lactic acid, and 2-oxohexenoic acid were diluted in H2O.
# Hexadecanoic acid, octadecanoic acid, 5α-androsten-3α-ol, were diluted in ethanol. All other odourants
# were diluted in paraffin oil (Fluka)." Names below are the Supp. Table 2 spellings.
IN_WATER = {"ammonia", "cadaverine", "putrescine", "acetic-acid", "propanoic-acid", "butanoic-acid",
            "isobutyric-acid", "isovaleric-acid", "L(+)-lactic-acid", "2-oxohexenoic-acid"}
IN_ETHANOL = {"hexadecanoic-acid", "octadecanoic-acid", "5α-androsten-3α-ol"}

# Supp. Table 2 name -> Supp. Table 1 name, where the two tables use different names for the same
# odourant (all other names match after removing case, spaces and hyphens and spelling out α).
T2_TO_T1 = {
    "Z3-hexenol": "cis-3-hexen-1-ol",
    "methyl-octanoate": "methyl caprylate",
    "3-methyl-2-cyclohexenol": "3-methyl-2-cyclohexen-1-ol",
}

# Corrections to printed CAS numbers (STANDARDS §10: every manual correction is in code).
CAS_FIX = {
    # Supp. Table 1 prints "88-15-13" for 2-acetylthiophene, which is not a valid CAS number (the check
    # digit has one digit). The registry number of 2-acetylthiophene is 88-15-3 (valid check digit);
    # build_cids_cache.py confirms that the name and the corrected CAS give the same CID.
    "88-15-13": "88-15-3",
}

# 3-methyl-2-hexenoic acid: Supp. Table 1 prints "27960-21-0 & 35205-70-0*" and the footnote says
# "is a mixture of the cis- and trans- isomer. CAS number 27960-21-0 is the trans isomer, and CAS number
# 35205-70-0 is the cis isomer." The ratio is not given, so it is a mixture with unknown proportions.
# PubChem files CAS 35205-70-0 under the stereo-unspecified record (CID 193087, SMILES without a double-bond
# configuration), so that component's CID is left blank: STANDARDS §5 requires the stereo-specific CID when
# the source specifies the isomer, and none is tied to this CAS. The trans CAS maps to the (E) record.
NO_STEREO_CID = {"35205-70-0"}
MIXTURE_3M2H = {"name": "3-methyl-2-hexenoic-acid", "Mixture": "M1",
                "components": [("27960-21-0", "(E)-3-methyl-2-hexenoic acid (trans)"),
                               ("35205-70-0", "(Z)-3-methyl-2-hexenoic acid (cis)")]}

# Supp. Table 2a/2b symbols. Legend (Supplementary Information Guide): "· n < 50 spikes/second;
# + 50 ≤ n < 100; ++ 100 ≤ n < 150; +++ 150 ≤ n < 200; ++++ 200 ≤ n spikes/second; − indicates
# inhibition to a level ≤ 50% of the spontaneous firing rate". Response to diluent and spontaneous
# firing rate subtracted.
SYMBOL = {"·": "lt50", "+": "50_100", "++": "100_150", "+++": "150_200", "++++": "ge200", "-": "inhibited"}

# Supp. Table 1 '+' marks are assigned to its four flag columns by horizontal position in the
# pdftotext -layout output (header: Human Emanation | Oviposition Site Volatile | Behavioral Activity |
# Tested in Hallem and Carlson, 2006). Column boundaries (characters), valid for both pages:
FLAG_COLS = [(88, "human_emanation"), (108, "oviposition_site_volatile"),
             (133, "behavioral_activity"), (10**6, "tested_in_hallem_2006")]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(raw_dir):
    raw_dir.mkdir(parents=True, exist_ok=True)
    for name, (digest, size) in RAW.items():
        path = raw_dir / name
        if not path.exists():
            print(f"downloading {name}", file=sys.stderr)
            tmp = path.with_suffix(path.suffix + ".part")
            with urllib.request.urlopen(BUCKET + name, timeout=120) as r, open(tmp, "wb") as fh:
                fh.write(r.read())
            tmp.rename(path)
        got = sha256(path)
        if got != digest or path.stat().st_size != size:
            raise SystemExit(f"{name}: sha256/size mismatch ({got}, {path.stat().st_size} bytes)")


def norm(name):
    s = unicodedata.normalize("NFKC", str(name)).replace("α", "alpha").lower()
    return re.sub(r"[\s\-\u00a0]", "", s)


def clean(s):
    return unicodedata.normalize("NFKC", str(s)).replace("\u00a0", " ").strip()


def cas_ok(cas):
    m = re.fullmatch(r"(\d{2,7})-(\d{2})-(\d)", cas)
    if not m:
        return False
    digits = (m.group(1) + m.group(2))[::-1]
    return sum((i + 1) * int(d) for i, d in enumerate(digits)) % 10 == int(m.group(3))


# ---------------------------------------------------------------------------------------------
# Supplementary Table 2 (xls)

def read_table2(raw_dir):
    """Return (receptors, odourants, means, sems, symbols) from Supp. Table 2a-d."""
    book = xlrd.open_workbook(raw_dir / XLS)
    sheets = {s.name: s for s in book.sheets()}
    a, b = sheets["Supplementary Table 2a"], sheets["Supplementary Table 2b"]
    c, d = sheets["Supplementary Table 2c"], sheets["Supplementary Table 2d"]
    assert c.cell_value(1, 0).startswith("c) Mean responses; spontaneous firing rate has been subtracted")
    assert d.cell_value(1, 0).startswith("d) SEM of responses")
    assert b.cell_value(1, 0).startswith("b) Receptors in numerical order")

    def rec_name(x):
        # header cells carry trailing spaces, and 2d prints "AgOr 11" for AgOr11: drop all whitespace
        return re.sub(r"\s", "", clean(x))

    receptors = [rec_name(c.cell_value(2, j)) for j in range(1, c.ncols)]
    assert len(receptors) == N_RECEPTORS == len(set(receptors))
    assert all(re.fullmatch(r"AgOr\d+", r) for r in receptors)
    for sh in (b, d):
        assert [rec_name(sh.cell_value(2, j)) for j in range(1, sh.ncols)] == receptors
    assert sorted(rec_name(a.cell_value(2, j)) for j in range(1, a.ncols)) == sorted(receptors)

    names = [clean(c.cell_value(i, 0)) for i in range(3, c.nrows)]
    # rows: 110 odourants, one blank separator row, then the 3 diluents
    assert names[N_ODOURANTS] == "" and names[N_ODOURANTS + 1:] == DILUENTS, names[N_ODOURANTS:]
    rows = list(range(3, 3 + N_ODOURANTS)) + list(range(3 + N_ODOURANTS + 1, c.nrows))
    stim_names = [clean(c.cell_value(i, 0)) for i in rows]
    assert [clean(d.cell_value(i, 0)) for i in rows] == stim_names
    assert [clean(b.cell_value(i, 0)) for i in range(3, b.nrows)] == stim_names[:N_ODOURANTS]
    assert sorted(clean(a.cell_value(i, 0)) for i in range(3, a.nrows)) == sorted(stim_names[:N_ODOURANTS])

    means, sems, symbols = {}, {}, {}
    for i, name in zip(rows, stim_names):
        for j, rec in enumerate(receptors, start=1):
            m, s = c.cell_value(i, j), d.cell_value(i, j)
            assert isinstance(m, float) and isinstance(s, float), (name, rec)
            means[name, rec], sems[name, rec] = m, s
    # 2b has the same receptor order as 2c/2d; 2a (ordered by activity) is checked for agreement
    a_cols = {rec_name(a.cell_value(2, j)): j for j in range(1, a.ncols)}
    a_rows = {clean(a.cell_value(i, 0)): i for i in range(3, a.nrows)}
    for k, name in enumerate(stim_names[:N_ODOURANTS]):
        for j, rec in enumerate(receptors, start=1):
            sym = clean(b.cell_value(3 + k, j))
            assert sym in SYMBOL, (name, rec, sym)
            assert clean(a.cell_value(a_rows[name], a_cols[rec])) == sym, (name, rec)
            symbols[name, rec] = sym
    return receptors, stim_names, means, sems, symbols


# ---------------------------------------------------------------------------------------------
# Supplementary Table 1 (pdf)

T1_ROW = re.compile(r"^(\S.*?)\s+(\d{2,7}-\d{2}-\d{1,2})(\*?)\s+([a-z]+)\b(.*)$")


def pdf_text(raw_dir):
    out = subprocess.run(["pdftotext", "-layout", str(raw_dir / PDF), "-"], check=True,
                         capture_output=True).stdout.decode("utf-8")
    return out.split("\f")


def read_table1(raw_dir):
    """Return {name: dict(CAS, chemical_class, flags...)} for the 110 odourants of Supp. Table 1."""
    pages = pdf_text(raw_dir)
    start = [i for i, p in enumerate(pages) if p.startswith("Supplementary Table 1\n")]
    assert len(start) == 1, start
    # the table spans this page and the next; the next page repeats three rows of the first
    # (ethyl formate, ethyl hexanoate, ethyl propanoate) at its top, which are de-duplicated below
    table = {}
    for page in pages[start[0]:start[0] + 2]:
        for line in page.split("\n"):
            m = T1_ROW.match(line)
            if not m:
                continue
            name, cas, star, cls, rest = m.groups()
            flags = {col: False for _, col in FLAG_COLS}
            for p in re.finditer(r"\+", rest):
                x = m.start(5) + p.start()
                flags[next(col for lim, col in FLAG_COLS if x < lim)] = True
            rec = {"name_s1": name.strip(), "CAS_printed": cas + star, "chemical_class": cls, **flags}
            if name.strip() in table:
                old = table[name.strip()]
                assert all(old[k] == rec[k] for k in rec), (old, rec)  # repeat must be identical
                continue
            table[name.strip()] = rec
    assert len(table) == N_ODOURANTS, len(table)
    # 3-methyl-2-hexenoic acid: the first CAS is printed on the line above ("27960-21-0 &")
    assert table["3-methyl-2-hexenoic acid"]["CAS_printed"] == "35205-70-0*"
    table["3-methyl-2-hexenoic acid"]["CAS_printed"] = "27960-21-0 & 35205-70-0*"
    return table


# ---------------------------------------------------------------------------------------------

def load_cache():
    if not CACHE.exists():
        raise SystemExit("cids_cache.json missing: run build_cids_cache.py first")
    return json.loads(CACHE.read_text())


def stimuli_table(stim_names, t1):
    """One row per Supp. Table 2 row (110 odourants, then 3 diluents)."""
    by_norm = {norm(k): v for k, v in t1.items()}
    assert len(by_norm) == len(t1)
    rows = []
    for k, name in enumerate(stim_names, start=1):
        row = {"Stimulus": k, "name": name, "stimulus_type": "odourant" if k <= N_ODOURANTS else "diluent"}
        if k <= N_ODOURANTS:
            info = by_norm[norm(T2_TO_T1.get(name, name))]
            cas = info["CAS_printed"]
            row.update(name_supp_table1=info["name_s1"], CAS_printed=cas,
                       CAS=None if "&" in cas else CAS_FIX.get(cas, cas),
                       chemical_class=info["chemical_class"],
                       solvent="water" if name in IN_WATER else "ethanol" if name in IN_ETHANOL else "paraffin oil",
                       **{col: info[col] for _, col in FLAG_COLS})
            if row["CAS"]:
                assert cas_ok(row["CAS"]), (name, row["CAS"])
        rows.append(row)
    used = {r["name_supp_table1"] for r in rows if "name_supp_table1" in r}
    assert used == set(t1), set(t1) - used
    return rows


def build_dir(argv=None):
    """Resolve the build directory (castro_2026 convention): outside the repo unless --in-place."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--out", type=Path, help="build directory (default $PYRFUME_BUILD_DIR/%s)" % ARCHIVE)
    g.add_argument("--in-place", action="store_true",
                   help="write raw/ and the tables into the archive directory (committed-archive mode)")
    a = ap.parse_args(argv)
    if a.in_place:
        with open(MANIFEST, "rb") as fh:
            cls = tomllib.load(fh)["source"]["license_class"]
        if cls == "link_only":
            raise SystemExit("manifest.toml says license_class = 'link_only': the data may not be "
                             "committed, so --in-place is refused.")
        return HERE
    default = Path(os.environ.get("PYRFUME_BUILD_DIR", Path.home() / ".cache" / "pyrfume-data"))
    out = (a.out or default / ARCHIVE).expanduser().resolve()
    if out == HERE:
        raise SystemExit("use --in-place to write into the archive directory")
    return out


def main(argv=None):
    out = build_dir(argv)
    raw_dir = out / "raw"
    fetch_raw(raw_dir)
    receptors, stim_names, means, sems, symbols = read_table2(raw_dir)
    t1 = read_table1(raw_dir)
    cache = load_cache()
    look, props = cache["lookups"], cache["properties"]

    rows = stimuli_table(stim_names, t1)
    for r in rows:
        r["CID"], r["Mixture"], r["identifier_note"] = None, None, ""
        if r["name"] == MIXTURE_3M2H["name"]:
            r["Mixture"] = MIXTURE_3M2H["Mixture"]
            r["identifier_note"] = ("cis/trans mixture of unknown ratio (Supp. Table 1 footnote); "
                                    "components in mixtures.csv")
        elif r["stimulus_type"] == "odourant":
            hit = look[r["CAS"]]
            r["CID"] = hit["cid"]
            if hit["cid"] is None:
                r["identifier_note"] = f"unresolved: CAS lookup gave {len(hit['candidates'])} candidates"
            if r["CAS"] != r["CAS_printed"]:
                r["identifier_note"] = f"printed CAS {r['CAS_printed']} corrected to {r['CAS']} (invalid check digit)"
        else:
            hit = look.get("diluent:" + r["name"])
            r["CID"] = hit["cid"] if hit else None
            r["identifier_note"] = {
                "H2O": "diluent control (water); CID from name 'water'",
                "100% ethanol": "diluent control (undiluted ethanol); CID from name 'ethanol'",
                "paraffin oil": "diluent control; paraffin oil (Fluka) is a hydrocarbon mixture without a single CID",
            }[r["name"]]
    notes = {
        "5α-androst-16-one": ("printed name lacks the '-en-3' locants; CAS 18339-16-7 is "
                              "5α-androst-16-en-3-one (androstenone)"),
        # The printed name says "hexenoic" but the printed CAS is the sodium salt of 2-oxohexanoic acid
        # (PubChem CID 23669158), consistent with this odourant being one of those dissolved in water.
        # The CID follows the printed CAS (the only identifier PubChem matches); reviewers see the note.
        "2-oxohexenoic-acid": ("CID follows printed CAS 13022-85-0 = sodium 2-oxohexanoate; the printed "
                               "name '2-oxohexenoic acid' matches no PubChem synonym"),
    }
    for r in rows:
        if r["name"] in notes:
            r["identifier_note"] = notes[r["name"]]

    cols = ["Stimulus", "CID", "Mixture", "name", "name_supp_table1", "CAS", "CAS_printed", "stimulus_type",
            "solvent", "chemical_class"] + [c for _, c in FLAG_COLS] + ["identifier_note"]
    stimuli = pd.DataFrame(rows)[cols].set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    for _, c in FLAG_COLS:
        stimuli[c] = stimuli[c].astype("boolean")

    # mixtures.csv
    mix = []
    for cas, label in MIXTURE_3M2H["components"]:
        cid = None if cas in NO_STEREO_CID else look[cas]["cid"]
        note = ("CAS maps only to the stereo-unspecified PubChem record (CID %d); left blank" % look[cas]["cid"]
                if cas in NO_STEREO_CID else "")
        mix.append({"Mixture": MIXTURE_3M2H["Mixture"], "CID": cid, "name": label, "CAS": cas,
                    "solvent": "paraffin oil", "identifier_note": note})
    mixtures = pd.DataFrame(mix).set_index("Mixture")
    mixtures["CID"] = mixtures["CID"].astype("Int64")

    # molecules.csv: every CID used by a stimulus or mixture component, from the frozen cache
    used = sorted(set(stimuli["CID"].dropna().astype(int)) | set(mixtures["CID"].dropna().astype(int)))
    molecules = pd.DataFrame([props[str(c)] for c in used])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]].set_index("CID")

    # subjects.csv
    def rnum(r):
        return int(re.fullmatch(r"AgOr(\d+)", r).group(1))
    subj = []
    for r in sorted(receptors, key=rnum):
        subj.append({"Subject": r, "gene_symbol": r, "species": "Anopheles gambiae",
                     "variant": "N-terminal 3x myc tag" if r == "AgOr53" else "wild-type",
                     "expression_system": "Drosophila melanogaster ab3A 'empty neuron' (ab3A mutant, Or22a-GAL4 > UAS-AgOr)"})
    subjects = pd.DataFrame(subj).set_index("Subject")

    # physiology_1.csv: long form, one row per stimulus x receptor
    sid = {r["name"]: r["Stimulus"] for r in rows}
    phys = []
    for name in stim_names:
        for rec in sorted(receptors, key=rnum):
            sym = symbols.get((name, rec))
            phys.append({"Stimulus": sid[name], "Subject": rec,
                         "delta_firing_rate_Hz": means[name, rec],
                         "delta_firing_rate_Hz_sem": sems[name, rec],
                         "response_category": SYMBOL[sym] if sym else None,
                         "raw_response_symbol": sym})
    physiology = pd.DataFrame(phys).set_index("Stimulus")

    # No accession column: the paper gives no sequence accessions or gene IDs, and a fully empty column
    # is not allowed (STANDARDS §8). Mapping AgOr names to VectorBase IDs would need a source table.
    molecules.to_csv(out / "molecules.csv", **CSV_KW)
    stimuli.to_csv(out / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(out / "mixtures.csv", **CSV_KW)
    subjects.to_csv(out / "subjects.csv", **CSV_KW)
    physiology.to_csv(out / "physiology_1.csv", **CSV_KW)
    print(f"{out}: {len(stimuli)} stimuli, {len(molecules)} molecules, {len(subjects)} subjects, "
          f"{len(physiology)} physiology_1 rows", file=sys.stderr)


if __name__ == "__main__":
    main()
