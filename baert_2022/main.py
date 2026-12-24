#!/usr/bin/env python
"""Workflow for baert_2022 (link-only archive, STANDARDS.md §12.2).

Baert F, Vlaemynck G, Maselyne J, Matthys C (2022). Odor Identification by Parkinson's Disease Patients
Tested by Using Sniffin' Sticks versus Natural Spices. Parkinson's Disease 2022: 2272691,
doi 10.1155/2022/2272691. Data: Figshare 10.6084/m9.figshare.16415667 (no licence stated).

The Figshare record states no licence, so pyrfume-data commits only this code. Running

    python main.py [--out DIR] [--raw-dir DIR]

downloads Geur_database_20210823.xlsx from Figshare (sha256-checked) and writes stimuli.csv,
subjects.csv, behavior_1.csv (Sniffin' Sticks 16) and behavior_2.csv (spice test) to DIR (default
~/.pyrfume-link-only/baert_2022, or $PYRFUME_LINK_ONLY_DIR/baert_2022). Deterministic and
byte-identical across runs. Do not commit or redistribute the built tables.

Privacy: the free-text medication column ('Extra') is dropped.
"""

# ---------------------------------------------------------------------------
# Link-only plumbing (STANDARDS.md §12.2): [raw] files are downloaded from the commit-pinned
# source URLs in manifest.toml, verified (sha256 + size) and processed into --out, which must
# lie outside the repository. Nothing the source owns is committed.
# ---------------------------------------------------------------------------
import argparse
import hashlib
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.name
CSV_KW = dict(lineterminator="\n", encoding="utf-8")


def read_manifest():
    try:
        import tomllib

        with open(HERE / "manifest.toml", "rb") as fh:
            return tomllib.load(fh)
    except ImportError:  # Python < 3.11
        import toml

        return toml.load(HERE / "manifest.toml")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(raw_dir):
    """Download every [raw] entry (if absent) and verify sha256 + size. Returns name -> path."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, ent in read_manifest()["raw"].items():
        path = raw_dir / name
        if not path.exists():
            print(f"downloading {ent['url']}", file=sys.stderr)
            tmp = path.with_suffix(path.suffix + ".part")
            with urllib.request.urlopen(ent["url"], timeout=300) as r, open(tmp, "wb") as fh:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    fh.write(chunk)
            tmp.replace(path)
        size, digest = path.stat().st_size, sha256(path)
        if size != ent["size_bytes"] or digest != ent["sha256"]:
            raise SystemExit(f"{path}: size {size} / sha256 {digest} do not match manifest.toml "
                             f"({ent['size_bytes']} / {ent['sha256']}); delete it and re-run")
        paths[name] = path
    return paths


def parse_args():
    default = Path(os.environ.get("PYRFUME_LINK_ONLY_DIR", Path.home() / ".pyrfume-link-only")) / ARCHIVE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=default,
                    help=f"directory for the built tables (default: {default}); must be outside the repository")
    ap.add_argument("--raw-dir", type=Path, default=None, help="download cache (default: OUT/raw)")
    args = ap.parse_args()
    args.out = args.out.resolve()
    repo = HERE.parent  # the pyrfume-data checkout
    if args.out == repo or repo in args.out.parents:
        raise SystemExit("--out must be outside the repository: link-only data are never committed")
    args.raw_dir = (args.raw_dir or args.out / "raw").resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    return args


def write_csv(df, out, name, index=True):
    df.to_csv(out / name, index=index, **CSV_KW)
    print(f"wrote {out / name} ({len(df)} rows)", file=sys.stderr)


import pandas as pd

XLSX = "Geur_database_20210823.xlsx"
# Sniffin' Sticks identification test 16 (blue): Dutch column -> English pen name
SS16 = {"sinaasappel": "orange", "leer": "leather", "kaneel": "cinnamon", "pepermunt": "peppermint",
        "banaan": "banana", "citroen": "lemon", "zoethout_drop": "liquorice", "terpentine": "turpentine",
        "knoflook": "garlic", "koffie": "coffee", "appel": "apple", "kruidnagel": "clove", "ananas": "pineapple",
        "rozengeur": "rose", "anijs": "anise", "vis": "fish"}
# Spice test: sample number -> target. Identities follow from the source's own Correct codes (every
# answer scored correct for sample n is the same spice; anise/fennel confusions are scored correct, as
# the legend and article say) and match the article's Figure 2 list (14 dried spices + 1 blank).
SPICES = {1: "cardamom", 2: "clove", 3: "thyme", 4: "rosemary", 5: "white pepper", 6: "marjoram", 7: "caraway",
          8: "mint", 9: "anise", 10: "fennel", 11: "cinnamon", 12: "sage", 13: "oregano", 14: "garlic",
          15: "no odor"}
# Response options (alphabetical list of 17 in Dutch: 14 targets, 2 distractors, 'no odor').
# Source spellings 'Kardemon' and 'Karwei' are typos of Kardemom / Karwij; '*' is not explained -> blank.
ANSWERS = {"kardemom": "cardamom", "kardemon": "cardamom", "kruidnagel": "clove", "tijm": "thyme",
           "rozemarijn": "rosemary", "witte peper": "white pepper", "marjolein": "marjoram", "karwij": "caraway",
           "karwei": "caraway", "munt": "mint", "anijs": "anise", "venkel": "fennel", "kaneel": "cinnamon",
           "salie": "sage", "oregano": "oregano", "knoflook": "garlic", "geen geur": "no odor",
           "kervel": "chervil", "gember": "ginger"}
PRIVATE_DROPPED = ["Extra"]  # free-text medication notes
MNA_STATUS = {"normale voedingstoestand": "normal nutritional status", "risico op ondervoeding": "at risk of malnutrition",
              "ondervoed": "malnourished"}  # MNA-SF categories (Dutch labels as released)


def mna_status(s):
    s = s.astype("string").str.strip()
    assert set(s.dropna()) <= set(MNA_STATUS), set(s.dropna())
    return s.map(MNA_STATUS)


def num(s):
    return pd.to_numeric(s, errors="coerce")  # one stray text cell ('AAA2:AC48' in MNA) -> blank


def sniffin(path):
    d = pd.read_excel(path, sheet_name="Sniffin")
    d.columns = [str(c).strip() for c in d.columns]
    d = d[d["Deelnemer"].notna()].iloc[:, :36].drop(columns=PRIVATE_DROPPED)  # cols 36+ are two notes
    assert len(d) == 185 and (d["PD"] == 1).sum() == 80  # article: 80 PD, 105 HC
    d["Subject"] = "ss16_" + d["Deelnemer"].astype(int).astype(str).str.zfill(3)
    rows = []
    for col, name in SS16.items():
        v = num(d[col])
        assert set(v.dropna()) <= {0, 1}
        rows.append(pd.DataFrame({"Stimulus": "ss16_" + name.replace(" ", "_"), "Subject": d["Subject"].values,
                                  "correct": v.map({1: True, 0: False}).values}).dropna(subset=["correct"]))
    assert (d[list(SS16)].sum(axis=1) == d["Score"]).all()
    b1 = pd.concat(rows, ignore_index=True)
    subj = pd.DataFrame({
        "Subject": d["Subject"], "test": "sniffin_sticks_16", "source_participant_code": d["Deelnemer"].astype(int),
        "sex": d["geslacht"].map({1: "M", 0: "F"}), "age_years": num(d["leeftijd"]), "weight_kg": num(d["gewicht"]),
        "height_cm": num(d["lengte"]), "bmi": num(d["BMI"]), "parkinsons_disease": d["PD"].map({1: True, 0: False}),
        "disease_duration_years": num(d["Duur diagnose"]), "hoehn_yahr": num(d["HoehnYahr"]),
        "identification_score": num(d["Score"]), "items_scored": num(d["Totaal"]), "mna": num(d["MNA"]),
        "malnutrition_risk": mna_status(d["Risico_op_ondervoeding"]),
        "pd_medication": num(d["PD - medicatie"]), "anti_inflammatory_medication": num(d["Ontstekingsremmers"]),
        "antidepressants": num(d["Antidepressiva"]), "blood_pressure_medication": num(d["HogeBloeddruk"]),
        "cholesterol_medication": num(d["HogeCholesterol"]), "smoker": num(d["Roker"]),
    })
    return subj, b1


def spices(path):
    d = pd.read_excel(path, sheet_name="Kruidengeuren")
    d.columns = [str(c).strip() for c in d.columns]
    d = d.rename(columns={"Geur": "S8Geur"})  # sample 8's answer column lacks its prefix in the source
    d = d[d["Deelnemer"].notna()].drop(columns=PRIVATE_DROPPED)
    assert len(d) == 87
    d["Subject"] = "spice_" + d["Deelnemer"].astype(int).astype(str).str.zfill(3)
    rows, inconsistent = [], 0
    for n, target in SPICES.items():
        raw = d[f"S{n}Geur"].astype("string").str.strip()
        resp = raw.str.lower().map(ANSWERS)
        assert set(raw.dropna().str.lower()) - set(ANSWERS) <= {"*"}, set(raw.dropna())
        correct = num(d[f"S{n}Correct"]).map({1: True, 0: False})
        ok = (resp == target) | ((resp == "fennel") & (target == "anise")) | ((resp == "anise") & (target == "fennel"))
        inconsistent += int(((ok.fillna(False)) != correct).sum())
        rows.append(pd.DataFrame({
            "Stimulus": "spice_" + target.replace(" ", "_"), "Subject": d["Subject"].values,
            "pleasantness_0_8": num(d[f"S{n}A"]).values, "familiarity_0_4": num(d[f"S{n}B"]).values,
            "response": resp.values, "raw_response": raw.values, "correct": correct.values,
        }))
    b2 = pd.concat(rows, ignore_index=True)
    print(f"spice test: {inconsistent} responses whose source Correct code disagrees with the answer",
          file=sys.stderr)
    assert inconsistent == EXPECTED_INCONSISTENT, inconsistent
    subj = pd.DataFrame({
        "Subject": d["Subject"], "test": "spice_identification", "source_participant_code": d["Deelnemer"].astype(int),
        "sex": d["Geslacht"].map({1: "M", 0: "F"}), "age_years": num(d["Leeftijd"]), "weight_kg": num(d["Gewicht"]),
        "height_cm": num(d["Lengte"]), "bmi": num(d["BMI"]), "parkinsons_disease": d["PD"].map({1: True, 0: False}),
        "disease_duration_years": num(d["Duur diagnose"]), "hoehn_yahr": num(d["HoehnYahr"]),
        "self_rated_smell_0_4": num(d["Reukzin"]), "identification_score": num(d["Totaal"]), "mna": num(d["MNA"]),
        "malnutrition_risk": mna_status(d["Risico_op_ondervoeding"]),
        "pd_medication": num(d["PD - medicatie"]), "anti_inflammatory_medication": num(d["Ontstekingsremmers"]),
        "antidepressants": num(d["Antidepressiva"]), "blood_pressure_medication": num(d["HogeBloeddruk"]),
        "cholesterol_medication": num(d["HogeCholesterol"]), "smoker": num(d["Roker"]),
    })
    return subj, b2


# Checked 2026-12-24: every source Correct code agrees with the answer given (anise/fennel rule).
EXPECTED_INCONSISTENT = 0


def build(path):
    s1, b1 = sniffin(path)
    s2, b2 = spices(path)
    subjects = pd.concat([s1, s2], ignore_index=True).set_index("Subject").sort_index()
    for c in subjects.columns:
        if subjects[c].dtype.kind == "f" and (subjects[c].dropna() % 1 == 0).all():
            subjects[c] = subjects[c].astype("Int64")
    subjects = subjects.loc[:, subjects.notna().any()]
    stim = [dict(Stimulus="ss16_" + v.replace(" ", "_"), name=v, raw_name=k, test="sniffin_sticks_16",
                 stimulus_type="odor_pen", sample_number=None) for k, v in SS16.items()]
    stim += [dict(Stimulus="spice_" + v.replace(" ", "_"), name=v, raw_name=None, test="spice_identification",
                  stimulus_type="blank" if v == "no odor" else "dried_spice", sample_number=n) for n, v in SPICES.items()]
    stimuli = pd.DataFrame(stim)
    stimuli["sample_number"] = stimuli["sample_number"].astype("Int64")
    stimuli = stimuli.set_index("Stimulus").sort_index()
    b1 = b1.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")
    b2 = b2.sort_values(["Stimulus", "Subject"], kind="stable").set_index("Stimulus")
    return stimuli, subjects, b1, b2


def main():
    args = parse_args()
    raw = fetch_raw(args.raw_dir)
    stimuli, subjects, b1, b2 = build(raw[XLSX])
    for b in (b1, b2):
        assert set(b.index) <= set(stimuli.index) and set(b["Subject"]) <= set(subjects.index)
    write_csv(stimuli, args.out, "stimuli.csv")
    write_csv(subjects, args.out, "subjects.csv")
    write_csv(b1, args.out, "behavior_1.csv")
    write_csv(b2, args.out, "behavior_2.csv")


if __name__ == "__main__":
    main()
