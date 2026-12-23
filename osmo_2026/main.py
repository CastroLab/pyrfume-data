#!/usr/bin/env python
"""Processing workflow for osmo_2026 (The Osmo Scent Taxonomy, v1.2, ODbL-1.0).

Regenerates stimuli.csv, behavior_1.csv and behavior_2.csv from the committed raw files
taxonomy.json and taxonomy.xlsx (github.com/osmoai/taxonomy, data/). Deterministic, offline.

This is a descriptor-vocabulary archive: there is no physical odour stimulus and no molecule.
The "stimuli" are (a) the 254 vocabulary terms (11 grand families, 63 subfamilies,
138 descriptors, 27 textures, 15 sensations) and (b) the named "object smells" of the xlsx
'Examples' sheet (e.g. 'Horsey', 'Garlic, Onion'), each annotated by Osmo with taxonomy terms.
"""
import json
import re
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

TYPES = [  # json key -> stimulus_type
    ("GRAND_FAMILIES", "grand_family"),
    ("SUBFAMILIES", "subfamily"),
    ("DESCRIPTORS", "descriptor"),
    ("TEXTURES", "texture"),
    ("SENSATIONS", "sensation"),
]
PREFIX = {"grand_family": "gf", "subfamily": "sf", "descriptor": "de", "texture": "tx",
          "sensation": "se", "object_smell": "obj"}
# Examples sheet columns -> role of the term in the object-smell profile
ROLES = ["grand_family", "subfamily_mandatory", "subfamily_optional", "descriptors"]


def slug(s):
    return re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")


def clean(v):
    """Trim whitespace (the xlsx has trailing spaces, e.g. 'Medicinal ', 'Praline ')."""
    return " ".join(str(v).split()) if v is not None else None


def main():
    tax = json.loads((HERE / "taxonomy.json").read_text(encoding="utf-8"))
    wb = openpyxl.load_workbook(HERE / "taxonomy.xlsx", read_only=True)

    # Consistency of the two raw files: Flat Lists / Mapping sheets must equal the JSON.
    flat = list(wb["Flat Lists"].iter_rows(values_only=True))
    header = [clean(h) for h in flat[0]]
    col = {h: [clean(r[i]) for r in flat[1:] if r[i] is not None] for i, h in enumerate(header)}
    assert col["Grand Families"] == tax["GRAND_FAMILIES"]
    assert col["Subfamilies"] == tax["SUBFAMILIES"]
    assert col["Descriptors"] == tax["DESCRIPTORS"]
    assert col["Textures"] == tax["TEXTURES"]
    assert col["Sensations"] == tax["SENSATIONS"]
    mapping = {clean(a): clean(b) for a, b in list(wb["Mapping"].iter_rows(values_only=True))[1:] if a}
    assert mapping == tax["SUB_TO_GRAND"], "xlsx Mapping sheet differs from taxonomy.json SUB_TO_GRAND"

    # 1. Vocabulary terms
    rows, term_id, term_type = [], {}, {}
    for key, typ in TYPES:
        for i, t in enumerate(tax[key], start=1):
            sid = f"{PREFIX[typ]}_{slug(t)}"
            assert t not in term_id, f"term {t!r} appears in two lists"
            term_id[t] = sid
            term_type[t] = typ
            gf = t if typ == "grand_family" else tax["SUB_TO_GRAND"].get(t) if typ == "subfamily" else None
            rows.append({"Stimulus": sid, "name": t, "stimulus_type": typ, "grand_family": gf,
                         "grand_family_color_hex": tax["GRAND_FAMILY_COLORS"].get(gf) if gf else None,
                         "source_list": key, "source_order": i})

    # 2. Object smells (Examples sheet). Row numbers are 1-based xlsx rows (header = row 1).
    ex = list(wb["Examples"].iter_rows(values_only=True))
    assert [clean(h) for h in ex[0]] == ["Grand Families", "Subfamilies (Mandatory)",
                                         "Subfamilies (Optional)", "Descriptors", "Object Smells"]
    prof, obj_id, dropped = [], {}, []
    for rownum, r in enumerate(ex[1:], start=2):
        r = [clean(v) for v in r[:5]]
        if not any(r):
            continue  # empty spreadsheet row
        if not r[4]:
            dropped.append(rownum)  # profile without a named object smell: no stimulus to attach it to
            continue
        name = r[4]  # kept as given, incl. multi-object cells such as 'Garlic, Onion'
        key = name.lower()
        if key not in obj_id:
            sid = f"obj_{slug(name)}"
            n = 2
            while sid in obj_id.values():
                # different spellings with the same slug ('Tonalid, Galaxolide' vs
                # 'Tonalid/Galaxolide') stay separate stimuli, as the source writes them
                sid = f"obj_{slug(name)}_{n}"
                n += 1
            obj_id[key] = sid
            rows.append({"Stimulus": obj_id[key], "name": name, "stimulus_type": "object_smell",
                         "grand_family": None, "grand_family_color_hex": None,
                         "source_list": "Examples", "source_order": rownum})
        for role, cell in zip(ROLES, r[:4]):
            if not cell:
                continue
            for pos, raw_term in enumerate(cell.split(","), start=1):
                raw_term = raw_term.strip()
                bracketed = raw_term.startswith("[") and raw_term.endswith("]")
                t = raw_term.strip("[]").strip()
                assert t in term_id, f"row {rownum}: unknown term {raw_term!r}"
                prof.append({"Stimulus": obj_id[key], "example_row": rownum, "role": role,
                             "position": pos, "term": term_id[t], "term_name": t,
                             "term_type": term_type[t],
                             "bracketed": bracketed, "raw_term": raw_term})

    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    assert stimuli.index.is_unique
    behavior1 = pd.DataFrame(prof).set_index("Stimulus")
    # raw_term only differs from term_name for bracketed terms; keep it for traceability.

    # 3. Hierarchy as a table: subfamily -> grand family (taxonomy.json SUB_TO_GRAND)
    hier = pd.DataFrame([{"Stimulus": term_id[s], "parent": term_id[g], "parent_name": g,
                          "relation": "subfamily_of"} for s, g in tax["SUB_TO_GRAND"].items()])
    hier = hier.set_index("Stimulus")

    stimuli.astype({"source_order": int}).to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    hier.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    print(f"stimuli {len(stimuli)} (terms {len(term_id)}, object smells {len(obj_id)}); "
          f"profile rows {len(behavior1)} from {behavior1['example_row'].nunique()} example rows; "
          f"dropped example rows without object: {dropped}; hierarchy rows {len(hier)}")


if __name__ == "__main__":
    main()
