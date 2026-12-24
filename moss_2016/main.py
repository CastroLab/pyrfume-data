#!/usr/bin/env python
"""Processing workflow for moss_2016.

Moss AG, Miles C, Elsley JV, Johnson AJ (2016). Odorant normative data for use in olfactory
memory experiments: dimension selection and analysis of individual differences.
Front. Psychol. 7:1267. Supplementary Material DataSheet1.docx ("Appendix 1. Normative data").

Reads the Word table with the standard library only (zipfile + xml.etree), so no extra
dependency is needed. Deterministic and offline. No stimulus maps to a CID (commercial odours
from Dale Air Ltd, named only), so there is no molecules.csv and no PubChem lookup.
"""
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

# Source header -> column name with scale (paper, "Procedure" and "Scoring protocol"):
# eight 7-point Likert dimensions coded 1-7; hedonic strength = pleasantness recoded 0 (neutral)
# to 3 (furthest from neutral); age of acquisition = free numeric age (years); verbalisability =
# label specificity coded 0-3. All values are means across raters.
COLUMNS = {
    "Fam.": "familiarity_1_7",
    "Int.": "intensity_1_7",
    "Pleas.": "pleasantness_1_7",
    "Irr.": "irritability_1_7",
    "Cont. Av.": "context_availability_1_7",
    "Hed. Str.": "hedonic_strength_0_3",
    "Comp.": "complexity_1_7",
    "AoA": "age_of_acquisition_years",
    "Freq.": "frequency_1_7",
    "Desc.": "describability_1_7",
    "Verb.": "verbalisability_0_3",
}


def read_docx_table(path):
    """Return the rows of the single table as lists of cell texts (merged cells counted once)."""
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    tables = root.findall(f".//{W}tbl")
    assert len(tables) == 1
    rows = []
    for tr in tables[0].findall(f"{W}tr"):
        rows.append(["".join(t.text or "" for t in tc.iter(f"{W}t")).strip() for tc in tr.findall(f"{W}tc")])
    return rows


def main():
    rows = read_docx_table(HERE / "DataSheet1.docx")
    assert rows[0][0] == "Appendix 1. Normative data"
    header = rows[1]
    assert header == ["Odor"] + list(COLUMNS), header
    body = rows[2:]
    assert len(body) == 200 and all(len(r) == len(header) for r in body)
    df = pd.DataFrame(body, columns=header)
    # Stimulus = odour number 1-200 in table order. The paper numbers the odours 1-200 and names
    # "odorant 17 (cabbage)"; Cabbage is row 17 of the table (asserted).
    df.insert(0, "Stimulus", range(1, 201))
    assert df.loc[df.Stimulus == 17, "Odor"].item() == "Cabbage"
    assert df["Odor"].is_unique

    stimuli = pd.DataFrame({
        "Stimulus": df["Stimulus"],
        "name": df["Odor"],
        "supplier": "Dale Air Ltd",
        # Paper: "Due to contamination, odorant 17 (cabbage) was removed after 29 participant
        # ratings ... use of ratings for this odorant should be considered with caution."
        "caution_contaminated": df["Stimulus"].eq(17),
    }).set_index("Stimulus")

    behavior = df.drop(columns="Odor").rename(columns=COLUMNS).set_index("Stimulus")
    for c in behavior.columns:
        behavior[c] = pd.to_numeric(behavior[c], errors="raise")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
