#!/usr/bin/env python
"""Processing workflow for oleszkiewicz_2019 (Sniffin' Sticks normative data, n = 9139).

Parses Tables 1 and 2 of the CC-BY-4.0 article (JATS XML from Europe PMC, committed unchanged)
into tidy tables. Deterministic, offline, no PubChem. See STANDARDS.md §10.
"""
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "PMC6411676.xml"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

TESTS = ["THR", "DIS", "ID", "TDI"]
SEXES = ["female", "male", "all"]  # column groups of Table 1, in order
STATS = {"N": "n_subjects", "Mean": "mean_score", "SD": "sd_score", "Minimum": "min_score", "Maximum": "max_score"}
PCTS = ["5", "10", "25", "50", "75", "90", "95"]

# Test components, from the article's Materials and methods (quoted in `description`).
STIMULI = [
    ("THR", "odor threshold", "Sniffin' Sticks subtest", 1, 16,
     "2-phenylethanol (in propylene glycol) or n-butanol (in water); pooled",
     "3-AFC staircase with 16 concentrations (highest 4% odor solution, stepwise 1:2 dilutions); score = mean of last four "
     "turning points, 1-16. 'Phenylethanol (dissolved in propylene glycol) or n-butanol (dissolved in water) were used, with "
     "both odorants having been found equivalent in olfactory sensitivity testing'. The article does not say which subjects "
     "had which odorant, so scores are pooled across the two."),
    ("DIS", "odor discrimination", "Sniffin' Sticks subtest", 0, 16,
     "16 triplets of odorant pens (odorants not listed in the article)",
     "3-AFC: two pens of a triplet contain the same odorant, the third a different one; score = number correct, 0-16."),
    ("ID", "odor identification", "Sniffin' Sticks subtest", 0, 16,
     "16 common odorant pens (odorants not listed in the article)",
     "Each pen identified from four written descriptors; score = number correct, 0-16."),
    ("TDI", "TDI composite score", "Sniffin' Sticks composite score", 1, 48,
     "sum of THR, DIS and ID",
     "Sum of threshold, discrimination and identification scores, 1-48."),
]


def text(e):
    return " ".join("".join(e.itertext()).split())


def table(root, tid):
    tw = [w for w in root.iter("table-wrap") if w.get("id") == tid]
    assert len(tw) == 1, tid
    return tw[0]


def age_bounds(label):
    m = re.fullmatch(r"(\d+)\s*[–-]\s*(\d+)(?: years)?", label)
    if m:
        return int(m.group(1)), int(m.group(2))
    m = re.fullmatch(r"(?:over|Over) (\d+)(?: years)?", label)
    assert m, label
    # "over 81 years": the article reports the oldest subjects as 96 (female) and 91 (male)
    # years old; the open upper bound is left blank.
    return int(m.group(1)), None


def parse_table1(root):
    t = table(root, "Tab1")
    head = [[text(c) for c in tr] for tr in t.find(".//thead").findall("tr")]
    assert head[0] == ["", "Female subjects", "Male subjects", "All subjects"], head[0]
    assert head[1] == TESTS * 3, head[1]
    rows, group, label = [], None, None
    for tr in t.find(".//tbody").findall("tr"):
        cells = [text(c) for c in tr]
        if len(cells) == 1:
            m = re.fullmatch(r"Age group ([A-I]): (.+)", cells[0])
            if m:
                group, label = m.group(1), m.group(2)
            else:
                assert cells[0] == "Percentiles", cells
            continue
        assert len(cells) == 13, cells
        key = cells[0]
        col = STATS.get(key) or (f"p{int(key):02d}_score" if key in PCTS else None)
        assert col, key
        for i, v in enumerate(cells[1:]):
            # Two percentile rows of the source table have empty cells (age group I: p50 of DIS for
            # all subjects; p95 of DIS for females and males and of TDI for males). Kept blank.
            rows.append((group, label, SEXES[i // 4], TESTS[i % 4], col, float(v) if v else None))
    df = pd.DataFrame(rows, columns=["age_group", "age_label", "sex", "Stimulus", "stat", "value"])
    # Correction: Table 1, age group I, all subjects, DIS 25th percentile is printed as "69" (same in
    # the PMC HTML), impossible on a 0-16 scale; the next cell (50th percentile) is empty, so two values
    # were probably merged. The true values cannot be recovered: set to blank (see qc_report.json).
    bad = (df.age_group == "I") & (df.sex == "all") & (df.Stimulus == "DIS") & (df.stat == "p25_score")
    assert bad.sum() == 1 and df.loc[bad, "value"].iloc[0] == 69.0
    df.loc[bad, "value"] = None
    assert not df.duplicated(["Stimulus", "age_group", "sex", "stat"]).any()
    wide = df.pivot(index=["Stimulus", "age_group", "age_label", "sex"], columns="stat", values="value").reset_index()
    order = list(STATS.values()) + [f"p{int(p):02d}_score" for p in PCTS]
    wide = wide[["Stimulus", "age_group", "age_label", "sex"] + order]
    assert wide[list(STATS.values())].notna().all().all()
    assert int(wide[order].isna().sum().sum()) == 5, "expected the 4 blank source cells + 1 blanked"
    wide["n_subjects"] = wide["n_subjects"].astype(int)
    b = wide["age_label"].map(age_bounds)
    wide.insert(3, "age_min_years", b.map(lambda x: x[0]))
    wide.insert(4, "age_max_years", b.map(lambda x: x[1]).astype("Int64"))
    wide["Stimulus"] = pd.Categorical(wide["Stimulus"], TESTS)
    wide["sex"] = pd.Categorical(wide["sex"], SEXES)
    wide = wide.sort_values(["Stimulus", "age_group", "sex"]).drop(columns="age_label")
    wide["Stimulus"] = wide["Stimulus"].astype(str)
    wide["sex"] = wide["sex"].astype(str)
    return wide.set_index("Stimulus")


def parse_table2(root, groups):
    t = table(root, "Tab2")
    head = [text(c) for c in t.find(".//thead").find("tr")]
    assert head == ["Age group (years)", "% Functional anosmia", "% Hyposmia", "% Normosmia", "% Supersmellers"], head
    rows = []
    for tr in t.find(".//tbody").findall("tr"):
        c = [text(x) for x in tr]
        rows.append([c[0]] + [float(v) for v in c[1:]])
    df = pd.DataFrame(rows, columns=["raw_age_group", "pct_functional_anosmia", "pct_hyposmia", "pct_normosmia",
                                     "pct_supersmellers"])
    # Map Table 2 row labels ("5–10", ..., "Over 81") to Table 1 age-group letters by their bounds.
    by_bounds = {age_bounds(lbl): g for g, lbl in groups.items()}
    df.insert(0, "age_group", df["raw_age_group"].map(lambda s: by_bounds[age_bounds(s)]))
    b = df["raw_age_group"].map(age_bounds)
    df.insert(1, "age_min_years", b.map(lambda x: x[0]))
    df.insert(2, "age_max_years", b.map(lambda x: x[1]).astype("Int64"))
    # Category cut-offs on the TDI score, from the Results text:
    # functional anosmia <= 16; hyposmia 16.25-30.5; normosmia 30.75-41.25; supersmellers >= 41.5.
    df.insert(0, "Stimulus", "TDI")
    df["sex"] = "all"
    df = df[["Stimulus", "age_group", "age_min_years", "age_max_years", "sex", "pct_functional_anosmia",
             "pct_hyposmia", "pct_normosmia", "pct_supersmellers", "raw_age_group"]]
    return df.set_index("Stimulus")


def main():
    root = ET.parse(RAW).getroot()
    t1 = parse_table1(root)
    groups = {}
    for tr in table(root, "Tab1").find(".//tbody").findall("tr"):
        m = re.fullmatch(r"Age group ([A-I]): (.+)", text(tr))
        if m:
            groups[m.group(1)] = m.group(2)
    assert len(groups) == 9
    t2 = parse_table2(root, groups)

    stim = pd.DataFrame(STIMULI, columns=["Stimulus", "name", "stimulus_type", "score_min", "score_max", "odorants",
                                          "description"]).set_index("Stimulus")
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    t1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    t2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
