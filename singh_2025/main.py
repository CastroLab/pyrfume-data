#!/usr/bin/env python
"""Processing workflow for singh_2025.

Source: Singh J et al. (2025) "Digital adaptation of odor identification test: Current knowledge,
gaps, and initial insights from a DAC global cohort", J Alzheimers Dis Rep 9:25424823251362132,
doi:10.1177/25424823251362132, PMCID PMC12365445 (CC-BY-NC-4.0).

The only per-stimulus data released is Table 3 of the article ("List of odors and choice response
frequencies (%)"): for each of the 16 ScentAware items, the four printed answer choices plus
"No Odor Detected", and the percentage of participants choosing each. Raw participant-level data
are not public (data availability statement: "Data will be made available through the
Alzheimer's Drug Discovery Initiative (ADDI) Workbench").

Raw input: PMC12365445.xml, the JATS full text from Europe PMC (fullTextXML), committed unchanged.
Table 3 is parsed from the XML; nothing is typed by hand.

Outputs: stimuli.csv (16 items), behavior_1.csv (16 items x 5 answer options = 80 rows).
No molecules: the stimuli are essential oils (paper: "Odorants used are essential oils used without
any dilution or diluted in mineral oil"), so there are no CIDs and no PubChem lookups.
Deterministic and offline.
"""
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "PMC12365445.xml"
TABLE_ID = "table3-25424823251362132"
NO_ODOR = "No Odor Detected"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")


def cell_text(el):
    return " ".join("".join(el.itertext()).split())


def parse_table3():
    """Return a list of (target, [choices], [percents]) in the article's row order."""
    text = RAW.read_text(encoding="utf-8")
    # The DOCTYPE references an external DTD that is not shipped; strip it so ElementTree parses
    # the document without trying to resolve it (no entities from the DTD are used in Table 3).
    start = text.index("<article ")
    root = ET.fromstring(text[start:])
    tw = [t for t in root.iter("table-wrap") if t.get("id") == TABLE_ID]
    assert len(tw) == 1, f"expected exactly one {TABLE_ID}, found {len(tw)}"
    caption = cell_text(tw[0].find("caption"))
    assert caption == "List of odors and choice response frequencies (%).", caption
    tables = list(tw[0].iter("table"))  # the <table> sits inside <alternatives>
    assert len(tables) == 1, len(tables)
    rows = tables[0].find("tbody").findall("tr")
    assert len(rows) == 32, f"expected 16 items x 2 rows, got {len(rows)}"
    items = []
    for i in range(0, len(rows), 2):
        top = [cell_text(td) for td in rows[i].findall("td")]
        bottom = [cell_text(td) for td in rows[i + 1].findall("td")]
        # Top row: target odor (rowspan=2), then 5 choices; bottom row: 5 percentages.
        assert len(top) == 6 and len(bottom) == 5, (top, bottom)
        target, choices = top[0], top[1:]
        assert choices[-1] == NO_ODOR, choices
        assert choices.count(target) == 1, f"target {target!r} not exactly once in {choices}"
        items.append((target, choices, [float(x) for x in bottom]))
    return items


def main():
    items = parse_table3()

    # Stimuli: sequential integer IDs in Table 3 row order (the source has no item IDs).
    # Peppermint appears twice by design (paper: "a second odorant for peppermint to comprise a total
    # of 16 odorants. The two items for peppermint help determine intra-rater test-retest
    # reliability"); the two items are kept as separate stimuli.
    stim_rows = []
    for k, (target, _, _) in enumerate(items, start=1):
        n_same = sum(t == target for t, _, _ in items)
        stim_rows.append({
            "Stimulus": k,
            "name": target.lower(),
            "raw_name": target,
            "stimulus_type": "essential oil",
            "repeated_item": n_same > 1,
        })
    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus")

    # Behavior: long form, one row per (item, answer option).
    beh_rows = []
    for k, (target, choices, pcts) in enumerate(items, start=1):
        for choice, pct in zip(choices, pcts):
            beh_rows.append({
                "Stimulus": k,
                "response_option": choice.lower(),
                "raw_response_option": choice,
                "is_target": choice == target,
                "is_no_odor_option": choice == NO_ODOR,
                "response_pct_0_100": pct,
            })
    behavior = pd.DataFrame(beh_rows).set_index("Stimulus")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
