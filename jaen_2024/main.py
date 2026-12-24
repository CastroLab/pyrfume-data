#!/usr/bin/env python
"""Processing workflow for jaen_2024 (NIH Toolbox Odor Identification Test, self- vs tester-administered).

Regenerates every [processed] file in manifest.toml from the [raw] S1 Data workbook.
Deterministic; no network access (stimuli are proprietary microencapsulated odors, no CIDs).

Raw: pone.0301264.s001.xlsx (PLOS ONE S1 Data, figshare 10.1371/journal.pone.0301264.s001, CC-BY-4.0)
  Sheet "Monell Data": 1163 remote, self-administered participants (Brain Health Registry), one
    row each: ID, Gender, Age, Race, Ethnicity, and for each of the 9 cards the CHOSEN answer
    (4-alternative forced choice).
  Sheet "NIH Tolbox Sensory items": 845 tester-administered participants from the NIH Toolbox
    norming dataset (the paper's comparison group), Yes/No (correct/incorrect) per card.
  Sheet "NIH Toolbox ODOR ID scores": the same 845 people with total score; it is the row sum
    of the item sheet (checked below) and is not exported separately.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "pone.0301264.s001.xlsx"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Card number, Stimulus ID, target label (as printed in the source), column in each sheet.
CARDS = [
    (1, "lemon", "Lemon", " 1 Lemon", "lemon"),
    (2, "play_doh", "Play Doh", " 2 Play Doh", "playdoh"),
    (3, "bubble_gum", "Bubble Gum", " 3 Bubble Gum", "bubblegum"),
    (4, "chocolate", "Chocolate", "4 Chocolate", "chocolate"),
    (5, "popcorn", "Popcorn", "5 Popcorn", "popcorn"),
    (6, "coffee", "Coffee", " 6 Coffee", "coffee"),
    (7, "smoke", "Smoke", " 7 Smoke", "smoke"),
    (8, "natural_gas", "Natural Gas", " 8 Natural Gas", "naturalgas"),
    (9, "flower", "Flower", " 9 Flower", "flower"),
]
ORDER = {c[1]: c[0] for c in CARDS}


def clean(s):
    """Trim whitespace; blank strings become missing."""
    s = s.astype("string").str.strip()
    return s.mask(s == "")


def norm_label(s):
    """Answer labels: trim and lowercase ('Lemon ' / 'bubble Gum' -> 'lemon' / 'bubble gum')."""
    return clean(s).str.lower()


def sort_long(df):
    df = df.assign(_o=df["Stimulus"].map(ORDER))
    return df.sort_values(["_o", "Subject"], kind="mergesort").drop(columns="_o")


def main():
    sheets = pd.read_excel(RAW, sheet_name=None, dtype=str)
    mon = sheets["Monell Data"]
    nih_items = sheets["NIH Tolbox Sensory items"]
    nih_scores = sheets["NIH Toolbox ODOR ID scores"]
    assert len(mon) == 1163 and mon["MONELL"].is_unique
    assert len(nih_items) == 845 and nih_items["login"].is_unique
    assert set(nih_items["login"]) == set(nih_scores["login"])

    # --- Monell, self-administered: chosen label per card -----------------------------------
    rows = []
    for num, stim, target, mcol, _ in CARDS:
        raw = clean(mon[mcol])
        assert raw.notna().all(), mcol
        resp = norm_label(mon[mcol])
        # 4-AFC: after normalisation each card shows 4 distinct answers, except card 2 (Play Doh),
        # where one participant's answer is 'Coffee', a 5th label (not an option for that card
        # according to the other 1162 answers). Kept as released; it scores as incorrect.
        n_expected = 5 if stim == "play_doh" else 4
        assert resp.nunique() == n_expected, (mcol, sorted(resp.unique()))
        rows.append(pd.DataFrame({
            "Stimulus": stim,
            "Subject": mon["MONELL"].str.strip(),
            "response": resp,
            "raw_response": mon[mcol],  # original spelling, incl. trailing spaces / case
            "correct": resp == target.lower(),
        }))
    b1 = sort_long(pd.concat(rows, ignore_index=True)).set_index("Stimulus")
    b1["correct"] = b1["correct"].astype(bool)

    # --- NIH Toolbox norming, tester-administered: Yes/No per card ----------------------------
    rows = []
    for num, stim, target, _, ncol in CARDS:
        v = clean(nih_items[ncol])
        assert set(v.dropna()) <= {"Yes", "No"} and v.notna().all(), ncol
        rows.append(pd.DataFrame({
            "Stimulus": stim,
            "Subject": nih_items["login"].str.strip(),
            "correct": v == "Yes",
        }))
    b2 = sort_long(pd.concat(rows, ignore_index=True)).set_index("Stimulus")
    b2["correct"] = b2["correct"].astype(bool)
    # QC: the released total score equals the number of 'Yes' items for every participant.
    tot = b2.groupby("Subject")["correct"].sum()
    released = nih_scores.set_index(nih_scores["login"].str.strip())["OdorIDScore Toolbox"].astype(int)
    assert (tot.sort_index() == released.sort_index()).all()

    # --- Stimuli ----------------------------------------------------------------------------
    opts = b1.reset_index().groupby("Stimulus")["response"].apply(lambda s: ";".join(sorted(s.unique())))
    stimuli = pd.DataFrame({
        "Stimulus": [c[1] for c in CARDS],
        "name": [c[2] for c in CARDS],
        "card_number": [c[0] for c in CARDS],
        "correct_response": [c[2].lower() for c in CARDS],
        "response_options_observed": [opts[c[1]] for c in CARDS],
        "format": "microencapsulated scratch-and-sniff card (NIH Toolbox Odor Identification Test, adult version)",
    }).set_index("Stimulus")

    # --- Subjects: demographics only as released ----------------------------------------------
    s_mon = pd.DataFrame({
        "Subject": mon["MONELL"].str.strip(),
        "cohort": "monell_bhr_self_administered",
        "sex": clean(mon["Gender"]),
        "age_years": clean(mon["Age"]).astype("Int64"),
        "race": clean(mon["Race"]),
        "ethnicity": clean(mon["Ethnicity"]),
    })
    # Demographics for the NIH group come from the item sheet (the one the behavior rows use).
    # For one participant the race string differs between the item sheet and the scores sheet;
    # the item sheet value is kept as released (documented in manifest `extra`).
    s_nih = pd.DataFrame({
        "Subject": nih_items["login"].str.strip(),
        "cohort": "nih_toolbox_norming_tester_administered",
        "sex": clean(nih_items["gender"]),
        "age_years": clean(nih_items["age"]).astype("Int64"),
        "race": clean(nih_items["Race"]),
        "ethnicity": clean(nih_items["ethncty"]),
    })
    subjects = pd.concat([s_mon, s_nih], ignore_index=True)
    assert subjects["Subject"].is_unique
    subjects = subjects.set_index("Subject")

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
