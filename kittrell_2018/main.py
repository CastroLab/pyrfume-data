#!/usr/bin/env python
"""Processing workflow for kittrell_2018 (Kittrell et al. 2018, PLoS ONE 13:e0199508,
"Taste and odor preferences following Roux-en-Y surgery in humans"; S3 Dataset).

Regenerates every [processed] file in manifest.toml from the committed supplement
pone.0199508.s003.xlsx (sheet "All data"). Deterministic and offline; no molecules.

Only the odor part is archived. The questionnaire (S2 File) showed pictures of a rose, a banana, a cup
of coffee and a gasoline pump; participants were asked to "imagine how you would feel while smelling
the item presented in the picture" and rated each on the Self-Assessment Manikin (SAM) pleasure scale,
1 = extremely pleasant/satisfying ... 9 = completely unhappy/unsatisfied. No physical odor was
presented: the stimulus is the pictured item (stimulus_type = picture_imagined_odor). The 15 food
pictures (taste categories) are not olfactory and are not archived.

The sheet has five blocks, each starting with a title row in column B: "RYGB / NO DRUGS",
"RYGB / DRUGS", "LESS THAN 1 MONTH POST-SURGERY", "AWAITING SURGERY / NO DRUGS",
"AWAITING SURGERY / DRUGS" ('DRUGS' = column 'Mood Altering Meds (Y/N)'). Participant rows are those
whose column A ("Survey #") is an integer; summary rows (count/Mean/SEM/Median) are skipped.

Privacy: free-text comments, the strawberry flag, race/ethnicity, smoking, alcohol, pregnancy,
comorbidity and complication columns are dropped (quasi-identifying or health details not needed
for the odor ratings). Kept: block, surgery type, time since surgery, BMI before/today, sex.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
SRC = HERE / "pone.0199508.s003.xlsx"
# column index in the sheet -> pictured item
ODOR_COLS = {30: "rose", 31: "banana", 32: "coffee", 33: "gasoline"}
HEADER = {30: "Odorant Rating - Rose", 31: "Odorant Rating - Banana", 32: "Odorant Rating - Coffee",
          33: "Odorant Rating - Gasoline", 0: "Survey #", 1: "Time Since Surgery", 2: "Surgery Type",
          3: "BMI Pre-surgery", 4: "BMI Today", 36: "Sex"}
BLOCKS = {"RYGB / NO DRUGS": ("post_surgery", False), "RYGB / DRUGS": ("post_surgery", True),
          "LESS THAN  1 MONTH POST-SURGERY": ("post_surgery_lt_1_month", None),
          "AWAITING SURGERY /  NO DRUGS": ("awaiting_surgery", False),
          "AWAITING SURGERY /  DRUGS": ("awaiting_surgery", True)}


def load():
    x = pd.read_excel(SRC, sheet_name="All data", header=None)
    # verify the column layout against the header row
    hdr = x.iloc[1]
    for i, name in HEADER.items():
        assert str(hdr[i]).strip() == name, (i, hdr[i])
    rows, block = [], None
    for _, r in x.iterrows():
        title = r[1] if isinstance(r[1], str) else None
        if title in BLOCKS:
            block = title
            continue
        if isinstance(r[0], int) or (isinstance(r[0], float) and float(r[0]).is_integer()):
            rows.append((block, r))
    return rows


def main():
    rows = load()
    subj, beh = [], []
    for block, r in rows:
        sid = int(r[0])
        group, meds = BLOCKS[block]
        sex = r[36].strip().lower() if isinstance(r[36], str) else None
        subj.append({"Subject": sid, "group": group, "source_block": " ".join(block.split()),
                     "mood_altering_meds": meds, "surgery_type": r[2] if isinstance(r[2], str) else None,
                     "time_since_surgery_months": r[1], "bmi_pre_surgery": r[3], "bmi_today": r[4], "sex": sex})
        for c, item in ODOR_COLS.items():
            beh.append({"Stimulus": item, "Subject": sid, "sam_pleasure_1_9_low_is_pleasant": r[c]})
    s = pd.DataFrame(subj)
    assert s.Subject.is_unique
    s["mood_altering_meds"] = s["mood_altering_meds"].astype("boolean")
    for c in ["time_since_surgery_months", "bmi_pre_surgery", "bmi_today"]:
        s[c] = pd.to_numeric(s[c])
    # Awaiting-surgery participants have 'Time Since Surgery' = 0 in the sheet (all 54): not applicable,
    # so blank rather than 0 (STANDARDS §8: never encode missing as 0).
    assert (s.loc[s.group == "awaiting_surgery", "time_since_surgery_months"] == 0).all()
    s.loc[s.group == "awaiting_surgery", "time_since_surgery_months"] = float("nan")
    s = s.set_index("Subject").sort_index()
    b = pd.DataFrame(beh)
    b["sam_pleasure_1_9_low_is_pleasant"] = pd.to_numeric(b["sam_pleasure_1_9_low_is_pleasant"])
    b = b.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")
    st = pd.DataFrame({"Stimulus": list(ODOR_COLS.values())})
    st["name"] = st["Stimulus"].map({"rose": "rose", "banana": "banana", "coffee": "cup of coffee", "gasoline": "gasoline pump"})
    st["stimulus_type"] = "picture_imagined_odor"
    st["source_column"] = [HEADER[c] for c in ODOR_COLS]
    st = st.set_index("Stimulus").sort_index()
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    s.to_csv(HERE / "subjects.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
