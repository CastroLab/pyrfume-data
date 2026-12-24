#!/usr/bin/env python
"""Processing workflow for ruda_2024 (Ruda et al. 2024, Nutrients 16:2871; data Zenodo 12783330).

The raw CSV is not committed: it carries the participants' personal login codes (pseudonymous
IDs issued for the online screening). It is downloaded once into a cache outside the archive
(env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/ruda_2024/) and its sha256 is verified.
Participants are recoded S01..S59 in order of first appearance in the file; the login codes are
not written anywhere.

Design (paper, sections 2.1-2.5): 59 participants (30 lean, 29 overweight/obese) played Tetris at
low or high speed (cognitive load) while one of five stimuli was delivered by olfactometer; after
each of 40 trials they rated odour intensity, odour pleasantness and Tetris difficulty on 100 mm
VAS ("not at all" .. "very"). Each stimulus: 4 trials x 2 load levels. Tetris score = rows cleared.
Breathing = breaths per minute from a respiratory belt; SCR = tonic skin-conductance component
(NeuroKit2). Both are event-related values per trial; physiological data of some trials are blank.
"""
import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW_NAME = "Beyond distracted eating_dataset.csv"
RAW_URL = "https://zenodo.org/api/records/12783330/files/Beyond%20distracted%20eating_dataset.csv/content"
RAW_SHA256 = "06ecd674345309fa7313658f0b2aa5d0f078d25541ba9ff0e8b1278ac984462d"

# Stimuli as described in the paper, section 2.2 ("All odor stimuli (but not coffee) were diluted
# with propylene glycol"; the empty stimulus is pure propylene glycol).
STIMULI = [
    # Stimulus, name, stimulus_type, product, concentration_pct, solvent
    ("beef", "beef aroma", "food flavour (commercial aroma)", "Symrise AG, beef aroma type cooked", 10.0, "propylene glycol"),
    ("cheese", "cheese aroma", "food flavour (commercial aroma)", "Symrise AG, pizza aroma type Margherita", 7.5, "propylene glycol"),
    ("coffee", "coffee", "food product", "Edeka, coffee powder, 100% Arabica", 100.0, ""),
    ("empty", "odourless control (pure propylene glycol)", "solvent blank", "propylene glycol", None, "propylene glycol"),
    ("mango", "mango aroma", "food flavour (commercial aroma)", "CPL Aromas Ltd., Mango AR681772", 10.0, "propylene glycol"),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw():
    cache = Path(os.environ.get("PYRFUME_RAW_CACHE", Path.home() / ".cache" / "pyrfume-data" / "ruda_2024"))
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / RAW_NAME
    if not path.exists():
        urllib.request.urlretrieve(RAW_URL, path)
    digest = sha256(path)
    if digest != RAW_SHA256:
        raise RuntimeError(f"{path}: sha256 {digest} != expected {RAW_SHA256}")
    return path


def load_raw():
    return pd.read_csv(fetch_raw(), sep=";", decimal=",")


def subject_codes(raw):
    """Login code -> S01..S59 in order of first appearance (deterministic for the fixed file)."""
    order = list(dict.fromkeys(raw["participant"]))
    return {c: f"S{i:02d}" for i, c in enumerate(order, start=1)}


def main():
    raw = load_raw()
    codes = subject_codes(raw)
    raw["Subject"] = raw["participant"].map(codes)

    st = pd.DataFrame(STIMULI, columns=["Stimulus", "name", "stimulus_type", "product",
                                         "concentration_pct", "solvent"]).set_index("Stimulus")
    assert set(raw["odor"]) == set(st.index)

    subj = raw.drop_duplicates("Subject")
    assert raw.groupby("Subject")[["BMI", "group", "gender"]].nunique().max().max() == 1
    sj = pd.DataFrame({
        "Subject": subj["Subject"],
        "group": subj["group"].map({"lean": "lean", "obese": "overweight_obese"}),  # paper: BMI 25-40 pooled
        "raw_group": subj["group"],
        "gender": subj["gender"],
        "BMI_kg_m2": subj["BMI"],
    }).set_index("Subject").sort_index()

    b = raw.rename(columns={"odor": "Stimulus", "cognitive load": "cognitive_load",
                            "rating_intensity,response": "intensity_0_100",
                            "scale_pleasantness,response": "pleasantness_0_100",
                            "rating_difficulty,response": "difficulty_0_100",
                            "tetris,score": "tetris_rows_cleared",
                            "Breathing": "breathing_rate_bpm",
                            "SCR": "scr_tonic_source_units"})
    b["source_row"] = range(1, len(b) + 1)
    # rep = 1-4: order of the participant x stimulus x load trials within the file. The file order is
    # not documented as presentation order (6 adjacent same-odour rows contradict the paper's
    # 'no direct repetitions'), so rep is a within-cell counter only.
    b["rep"] = b.groupby(["Subject", "Stimulus", "cognitive_load"]).cumcount() + 1
    b = b[["Stimulus", "Subject", "cognitive_load", "rep", "intensity_0_100", "pleasantness_0_100",
           "difficulty_0_100", "tetris_rows_cleared", "breathing_rate_bpm", "scr_tonic_source_units", "source_row"]]
    b = b.sort_values(["Stimulus", "Subject", "cognitive_load", "rep"]).set_index("Stimulus")

    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    sj.to_csv(HERE / "subjects.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
