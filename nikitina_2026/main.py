#!/usr/bin/env python
"""Processing workflow for nikitina_2026 (English Olfactory Lexicon for NLP and Text Analysis,
Zenodo 18785880, L Nikitina 2026).

Regenerates every [processed] file in manifest.toml from the committed Zenodo CSV
(26_February_Eng_LIWC_Dictionary.csv; identical in content to the .dicx and to the xlsx sheet
'Olfactory Lexicon', which qc.py verifies). Deterministic, offline; no molecules.

The stimulus is an odor WORD (lexicon entry), not a physical odor: 857 English terms tagged by the
author on two dimensions, evaluative character (positive / negative / neutral valence) and odour
source (8 sub-categories). behavior_1.csv is natively wide: one boolean column per tag; the source
marks membership with 1 and leaves non-membership empty (README_source.md), so empty -> False.
Per the README, character_eval = True with no valence column set means valence was intentionally
left unassigned; a derived column valence_unassigned makes that explicit.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
SRC = HERE / "26_February_Eng_LIWC_Dictionary.csv"
TAGS = {
    "character_eval": "character_eval",
    "eval_positive": "eval_positive",
    "eval_negative": "eval_negative",
    "eval_neutral": "eval_neutral",
    "source": "source",
    "source_natural": "source_natural",
    "source_artificial": "source_artificial",
    "source_food_taste": "source_food_taste",
    "source_drinks": "source_drinks",
    "source_flowers/plants/berries/fruits": "source_flowers_plants_berries_fruits",  # '/' removed from name
    "source_animal": "source_animal",
    "source_human": "source_human",
    "source_nature": "source_nature",
}


def main():
    x = pd.read_csv(SRC, dtype={"Entry": str})
    assert list(x.columns) == ["Entry", *TAGS], list(x.columns)
    assert x["Entry"].is_unique and (x["Entry"] == x["Entry"].str.strip()).all()
    b = pd.DataFrame({"Stimulus": x["Entry"]})
    for src, col in TAGS.items():
        assert set(x[src].dropna().unique()) <= {1}, src
        b[col] = x[src].eq(1)
    b["valence_unassigned"] = b["character_eval"] & ~(b["eval_positive"] | b["eval_negative"] | b["eval_neutral"])
    b = b.sort_values("Stimulus").set_index("Stimulus")
    st = pd.DataFrame({"Stimulus": b.index, "name": b.index, "language": "en",
                       "stimulus_type": "odor word (lexicon entry)"}).set_index("Stimulus")
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
