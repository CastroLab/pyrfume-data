#!/usr/bin/env python
"""Processing workflow for nikitina_2024 (Russian-language olfactory lexicon v2.0, Zenodo 20797397;
lexicon method described in Nikitina 2024, MethodsX 12:102627, doi:10.1016/j.mex.2024.102627).

Regenerates every [processed] file in manifest.toml from the committed Zenodo xlsx. Deterministic,
offline; no molecules.

The stimulus is an odor WORD (lexicon entry), not a physical odor: 975 Russian terms, each tagged by
the author in a three-dimensional taxonomy (evaluative character, action/process, odor origin).
behavior_1.csv is natively wide: one boolean column per taxonomy tag (True = the author assigned the
tag; the source marks membership with 1 and leaves non-membership empty).

Source choice: the xlsx is used. The Zenodo CSV/TSV/JSON exports of the same version are lossy: they
keep only the two columns whose cells are stored as text in the xlsx ('характер', 'акт_излучение')
and drop all tags stored as numbers (e.g. 'абрикос' has no tags in the CSV/JSON but source + natural
+ food origin in the xlsx). qc.py documents this; the CSV is committed only as evidence.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
SRC = HERE / "Olfactory_lexicon_Version_2_0.xlsx"
WORD = "Словарная единица"
# source column -> English column name (translation by the archive author; raw names kept in manifest)
TAGS = {
    "характер": "character_eval",
    "оцен_приятный": "eval_pleasant",
    "оцен_неприятный": "eval_unpleasant",
    "оцен_нейтральный": "eval_neutral",
    "источник": "source",
    "действие_процесс": "action_process",
    "акт_излучение": "action_emission",
    "акт_восприятие": "action_perception",
    "акт_динамика": "action_dynamics",
    "акт_интенсивность": "action_intensity",
    "происх_естественное": "origin_natural",
    "происх_искусственное": "origin_artificial",
    "происх_пищевое_вкусовое": "origin_food_taste",
    "происх_цветы, растения": "origin_flowers_plants",
    "происх_животный мир": "origin_animal_world",
    "происх_человек": "origin_human",
    "происх_природа": "origin_nature",
}


def to_bool(v):
    """1 / '1' / 1.0 -> True; empty or a lone space -> False (non-membership). Anything else fails."""
    if pd.isna(v) or (isinstance(v, str) and v.strip() == ""):
        return False
    if str(v).strip() in {"1", "1.0"}:
        return True
    raise ValueError(f"unexpected tag value {v!r}")


def main():
    x = pd.read_excel(SRC, sheet_name="Sheet1")
    assert list(x.columns) == [WORD, *TAGS], list(x.columns)
    x[WORD] = x[WORD].astype(str).str.strip()
    assert x[WORD].is_unique and (x[WORD] != "").all()
    b = pd.DataFrame({"Stimulus": x[WORD]})
    for src, col in TAGS.items():
        b[col] = x[src].map(to_bool)
    b = b.sort_values("Stimulus").set_index("Stimulus")
    st = pd.DataFrame({"Stimulus": b.index, "name": b.index, "language": "ru",
                       "stimulus_type": "odor word (lexicon entry)"}).set_index("Stimulus")
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
