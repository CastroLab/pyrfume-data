#!/usr/bin/env python
"""Processing workflow for wnuk_2020 (Wnuk, Laophairoj & Majid 2020, Linguistics 58(4):937-966;
data Zenodo 23689203).

Input: chao_jaccard.csv, a symmetric 22 x 22 matrix of Chao-Jaccard similarity between Thai smell
terms, used by the authors as input to the hierarchical cluster analysis in Section 6 of the paper
(README_similarity_matrix.txt). No physical odour stimulus: the 'stimuli' are the smell terms.
Output: stimuli.csv (the 22 terms) and behavior_1.csv (231 unordered term pairs, long form).
Deterministic and offline.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Tone-marked / IPA-vowel spellings given in README_similarity_matrix.txt for the four terms whose
# file labels were simplified ('eu'/'euu' for the high back unrounded vowel). Other labels in the
# file have only tone marks removed; their tone-marked forms are not given in the release.
README_SPELLINGS = {"heuun": "hʉ̌ʉn", "men heuun": "měn hʉ̌ʉn", "ap cheun": "àp chʉ́ʉn", "men ap cheun": "měn àp chʉ́ʉn"}


def main():
    m = pd.read_csv(HERE / "chao_jaccard.csv", index_col=0, skipinitialspace=True)
    m.index = m.index.str.strip()
    m.columns = m.columns.str.strip()
    assert list(m.index) == list(m.columns), "row and column labels must be in the same order (README)"
    a = m.to_numpy(dtype=float)
    assert np.allclose(a, a.T) and np.allclose(np.diag(a), 1.0)

    terms = list(m.index)
    st = pd.DataFrame({
        "Stimulus": terms,
        "name": terms,
        "stimulus_type": "odor term (Thai smell vocabulary word)",
        "language": "Thai",
        "spelling_readme": [README_SPELLINGS.get(t, "") for t in terms],
        "matrix_order": range(1, len(terms) + 1),
    }).set_index("Stimulus")

    rows = []
    for i in range(len(terms)):
        for j in range(i + 1, len(terms)):  # unordered pairs; diagonal (1.0 by definition) omitted
            rows.append((terms[i], terms[j], a[i, j]))
    b = pd.DataFrame(rows, columns=["StimulusA", "StimulusB", "chao_jaccard_similarity_0_1"]).set_index("StimulusA")

    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
