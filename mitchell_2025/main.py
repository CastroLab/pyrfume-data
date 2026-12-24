#!/usr/bin/env python
"""Processing workflow for mitchell_2025.

Source: Mitchell E, Mattjie C, Bestwick JP, Barros RC, Schuh AF, Simonet C, Noyce AJ (2025)
"Hyposmia in Parkinson's disease; exploring selective odour loss", NPJ Parkinsons Dis 11:67,
doi:10.1038/s41531-025-00922-3, PMCID PMC11971265 (article CC-BY-4.0).

Raw input: 41531_2025_922_MOESM1_ESM.pdf, the article's Supplementary Information PDF, committed
unchanged. Its Supplementary Table 1 (pages 1-2) gives, for each of the 40 UPSIT items, the mean and
SD of correct identification (0/1 per participant) in 'PD hyposmia' (n=194) and age/sex-matched
'non-PD hyposmia' (n=194) participants of PPMI, plus the chi-squared p-value and the
Benjamini-Hochberg adjusted p-value.

Text is extracted with pdfplumber (needed to read the journal's PDF table without hand
transcription; deterministic for a fixed file). Every row is parsed by one regex and the table's
structure is asserted. No PubChem lookups (UPSIT items have no CIDs). Runs offline.

Outputs:
  stimuli.csv     40 UPSIT items
  behavior_1.csv  item x group (80 rows): proportion correct (mean) and SD
  behavior_2.csv  item (40 rows): chi-squared p-value and adjusted p-value, as published
"""
import hashlib
import re
from pathlib import Path

import pandas as pd
import pdfplumber

HERE = Path(__file__).resolve().parent
RAW = HERE / "41531_2025_922_MOESM1_ESM.pdf"
RAW_SHA256 = "7080b62e1078be560af752df954172e2d6bda365e697967ff8580e6e85ff1cf3"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
N_PER_GROUP = 194  # caption: "PD hyposmia (n=194) and non-PD hyposmia (n=194)"

NUM = r"(\d\.\d{4})"
DEC = r"(\d\.\d{2})"
ROW = re.compile(rf"^([A-Z][A-Za-z /]+?) {NUM} {DEC} {DEC} {DEC} {DEC} (<?\d\.\d{{4}})$")


def table_lines():
    assert hashlib.sha256(RAW.read_bytes()).hexdigest() == RAW_SHA256, "raw PDF changed"
    with pdfplumber.open(RAW) as pdf:
        text = pdf.pages[0].extract_text() + "\n" + pdf.pages[1].extract_text()
    lines = text.splitlines()
    end = next(i for i, l in enumerate(lines) if l.startswith("Supplementary Table 1:"))
    caption = " ".join(lines[end:end + 2])
    assert "per individual UPSIT item" in " ".join(lines[end:end + 4]), caption
    assert "PD hyposmia (n=194)" in caption, caption
    header = " ".join(lines[:6])
    for h in ("‘PD hyposmia’ ‘Non-PD hyposmia’", "UPSIT item p-value", "Mean SD Mean SD"):
        assert h in header, (h, header)
    return lines[:end]


def parse():
    rows = []
    for line in table_lines():
        m = ROW.match(line.strip())
        if m:
            rows.append(m.groups())
    assert len(rows) == 40, f"expected 40 UPSIT items, parsed {len(rows)}"
    names = [r[0] for r in rows]
    assert len(set(names)) == 40, "duplicate item names"
    return rows


def main():
    rows = parse()

    # Stimulus IDs are the item names exactly as printed (the source has no item numbers here).
    stimuli = pd.DataFrame({
        "Stimulus": [r[0] for r in rows],
        "name": [r[0].lower() for r in rows],
        "stimulus_type": "UPSIT item (microencapsulated odorant)",
        "table_row": range(1, 41),  # row order of Supplementary Table 1 (sorted by p-value)
    }).set_index("Stimulus")

    beh1 = []
    for name, p, pd_mean, pd_sd, ctl_mean, ctl_sd, p_adj in rows:
        for group, mean, sd in (("pd_hyposmia", pd_mean, pd_sd), ("non_pd_hyposmia", ctl_mean, ctl_sd)):
            beh1.append({
                "Stimulus": name,
                "group": group,
                "n_subjects": N_PER_GROUP,
                "proportion_correct_0_1": float(mean),
                "proportion_correct_sd": float(sd),
            })
    behavior_1 = pd.DataFrame(beh1).set_index("Stimulus")

    beh2 = []
    for name, p, *_, p_adj in rows:
        censored = p_adj.startswith("<")
        beh2.append({
            "Stimulus": name,
            "p_value_chi2": float(p),  # printed to 4 decimals; "0.0000" (pine) means < 0.00005
            "raw_p_value_chi2": p,
            # "<0.0001" is printed for pine; the bound is kept in p_value_adjusted with the flag below,
            # never as an invented point value.
            "p_value_adjusted_bh": float(p_adj.lstrip("<")),
            "p_value_adjusted_is_upper_bound": censored,
            "raw_p_value_adjusted": p_adj,
        })
    behavior_2 = pd.DataFrame(beh2).set_index("Stimulus")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior_1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    behavior_2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
