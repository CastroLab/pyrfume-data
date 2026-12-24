#!/usr/bin/env python
"""QC checks for mitchell_2025 (STANDARDS.md §13). Reads processed tables, writes qc_report.json.

'check' entries must pass. 'observation' entries record internal inconsistencies of the source
table, which is kept as released.
"""
import json
import math
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
N = 194

# The 40 UPSIT answer labels (standard UPSIT item set). Three items are printed with a combined
# label in Supplementary Table 1; mapped here only to check that the set is complete.
UPSIT_40 = {
    "pizza", "bubble gum", "menthol", "cherry", "motor oil", "mint", "banana", "clove", "leather",
    "coconut", "onion", "raspberry", "licorice", "baby powder", "cinnamon", "gasoline", "strawberry",
    "cedar", "chocolate", "wintergreen gum", "flower", "cotton candy", "peach", "garlic", "dill pickle",
    "pineapple", "rubber tire", "orange", "apple", "watermelon", "sandalwood", "grass", "smoke", "pine",
    "grape candy", "lemon", "soap", "natural gas", "rose", "peanut",
}
COMBINED = {"menthol/eucalyptus": "menthol", "licorice/anise": "licorice", "sandalwood/incense": "sandalwood"}


def chi2_p(p1, p2, n=N, yates=False):
    """Two-sided p of a 2x2 chi-squared test from proportions (counts rounded from p*n)."""
    x1, x2 = round(p1 * n), round(p2 * n)
    obs = [[x1, n - x1], [x2, n - x2]]
    col = [x1 + x2, 2 * n - x1 - x2]
    if 0 in col:
        return 1.0
    c = 0.0
    for i in range(2):
        for j in range(2):
            e = n * col[j] / (2 * n)
            d = max(abs(obs[i][j] - e) - (0.5 if yates else 0.0), 0.0)
            c += d * d / e
    return math.erfc(math.sqrt(c / 2))


def main():
    st = pd.read_csv(HERE / "stimuli.csv")
    b1 = pd.read_csv(HERE / "behavior_1.csv")
    b2 = pd.read_csv(HERE / "behavior_2.csv")
    checks = []

    def add(name, passed, detail, kind="check"):
        checks.append({"check": name, "kind": kind, "pass": bool(passed), "detail": detail})

    names = {COMBINED.get(s.lower(), s.lower()) for s in st["Stimulus"]}
    add("upsit_40_items", names == UPSIT_40 and len(st) == 40,
        f"{len(st)} items; set equals the 40 UPSIT answer labels (3 printed with combined labels: {sorted(COMBINED)})")
    add("n_rows", len(b1) == 80 and len(b2) == 40, f"behavior_1 {len(b1)} rows (40 x 2 groups), behavior_2 {len(b2)} rows")
    add("groups", sorted(b1["group"].unique()) == ["non_pd_hyposmia", "pd_hyposmia"]
        and (b1.groupby("Stimulus").size() == 2).all(), "each item has exactly one row per group")
    add("ranges", b1["proportion_correct_0_1"].between(0, 1).all() and b1["proportion_correct_sd"].between(0, 0.51).all()
        and b2["p_value_chi2"].between(0, 1).all() and b2["p_value_adjusted_bh"].between(0, 1).all(),
        f"proportion {b1.proportion_correct_0_1.min()}-{b1.proportion_correct_0_1.max()}, "
        f"SD {b1.proportion_correct_sd.min()}-{b1.proportion_correct_sd.max()}, p in [0,1]")
    add("adjusted_ge_raw", (b2["p_value_adjusted_bh"] + 1e-12 >= b2["p_value_chi2"]).all(),
        "BH-adjusted p >= raw p for every item")
    add("sorted_by_p", b2["p_value_chi2"].is_monotonic_increasing, "rows are in ascending p order as printed")
    sig = sorted(b2.loc[b2.p_value_chi2 < 0.05, "Stimulus"].str.lower())
    paper_sig = sorted(["pine", "cinnamon", "soap", "dill pickle", "grape candy", "chocolate", "licorice/anise"])
    add("significant_items_match_text", sig == paper_sig,
        f"p<0.05 items {sig}; article text: 'correct identification rates for pine, cinnamon, soap, dill pickle, "
        "grape candy, chocolate and licorice/anise were significantly different'")
    adj_sig = sorted(b2.loc[b2.p_value_adjusted_bh < 0.05, "Stimulus"].str.lower())
    add("adjusted_significant_match_text", adj_sig == ["cinnamon", "pine"],
        f"adjusted p<0.05 items {adj_sig}; article text: 'when adjusting for multiple comparisons, only pine and cinnamon'")

    spot = {  # (item, group): (mean, sd) as printed in Supplementary Table 1 (pdftotext -layout reading)
        ("Pine", "pd_hyposmia"): (0.54, 0.47), ("Cinnamon", "non_pd_hyposmia"): (0.29, 0.45),
        ("Licorice/Anise", "pd_hyposmia"): (0.22, 0.41), ("Sandalwood/Incense", "non_pd_hyposmia"): (0.73, 0.44),
        ("Lemon", "pd_hyposmia"): (0.25, 0.43), ("Mint", "non_pd_hyposmia"): (0.43, 0.50),
    }
    ok = True
    for (s, g), (m, sd) in spot.items():
        r = b1[(b1.Stimulus == s) & (b1.group == g)].iloc[0]
        ok &= abs(r.proportion_correct_0_1 - m) < 1e-9 and abs(r.proportion_correct_sd - sd) < 1e-9
    add("spot_check_supp_table1", ok, f"{len(spot)} cells compared with an independent text extraction (poppler pdftotext)")

    # Observations: internal consistency of the published numbers.
    bad_sd = []
    for _, r in b1.iterrows():
        p = r.proportion_correct_0_1
        exp = math.sqrt(p * (1 - p) * N / (N - 1))
        # mean is rounded to 0.01, so allow the SD range over p +/- 0.005, plus 0.005 for SD rounding
        lo = min(math.sqrt(q * (1 - q) * N / (N - 1)) for q in (p - 0.005, p, p + 0.005)) - 0.006
        hi = max(math.sqrt(q * (1 - q) * N / (N - 1)) for q in (p - 0.005, p, p + 0.005)) + 0.006
        if not lo <= r.proportion_correct_sd <= hi:
            bad_sd.append(f"{r.Stimulus}/{r.group}: mean {p} sd {r.proportion_correct_sd} (binomial ~{exp:.3f})")
    add("sd_consistent_with_binary_scores", not bad_sd,
        f"SD of a 0/1 score is fixed by its mean; inconsistent rows: {bad_sd or 'none'}", kind="observation")

    bad_p = []
    for _, r in b2.iterrows():
        a = b1[b1.Stimulus == r.Stimulus].set_index("group")["proportion_correct_0_1"]
        lo, hi = 1.0, 0.0
        for d1 in (-0.005, 0, 0.005):
            for d2 in (-0.005, 0, 0.005):
                for y in (False, True):
                    q = chi2_p(a["pd_hyposmia"] + d1, a["non_pd_hyposmia"] + d2, yates=y)
                    lo, hi = min(lo, q), max(hi, q)
        if not (lo - 0.001 <= r.p_value_chi2 <= hi + 0.001):
            bad_p.append(f"{r.Stimulus}: printed p {r.raw_p_value_chi2}, reproducible range {lo:.4f}-{hi:.4f}")
    add("p_reproducible_from_means", not bad_p,
        f"chi-squared p recomputed from the rounded means (+/-0.005, with/without Yates); outside range: {bad_p or 'none'}",
        kind="observation")

    report = {"archive": "mitchell_2025", "all_checks_pass": all(c["pass"] for c in checks if c["kind"] == "check"),
              "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    for c in checks:
        print(("PASS" if c["pass"] else "FAIL") if c["kind"] == "check" else "NOTE", c["check"], "-", c["detail"])


if __name__ == "__main__":
    main()
