#!/usr/bin/env python
"""QC checks for singh_2025 (STANDARDS.md §13). Reads the processed tables, writes qc_report.json."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    st = pd.read_csv(HERE / "stimuli.csv")
    b = pd.read_csv(HERE / "behavior_1.csv")
    checks = []

    def add(name, passed, detail, kind="check"):
        checks.append({"check": name, "kind": kind, "pass": bool(passed), "detail": detail})

    add("n_stimuli", len(st) == 16,
        f"{len(st)} items; paper: '15 different odors ... with a second odorant for peppermint to comprise a total of 16 odorants'")
    add("n_rows", len(b) == 80, f"{len(b)} rows = 16 items x (4 choices + 'No Odor Detected')")
    per_item = b.groupby("Stimulus").agg(n=("response_option", "size"), targets=("is_target", "sum"),
                                         noodor=("is_no_odor_option", "sum"), total=("response_pct_0_100", "sum"))
    add("five_options_per_item", (per_item["n"] == 5).all(), "every item has 5 answer options")
    add("one_target_per_item", (per_item["targets"] == 1).all() and (per_item["noodor"] == 1).all(),
        "exactly one correct option and one 'No Odor Detected' option per item")
    dev = (per_item["total"] - 100).abs()
    add("row_sums_100", dev.max() <= 0.05,
        f"percentages sum to 100 per item within rounding; max |sum-100| = {dev.max():.2f}")
    rng = b["response_pct_0_100"].between(0, 100).all()
    add("range_0_100", rng, f"min {b['response_pct_0_100'].min()}, max {b['response_pct_0_100'].max()}")

    # Percentages are consistent with a denominator of 124 responders (1/124 = 0.806 %), not the 125
    # participants of Table 1. Reported as an observation; no count column is derived from it.
    k = b["response_pct_0_100"] * 124 / 100
    off = (k - k.round()).abs().max()
    add("denominator_124", off < 0.01,
        f"every percentage x 124 / 100 is within {off:.3f} of an integer (Table 1 reports 125 participants)")

    mean_score = b.loc[b["is_target"], "response_pct_0_100"].sum() / 100
    # Observation, not a pass/fail check: the mean score implied by Table 3 (8.565 over 124 responders)
    # does not reproduce Table 1's 8.45 exactly; the paper does not say how the score was computed
    # (e.g. whether both peppermint items count, or the denominator). Kept as released.
    add("mean_score_vs_table1", abs(mean_score - 8.45) < 0.05,
        f"sum of correct-answer proportions = {mean_score:.3f}; Table 1 'Olfactory Score (ScentAware-16) 8.45 ± 3.02'; "
        "difference unexplained by the paper, data kept as released", kind="observation")

    spot = {  # value quoted from Table 3 of the article (PMC12365445) -> archive value
        (1, "banana"): 39.52, (3, "garlic"): 76.61, (7, "coffee"): 66.94, (9, "rose"): 70.97,
        (12, "wood"): 31.45, (15, "leather"): 41.94, (16, "glue"): 19.35,
    }
    ok = all(abs(b[(b.Stimulus == s) & (b.response_option == o)]["response_pct_0_100"].iloc[0] - v) < 1e-9
             for (s, o), v in spot.items())
    add("spot_check_table3", ok, f"{len(spot)} cells compared with Table 3 as rendered on PMC: {spot}")

    pep = st[st["name"] == "peppermint"]["Stimulus"].tolist()
    pep_pct = [float(b[(b.Stimulus == s) & b.is_target]["response_pct_0_100"].iloc[0]) for s in pep]
    add("peppermint_retest_pair", len(pep) == 2, f"peppermint items {pep}, correct {pep_pct} %")

    report = {"archive": "singh_2025", "all_checks_pass": all(c["pass"] for c in checks if c["kind"] == "check"), "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    for c in checks:
        print(("PASS" if c["pass"] else "FAIL") if c["kind"] == "check" else "NOTE", c["check"], "-", c["detail"])


if __name__ == "__main__":
    main()
