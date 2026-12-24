#!/usr/bin/env python
"""QC checks for horberg_2025 (STANDARDS.md §13). Reads processed tables, writes qc_report.json."""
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

    add("n_stimuli", len(st) == 16, f"{len(st)} odors; article: '16-item Sniffin' TOM test', Table 1 lists 16 targets")
    add("n_rows", len(b) == 320 and (b.groupby("Stimulus").size() == 20).all(),
        f"{len(b)} rows = 16 odors x 20 misnamings ('The 20 most frequent misnamings of each odor')")
    add("ranks", all(sorted(g["rank"]) == list(range(1, 21)) for _, g in b.groupby("Stimulus")), "ranks 1-20 per odor")
    mono = all(g.sort_values("rank")["n_responses"].is_monotonic_decreasing for _, g in b.groupby("Stimulus"))
    add("counts_non_increasing", mono, "within each odor, counts are non-increasing in printed order (table is sorted by frequency)")
    add("counts_positive_int", (b["n_responses"] > 0).all(), f"counts {b.n_responses.min()}-{b.n_responses.max()}")
    nonblank = b["misnaming"].astype(str).str.strip().ne("").all()
    add("labels_nonblank", nonblank, "every row has a misnaming label")
    not_target = all((g["misnaming"] != s).all() for s, g in b.groupby("Stimulus"))
    add("misnaming_not_target", not_target, "no misnaming equals its own target name")

    spot = {  # (odor, rank): (label, count) read from `pdftotext -layout` of the same PDF
        ("apple", 1): ("fruit", 269), ("coffee", 1): ("chocolate", 270), ("fish", 5): ("fermented baltic herring", 26),
        ("garlic", 6): ("fermented baltic herring", 18), ("leather", 12): ("moth repellant", 10),
        ("rose", 1): ("perfume", 445), ("pineapple", 1): ("fruit", 311), ("turpentine", 1): ("shoe polish", 124),
        ("petrol", 1): ("turpentine", 85), ("mushroom", 20): ("cucumber", 8), ("peppermint", 20): ("cough drop", 6),
        ("licorice", 14): ("breast caramel", 15),
    }
    bad = []
    for (s, r), (lab, n) in spot.items():
        row = b[(b.Stimulus == s) & (b["rank"] == r)].iloc[0]
        if (row.misnaming, row.n_responses) != (lab, n):
            bad.append((s, r, row.misnaming, row.n_responses))
    add("spot_check_supp_table1", not bad, f"{len(spot)} cells vs independent pdftotext extraction (incl. all 3 wrapped labels); mismatches: {bad or 'none'}")

    dups = [(s, l) for s, g in b.groupby("Stimulus") for l in g["misnaming"][g["misnaming"].duplicated()]]
    add("duplicate_labels_within_odor", not dups, f"duplicate labels within an odor: {dups or 'none'}", kind="observation")
    add("name_mismatch_petrol", True, "Supplementary Table 1 names the pen 'gasoline', article Table 1 'Petrol'; "
        "stored as Stimulus 'petrol' with raw_name_supp_table1 = 'gasoline'", kind="observation")

    report = {"archive": "horberg_2025", "all_checks_pass": all(c["pass"] for c in checks if c["kind"] == "check"),
              "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    for c in checks:
        print(("PASS" if c["pass"] else "FAIL") if c["kind"] == "check" else "NOTE", c["check"], "-", c["detail"])


if __name__ == "__main__":
    main()
