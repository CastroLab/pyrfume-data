#!/usr/bin/env python
"""QC for hsdb: reconcile processed tables with the raw PUG-View JSON; write qc_report.json.

Checks: statement/record counts vs raw and download_log.json, every raw statement present exactly once,
seeded random spot checks (raw text and fields re-read from the JSON), CID spot checks against the
HSDB record name, PubChem name cross-check summary (from cids_cache.json), threshold parse coverage,
value-range / unit sanity, reported_low <= reported_high, and CID overlap with the existing archives
abraham_2012, flavornet and goodscents. Offline. Usage: python hsdb/qc.py
"""
import json
import random
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
HSDB = "Hazardous Substances Data Bank (HSDB)"


def raw_statements(pattern):
    out = {}
    for f in sorted(HERE.glob(pattern)):
        for a in json.loads(f.read_text(encoding="utf-8"))["Annotations"]["Annotation"]:
            for i, d in enumerate(a["Data"], start=1):
                out[(int(a["SourceID"]), i)] = {"name": a["Name"], "text": d["Value"]["StringWithMarkup"][0]["String"].strip(),
                                                "ref": " | ".join(d.get("Reference", [])), "desc": d.get("Description", ""),
                                                "cids": a.get("LinkedRecords", {}).get("CID", [])}
    return out


def main():
    rng = random.Random(20261224)
    rep = {"checks": {}}
    log = json.loads((HERE / "download_log.json").read_text())
    st = pd.read_csv(HERE / "stimuli.csv", dtype={"CID": "Int64"})
    mol = pd.read_csv(HERE / "molecules.csv")
    b1 = pd.read_csv(HERE / "behavior_1.csv", keep_default_na=False)
    b2 = pd.read_csv(HERE / "behavior_2.csv", keep_default_na=False)
    cache = json.loads((HERE / "cids_cache.json").read_text())
    ro, rt = raw_statements("hsdb_odor_p*.json"), raw_statements("hsdb_odor_threshold_complete_p*.json")

    # 1. counts vs download log and raw
    by_heading = Counter()
    excluded_other_sources = Counter()
    for p in log["pages"]:
        by_heading[p["heading"]] += p["committed_annotations"]
        for s, n in p["annotations_by_source"].items():
            if s != HSDB:
                excluded_other_sources[f"{p['heading']}: {s}"] += n
    n_rec_o = len({k[0] for k in ro})
    n_rec_t = len({k[0] for k in rt})
    rep["checks"]["counts"] = {
        "odor_annotations_hsdb": by_heading["Odor"], "odor_records_in_raw": n_rec_o,
        "odor_statements_raw": len(ro), "behavior_1_rows": len(b1),
        "threshold_annotations_hsdb": by_heading["Odor Threshold (Complete)"], "threshold_records_in_raw": n_rec_t,
        "threshold_statements_raw": len(rt),
        "behavior_2_statements": int(b2[["Stimulus", "statement"]].drop_duplicates().shape[0]),
        "behavior_2_rows": len(b2), "stimuli": len(st),
        "stimuli_with_cid": int(st["CID"].notna().sum()), "stimuli_unresolved": int(st["CID"].isna().sum()),
        "unresolved_reasons": dict(Counter(st.loc[st["CID"].isna(), "unresolved_reason"].str.replace(r"^\d+ CIDs", "several CIDs", regex=True))),
        "molecules": len(mol), "excluded_non_hsdb_annotations": dict(excluded_other_sources),
        "expected_from_verification": "Odor ~2,356 HSDB annotations on ~2,260 CIDs; Odor Threshold 433 HSDB annotations",
    }
    ok = (by_heading["Odor"] == n_rec_o and len(b1) == len(ro)
          and rep["checks"]["counts"]["behavior_2_statements"] == len(rt) and len(st) == len({k[0] for k in ro} | {k[0] for k in rt}))
    rep["checks"]["counts"]["pass"] = bool(ok)

    # 2. every raw statement present exactly once with identical text
    k1 = list(zip(b1["Stimulus"], b1["statement"]))
    mism1 = [k for k, t in zip(k1, b1["raw_odor"]) if ro[k]["text"] != t]
    b2s = b2.drop_duplicates(["Stimulus", "statement"])
    mism2 = [k for k, t in zip(zip(b2s["Stimulus"], b2s["statement"]), b2s["raw_text"]) if rt[k]["text"] != t]
    rep["checks"]["raw_text_identity"] = {"behavior_1_dupe_keys": len(k1) - len(set(k1)), "behavior_1_mismatch": len(mism1),
                                          "behavior_2_mismatch": len(mism2), "pass": not mism1 and not mism2 and len(k1) == len(set(k1))}

    # 3. spot checks (seeded)
    spots = []
    for i in rng.sample(range(len(b1)), 6):
        r = b1.iloc[i]
        raw = ro[(r["Stimulus"], r["statement"])]
        spots.append({"table": "behavior_1", "Stimulus": int(r["Stimulus"]), "statement": int(r["statement"]),
                      "raw_json": raw["text"], "archive_raw_odor": r["raw_odor"], "archive_descriptors": r["odor_descriptors"],
                      "archive_odorless": r["odorless"], "reference_match": raw["ref"].strip() == r["reference"],
                      "match": raw["text"] == r["raw_odor"]})
    parsed = b2[b2["parse_status"] == "parsed"]
    for i in rng.sample(range(len(parsed)), 8):
        r = parsed.iloc[i]
        raw = rt[(r["Stimulus"], r["statement"])]
        spots.append({"table": "behavior_2", "Stimulus": int(r["Stimulus"]), "statement": int(r["statement"]),
                      "raw_json": raw["text"], "archive": {k: r[k] for k in ["statistic", "qualifier", "value", "unit", "medium",
                                                                              "threshold_type", "threshold_ppm_v_v", "threshold_mg_m3",
                                                                              "threshold_mg_L", "value_text"]},
                      "value_text_in_raw": r["value_text"] in raw["text"]})
    rep["checks"]["spot_checks"] = spots

    # 4. CID spot checks: HSDB record name vs PubChem name/IUPAC of the linked CID
    withcid = st[st["CID"].notna()]
    m = mol.set_index("CID")
    cid_spots = []
    for i in rng.sample(range(len(withcid)), 12):
        r = withcid.iloc[i]
        c = int(r["CID"])
        cid_spots.append({"Stimulus": int(r["Stimulus"]), "hsdb_name": r["name"], "CID": c,
                          "pubchem_name": m.loc[c, "name"], "IUPACName": m.loc[c, "IUPACName"],
                          "name_crosscheck": cache["name_crosscheck"].get(f"hsdb:{r['Stimulus']}", {}).get("status")})
    rep["checks"]["cid_spot_checks"] = cid_spots
    xs = Counter(v["status"] for v in cache["name_crosscheck"].values())
    rep["checks"]["name_crosscheck_summary"] = dict(xs)
    rep["checks"]["name_crosscheck_disagree_examples"] = [
        {"key": k, **{kk: v[kk] for kk in ("name", "name_candidates")}, "source_cid": cache["lookups"][k]["cid"]}
        for k, v in sorted(cache["name_crosscheck"].items(), key=lambda kv: int(kv[0].split(":")[1]))
        if v["status"] == "disagrees"][:25]

    # 5. parse coverage
    stmt_status = b2.groupby(["Stimulus", "statement"])["parse_status"].agg(lambda s: "parsed" if (s == "parsed").any() else s.iloc[0])
    rep["checks"]["threshold_parse_coverage"] = {
        "statements": int(len(stmt_status)),
        "statements_with_ge1_parsed_value": int((stmt_status == "parsed").sum()),
        "statement_status": dict(Counter(stmt_status)),
        "row_status": dict(Counter(b2["parse_status"])),
        "row_notes_top": dict(Counter(b2["parse_note"]).most_common(20)),
        "parsed_values": int(len(parsed)),
        "parsed_with_medium": dict(Counter(parsed["medium"].replace("", "unspecified"))),
        "parsed_threshold_type": dict(Counter(parsed["threshold_type"])),
        "converted_ppm_v_v": int((parsed["threshold_ppm_v_v"] != "").sum()),
        "converted_mg_m3": int((parsed["threshold_mg_m3"] != "").sum()),
        "converted_mg_L": int((parsed["threshold_mg_L"] != "").sum()),
        "records_with_ge1_parsed_value": int(parsed["Stimulus"].nunique()),
    }

    # 6. ranges / units
    v = pd.to_numeric(parsed["value"])
    rep["checks"]["value_ranges"] = {"min": float(v.min()), "max": float(v.max()), "n_nonpositive": int((v <= 0).sum()),
                                     "units": dict(Counter(parsed["unit"]))}
    for col in ("threshold_ppm_v_v", "threshold_mg_m3", "threshold_mg_L"):
        x = pd.to_numeric(parsed[col].replace("", None)).dropna()
        rep["checks"]["value_ranges"][col] = {"n": int(len(x)), "min": float(x.min()), "median": float(x.median()), "max": float(x.max())}
    lh = parsed[parsed["statistic"].isin(["reported_low", "reported_high"])]
    piv = lh.pivot_table(index=["Stimulus", "statement"], columns="statistic", values="value", aggfunc="first")
    piv = piv.apply(pd.to_numeric).dropna()
    bad = piv[piv["reported_low"] > piv["reported_high"]]
    rep["checks"]["low_le_high"] = {"pairs": int(len(piv)), "violations": [
        {"Stimulus": int(a), "statement": int(b), "low": float(r["reported_low"]), "high": float(r["reported_high"])}
        for (a, b), r in bad.iterrows()], "note": "values as printed in HSDB; not corrected"}

    # 7. odor character summary
    rep["checks"]["odor_character"] = {
        "statements": len(b1), "odorless_true": int((b1["odorless"].astype(str) == "True").sum()),
        "with_ge1_descriptor": int((b1["odor_descriptors"] != "").sum()),
        "distinct_descriptors": len({d for s in b1["odor_descriptors"] if s for d in s.split(";")}),
        "top_descriptors": dict(Counter(d for s in b1["odor_descriptors"] if s for d in s.split(";")).most_common(15)),
        "review_status": dict(Counter(b1["review_status"])),
    }

    # 8. overlap with existing archives
    ours = set(mol["CID"])
    ov = {}
    for a in ("abraham_2012", "flavornet", "goodscents"):
        theirs = set(pd.read_csv(HERE.parent / a / "molecules.csv")["CID"].dropna().astype(int))
        ov[a] = {"their_cids": len(theirs), "shared_cids": len(ours & theirs)}
    allthree = set().union(*[set(pd.read_csv(HERE.parent / a / "molecules.csv")["CID"].dropna().astype(int))
                             for a in ("abraham_2012", "flavornet", "goodscents")])
    ov["hsdb_cids"] = len(ours)
    ov["hsdb_cids_in_none_of_the_three"] = len(ours - allthree)
    thr_cids = set(st.loc[st["Stimulus"].isin(parsed["Stimulus"]) & st["CID"].notna(), "CID"].astype(int))
    ab = set(pd.read_csv(HERE.parent / "abraham_2012" / "molecules.csv")["CID"].dropna().astype(int))
    ov["threshold_cids_with_parsed_values"] = len(thr_cids)
    ov["threshold_cids_shared_with_abraham_2012"] = len(thr_cids & ab)
    rep["checks"]["overlap"] = ov

    rep["pass"] = all(c.get("pass", True) for c in rep["checks"].values() if isinstance(c, dict))
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: rep["checks"][k] for k in ("counts", "raw_text_identity", "threshold_parse_coverage", "overlap",
                                                   "name_crosscheck_summary", "low_le_high")}, indent=1, default=str))
    print("PASS" if rep["pass"] else "FAIL")


if __name__ == "__main__":
    main()
