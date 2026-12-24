#!/usr/bin/env python
"""Processing workflow for horberg_2025.

Source: Hörberg T, Olofsson JK, Raj R, Laukka EJ, Larsson M (2025) "Free odor identification engages
domain-general cognitive abilities in old adults", Chem Senses 50:bjaf049,
doi:10.1093/chemse/bjaf049, PMCID PMC12603616 (article CC-BY-4.0).

Raw inputs (committed unchanged):
  bjaf049_supplementary_data.pdf  Supplementary data. Supplementary Table 1 = "The 20 most frequent
                                  misnamings of each odor" (free odor naming, Sniffin' TOM, SNAC-K,
                                  n = 2,479 older adults), pages 1-3.
  PMC12603616.xml                 JATS full text (Europe PMC). Table 1 = target odors and the three
                                  cued-identification distractor labels.

Supplementary Table 1 has no ruling lines, so it is parsed from word coordinates (pdfplumber):
each block starts with a header line of four "<odor> N" pairs; the x position of each odor name
and of each "N" fixes that block's label and count columns; each integer in a count column is one
row; label words are attached to the row whose vertical centre is nearest (labels that wrap over
two lines sit half a line above and below their count). Structure is asserted throughout.

Outputs: stimuli.csv (16 odors), behavior_1.csv (16 odors x top-20 misnamings = 320 rows).
No PubChem lookups (Sniffin' Sticks pens have no CIDs). Deterministic, offline.
"""
import hashlib
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pdfplumber

HERE = Path(__file__).resolve().parent
PDF = HERE / "bjaf049_supplementary_data.pdf"
PDF_SHA256 = "f61ba4ed1c24efdaf9bb23c7d14c261888072854cbf1d2c06f1637e907d6e8e2"
XML = HERE / "PMC12603616.xml"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Supplementary Table 1 uses "gasoline" where article Table 1 uses "Petrol" for the same pen (both are
# English translations of the Swedish label; the other 15 names agree). Mapping documented here.
SUPP_TO_TABLE1 = {"gasoline": "petrol"}


def cell_text(el):
    return " ".join("".join(el.itertext()).split())


def table1_targets():
    """Article Table 1: target odor -> [distractor 1, 2, 3], in printed order."""
    text = XML.read_text(encoding="utf-8")
    root = ET.fromstring(text[text.index("<article "):])  # skip DOCTYPE (external DTD not shipped)
    tw = [t for t in root.iter("table-wrap") if t.get("id") == "bjaf049-T1"]
    assert len(tw) == 1
    assert cell_text(tw[0].find("caption")).startswith("Target odors and the corresponding distractors")
    tbl = next(tw[0].iter("table"))
    head = [cell_text(c) for c in tbl.find("thead").iter("th")]
    assert head == ["Target odor", "Distractor 1", "Distractor 2", "Distractor 3"], head
    out = {}
    for tr in tbl.find("tbody").findall("tr"):
        cells = [cell_text(td) for td in tr.findall("td")]
        assert len(cells) == 4, cells
        out[cells[0]] = cells[1:]
    assert len(out) == 16, len(out)
    return out


def supp_table1():
    """Return {odor: [(rank, label, count), ...]} in printed order."""
    assert hashlib.sha256(PDF.read_bytes()).hexdigest() == PDF_SHA256, "raw PDF changed"
    words = []
    with pdfplumber.open(PDF) as pdf:
        for pno in range(3):
            page = pdf.pages[pno]
            ws = page.extract_words()
            text = " ".join(w["text"] for w in ws)
            if pno == 0:
                assert "Supplementary Table 1. The 20 most frequent misnamings of each odor." in text
                ws = [w for w in ws if w["top"] > next(x["top"] for x in ws if x["text"] == "misnamings")]
            if pno == 2:  # table ends where section 2 starts
                stop = next(x["top"] for x in ws if x["text"] == "Bayesian" and x["x0"] < 120)
                ws = [w for w in ws if w["top"] < stop - 15]
            words += [dict(w, page=pno) for w in ws]

    # Header lines: exactly four "N" tokens on one line of a page.
    lines = {}
    for w in words:
        lines.setdefault((w["page"], round(w["top"], 1)), []).append(w)
    headers = sorted(k for k, ws in lines.items() if sum(x["text"] == "N" for x in ws) == 4)
    assert len(headers) == 4, f"expected 4 header lines, found {len(headers)}"

    result = {}
    for h, (page, top) in enumerate(headers):
        hw = sorted(lines[(page, top)], key=lambda x: x["x0"])
        n_x = [x["x0"] for x in hw if x["text"] == "N"]
        names, cur = [], []
        for x in hw:  # header = name words then "N", four times
            if x["text"] == "N":
                names.append((" ".join(t["text"] for t in cur), cur[0]["x0"]))
                cur = []
            else:
                cur.append(x)
        nxt = headers[h + 1] if h + 1 < len(headers) else None
        body = [w for w in words if w["page"] == page and w["top"] > top + 1
                and (nxt is None or nxt[0] != page or w["top"] < nxt[1] - 1)]
        for k, (odor, name_x) in enumerate(names):
            count_x = n_x[k]
            counts = sorted((w for w in body if abs(w["x0"] - count_x) < 1.0), key=lambda w: w["top"])
            assert all(re.fullmatch(r"\d+", w["text"]) for w in counts), [w["text"] for w in counts]
            assert len(counts) == 20, f"{odor}: {len(counts)} counts"
            labels = [w for w in body if name_x - 1.0 <= w["x0"] < count_x - 1.0]
            rows = [[] for _ in counts]
            for w in labels:
                mid = (w["top"] + w["bottom"]) / 2
                j = min(range(20), key=lambda i: abs(mid - (counts[i]["top"] + counts[i]["bottom"]) / 2))
                assert abs(mid - (counts[j]["top"] + counts[j]["bottom"]) / 2) < 7.0, (odor, w["text"])
                rows[j].append(w)
            entries = []
            for r, (c, ws) in enumerate(zip(counts, rows), start=1):
                assert ws, f"{odor}: empty label at rank {r}"
                label = " ".join(w["text"] for w in sorted(ws, key=lambda w: (round(w["top"]), w["x0"])))
                entries.append((r, label, int(c["text"])))
            assert odor not in result
            result[odor] = entries
    assert len(result) == 16, len(result)
    return result


def main():
    t1 = table1_targets()
    supp = supp_table1()
    t1_lower = {k.lower(): k for k in t1}
    stim_rows, beh_rows = [], []
    for odor in sorted(supp):
        key = SUPP_TO_TABLE1.get(odor, odor)
        assert key in t1_lower, f"{odor!r} not in article Table 1"
        target = t1_lower[key]
        d = t1[target]
        stim_rows.append({
            "Stimulus": key,
            "name": key,
            "raw_name_table1": target,
            "raw_name_supp_table1": odor,
            "stimulus_type": "Sniffin' Sticks pen (Sniffin' TOM)",
            "cued_distractor_1": d[0].lower(),
            "cued_distractor_2": d[1].lower(),
            "cued_distractor_3": d[2].lower(),
        })
        for rank, label, n in supp[odor]:
            beh_rows.append({"Stimulus": key, "rank": rank, "misnaming": label, "n_responses": n})
    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus").sort_index()
    behavior = pd.DataFrame(beh_rows).set_index("Stimulus").sort_index(kind="stable")
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
