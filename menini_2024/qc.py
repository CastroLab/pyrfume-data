#!/usr/bin/env python
"""QC for menini_2024: checks processed tables against the raw Zenodo files; writes qc_report.json.

Independent check of every span: the WebAnno character offsets are re-applied to the plain
texts in <LANG>/source.zip (not used by main.py) and the substring is compared with the span
text reconstructed from tokens (whitespace-normalised).
"""
import io
import json
import re
import unicodedata
import zipfile
from pathlib import Path

import pandas as pd

import main

HERE = Path(__file__).resolve().parent

# Counts printed in the Zenodo/GitHub README table ("Smell words" row), for reconciliation.
README_SMELL_WORDS = {"nl": 1788, "en": 1530, "fr": 845, "de": 2659, "it": 1254, "sl": 1973, "la": 1199}
README_TOTAL_FES = {"nl": 4962, "en": 4023, "fr": 1876, "de": 5885, "it": 2664, "sl": 4445, "la": 2278}


def norm(s):
    return re.sub(r"\s+", " ", unicodedata.normalize("NFC", s)).strip()


def main_qc():
    checks, obs = [], []
    b1 = pd.read_csv(HERE / "behavior_1.csv")
    b2 = pd.read_csv(HERE / "behavior_2.csv")
    st = pd.read_csv(HERE / "stimuli.csv")
    docs = pd.read_csv(HERE / "documents.csv")

    def check(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    check("span ids unique", b1["span_id"].is_unique, f"{len(b1)} spans")
    check("relation endpoints exist", set(b2["governor_span"]) | set(b2["dependent_span"]) <= set(b1["span_id"]),
          f"{len(b2)} relations")
    check("relation labels consistent with span labels",
          (b2["StimulusA"] == b2["governor_span"].map(dict(zip(b1.span_id, b1.Stimulus)))).all()
          and (b2["StimulusB"] == b2["dependent_span"].map(dict(zip(b1.span_id, b1.Stimulus)))).all(), "")
    check("stimuli n_spans equals span counts",
          dict(zip(st.Stimulus, st.n_spans)) == b1["Stimulus"].value_counts().to_dict(), "")
    check("documents n_spans equals span counts",
          (docs.set_index("document")["n_spans"] - b1.groupby("document").size().reindex(docs.document, fill_value=0)).abs().sum() == 0, "")
    check("offsets valid", ((b1.char_end > b1.char_begin) & (b1.char_begin >= 0)).all(), "")
    check("no empty span text", b1["text"].notna().all() and (b1["text"].str.strip() != "").all(), "")

    # Offsets vs plain-text source files
    n_match = n_cmp = n_nosrc = 0
    examples = []
    for zname, (lang, _, _) in sorted(main.RAW.items()):
        outer = zipfile.ZipFile(main.fetch(zname))
        src_name = [n for n in outer.namelist() if n.endswith("/source.zip") and not n.startswith("__MACOSX")][0]
        src = zipfile.ZipFile(io.BytesIO(outer.read(src_name)))
        texts = {}
        for i in src.infolist():
            if i.filename.startswith("__MACOSX") or i.filename.endswith("/"):
                continue
            texts[main.member_name(i).split("/")[-1]] = src.read(i).decode("utf-8-sig", errors="replace")
        d = docs[docs.language == lang].set_index("document")["source_file"]
        sub = b1[b1.language == lang]
        for row in sub.itertuples():
            t = texts.get(d[row.document])
            if t is None:
                n_nosrc += 1
                continue
            n_cmp += 1
            if norm(t[row.char_begin:row.char_end]) == norm(row.text):
                n_match += 1
            elif len(examples) < 5:
                examples.append([row.span_id, row.text, t[row.char_begin:row.char_end]])
    rate = n_match / n_cmp if n_cmp else 0
    check("span text equals source text at offsets (>= 99%)", rate >= 0.99,
          f"{n_match}/{n_cmp} match ({rate:.4f}); {n_nosrc} spans in documents without a plain-text file; mismatches e.g. {examples}")

    # Reconciliation with the README table
    sw = b1[b1.Stimulus == "Smell_Word"].groupby("language").size().to_dict()
    fe = b1[~b1.Stimulus.isin(["Smell_Word", "Unlabeled"])].groupby("language").size().to_dict()
    obs.append({"observation": "README 'Smell words' vs archive Smell_Word spans per language",
                "readme": README_SMELL_WORDS, "archive": sw,
                "note": "Latin matches exactly; other languages have fewer spans in the released WebAnno files than the README table "
                        "(the README table likely counts an earlier or larger annotation state). Files are byte-identical on GitHub and Zenodo."})
    obs.append({"observation": "README 'Total FEs' vs archive frame-element spans per language",
                "readme": README_TOTAL_FES, "archive": fe})
    rep = {"archive": "menini_2024", "checks": checks, "observations": obs,
           "all_pass": all(c["pass"] for c in checks)}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, sort_keys=True) + "\n")
    print(json.dumps({c["check"]: c["pass"] for c in checks}, indent=1))
    print(checks[-1]["detail"][:600])


if __name__ == "__main__":
    main_qc()
