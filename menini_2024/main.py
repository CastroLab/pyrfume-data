#!/usr/bin/env python
"""Processing workflow for menini_2024 (Odeuropa multilingual olfactory benchmark).

Regenerates every [processed] file in manifest.toml from the [raw] files.
Deterministic; no PubChem (no molecular stimuli). See STANDARDS.md §10.

The seven per-language zips are remote [raw] files on Zenodo (record 10599951). They hold
full historical texts, so they are not committed: main.py downloads each one into a cache
directory outside the archive (env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/menini_2024)
only if it is absent, and verifies its sha256 before use.

Each language zip contains <LANG>/webanno.zip (one WebAnno TSV 3.3 `annotation.tsv` per
annotated text or passage) and <LANG>/source.zip (the plain texts; not used). We parse the
annotation layer `custom.Span|label` (frame elements and smell words) and the relation layer
`custom.Relation|label|BT_custom.Span` (links between spans). No text other than the
annotated spans themselves is written out.
"""
import collections
import hashlib
import io
import os
import re
import unicodedata
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("PYRFUME_RAW_CACHE", Path.home() / ".cache" / "pyrfume-data" / "menini_2024"))
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
ZENODO = "https://zenodo.org/api/records/10599951/files/{}/content"

# file name in the Zenodo record -> (ISO 639-1 code, sha256, size in bytes)
RAW = {
    "DE.zip": ("de", "87b1c1a70fb724c8875d20d71a36c8018de261120b1ae9343a79b1b510a24e3e", 5413529),
    "EN.zip": ("en", "697fcf33bac9ffcd7e3c4b988dc828219d1ba39e403404f54d1d6b34355843b6", 1999466),
    "FR.zip": ("fr", "18f19db541776762e02635a83769fee36ef0a3caae01d07178c1d0155504d90f", 809999),
    "IT.zip": ("it", "7e7f0cb818a23bcbb6714bf0142a3d36860b71cebf5cb3fd567b4f4c71f0b3ee", 5051316),
    "Latin.zip": ("la", "b197b931a954224d779d3f8f5a186e648ac550666f2387b084f5522e4554eaf0", 11348086),
    "NL.zip": ("nl", "2e3f2be56453a9806e03fb364af0bfc3423a11f2c5a1b46c900b67f75cd3b1c7", 28541064),
    "SL.zip": ("sl", "65fe2c82b432e504e796f599cf388aab7d5aa223ee9ac373ccf0fbc860519a9c", 6227057),
}

# Span labels of the Odeuropa annotation scheme (Tonelli & Menini 2021, LaTeCH-CLfL).
# Descriptions paraphrase the frame-element definitions of the guidelines.
LABELS = {
    "Smell_Word": ("smell word", "Lexical unit evoking the olfactory frame (e.g. smell, odour, stink, fragrant)"),
    "Smell_Source": ("frame element", "Person, object or place that emits the smell"),
    "Odour_Carrier": ("frame element", "Medium or carrier through which the smell is conveyed (e.g. air, smoke, breath)"),
    "Quality": ("frame element", "Quality or character attributed to the smell (e.g. sweet, offensive)"),
    "Perceiver": ("frame element", "Who perceives the smell"),
    "Evoked_Odorant": ("frame element", "Object or smell evoked or compared to (e.g. 'smells like roses')"),
    "Effect": ("frame element", "Effect of the smell on the perceiver or on the world"),
    "Circumstances": ("frame element", "Circumstances in which the smell is perceived"),
    "Location": ("frame element", "Place where the smell event occurs"),
    "Time": ("frame element", "Time of the smell event"),
    "Creator": ("frame element", "Person or agent that creates the smell (e.g. a perfumer)"),
    "Unlabeled": ("unlabeled span", "Span created in the custom.Span layer with no label value ('*' in the source)"),
}

ESC = re.compile(r"\\(\\|\[|\]|\||_|->|;|\*|t|n)")
PIPE = re.compile(r"(?<!\\)\|")
PIECE = re.compile(r"^(.*?)(?:\[(\d+)\])?$")
BT_REF = re.compile(r"^(\d+-\d+(?:\.\d+)?)(?:\[(\d+)_(\d+)\])?$")


# Annotator copy that duplicates another document of the release: SL webanno.zip holds
# "jsi_annotator1.xmi/annotation.tsv", whose 31 spans (labels, offsets, texts) and relations are
# identical to "Si-Hous-1844-NUKP14041-11.txt". Dropped so the annotations are not counted twice;
# main() asserts the identity before dropping it.
DUPLICATE_DOCS = {("SL.zip", "jsi_annotator1.xmi"): "Si-Hous-1844-NUKP14041-11.txt"}


def unescape(s):
    return ESC.sub(lambda m: {"t": " ", "n": " "}.get(m.group(1), m.group(1)), s)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(name):
    """Return the local path of a remote raw file, downloading it if absent; verify sha256."""
    _, digest, size = RAW[name]
    path = CACHE_DIR / name
    if not path.exists():
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        url = ZENODO.format(urllib.parse.quote(name))
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(url) as r, open(tmp, "wb") as fh:
            fh.write(r.read())
        tmp.rename(path)
    assert path.stat().st_size == size, f"{name}: size mismatch"
    assert sha256(path) == digest, f"{name}: sha256 mismatch"
    return path


def member_name(info):
    """Zip member names without the UTF-8 flag were decoded as cp437 by zipfile: redo as UTF-8."""
    name = info.filename
    if not info.flag_bits & 0x800:
        try:
            name = name.encode("cp437").decode("utf-8")
        except UnicodeError:
            pass
    return unicodedata.normalize("NFC", name)


def parse_tsv(text):
    """Parse one WebAnno TSV 3.3 file. Returns (spans, relations, stats).

    spans: dict key -> {label, tokens: [(begin, end, text, is_subtoken)]}
    relations: list of (governor_key, dependent_key, label)
    """
    layers = [l for l in text.split("\n") if l.startswith("#T_")]
    stats = collections.Counter()
    if not any(l.startswith("#T_SP=custom.Span|") for l in layers):
        return {}, [], stats
    # Column positions: 3 fixed columns, then one column per feature, in header order.
    col, span_col, rel_label_col, rel_bt_col = 3, None, None, None
    for l in layers:
        kind, spec = l[1:].split("=", 1)
        feats = spec.split("|")[1:]
        if spec.startswith("custom.Span|"):
            span_col = col
        if spec.startswith("custom.Relation|"):
            rel_label_col, rel_bt_col = col, col + 1
        col += len(feats)
    spans = {}
    row_spans = collections.defaultdict(list)  # token id -> [(key, has_id)]
    rel_rows = []
    for line in text.split("\n"):
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        tid, offs, tok = f[0], f[1], unescape(f[2])
        b, e = (int(x) for x in offs.split("-"))
        sub = "." in tid
        val = f[span_col] if span_col is not None and len(f) > span_col else "_"
        if val not in ("_", ""):
            for k, piece in enumerate(PIPE.split(val)):
                m = PIECE.match(piece)
                label, sid = unescape(m.group(1)), m.group(2)
                key = ("id", int(sid)) if sid else ("tok", tid, k)
                s = spans.setdefault(key, {"label": label, "tokens": []})
                assert s["label"] == label, f"span {key} has two labels"
                s["tokens"].append((b, e, tok, sub))
                row_spans[tid].append((key, bool(sid)))
        if rel_bt_col is not None and len(f) > rel_bt_col and f[rel_bt_col] not in ("_", ""):
            labs = PIPE.split(f[rel_label_col])
            bts = PIPE.split(f[rel_bt_col])
            assert len(labs) == len(bts), line
            for lab, bt in zip(labs, bts):
                rel_rows.append((tid, unescape(lab), bt))

    def resolve(tid, sid):
        if sid:
            return ("id", sid) if ("id", sid) in spans else None
        cands = [k for k, has_id in row_spans.get(tid, []) if not has_id]
        return cands[0] if len(cands) == 1 else None

    relations = []
    for tid, lab, bt in rel_rows:
        m = BT_REF.match(bt)
        assert m, bt
        gov_tid, gid, did = m.group(1), int(m.group(2) or 0), int(m.group(3) or 0)
        g, d = resolve(gov_tid, gid), resolve(tid, did)
        if g is None or d is None:
            stats["relations_unresolved"] += 1
            continue
        relations.append((g, d, lab))
    return spans, relations, stats


def span_text(tokens):
    """Surface text of a span from its tokens (sub-tokens used only when the span has no full token)."""
    full = [t for t in tokens if not t[3]] or tokens
    full = sorted(set(full))
    out, last = "", None
    for b, e, tok, _ in full:
        if last is not None and b > last:
            out += " "
        out += tok
        last = e
    return out, full[0][0], full[-1][1]


def main():
    docs, span_rows, rel_rows = [], [], []
    stats = collections.Counter()
    for zname in sorted(RAW):
        lang = RAW[zname][0]
        outer = zipfile.ZipFile(fetch(zname))
        inner_name = [n for n in outer.namelist() if n.endswith("/webanno.zip") and not n.startswith("__MACOSX")]
        assert len(inner_name) == 1
        inner = zipfile.ZipFile(io.BytesIO(outer.read(inner_name[0])))
        members = sorted(
            (member_name(i), i) for i in inner.infolist()
            if not i.filename.startswith("__MACOSX") and i.filename.endswith("/annotation.tsv")
        )
        for di, (mname, info) in enumerate(members, start=1):
            doc_id = f"{lang}-{di:04d}"
            # webanno/<document file name>/annotation.tsv
            doc_name = mname.split("/")[-2]
            spans, relations, st = parse_tsv(inner.read(info).decode("utf-8-sig"))
            stats.update(st)
            # Stable span ids: sort by offsets then label.
            keyed = []
            for key, s in spans.items():
                txt, b, e = span_text(s["tokens"])
                label = s["label"]
                label = "Unlabeled" if label == "*" else label
                assert label in LABELS, f"unknown label {label!r} in {doc_name}"
                keyed.append((b, e, label, txt, key))
            keyed.sort(key=lambda r: (r[0], r[1], r[2], r[3], str(r[4])))
            ids = {}
            for k, (b, e, label, txt, key) in enumerate(keyed, start=1):
                sid = f"{doc_id}-{k:04d}"
                ids[key] = sid
                span_rows.append((label, sid, doc_id, lang, b, e, txt))
            seen = set()
            for g, d, lab in relations:
                row = (ids[g], ids[d], lab)
                if row in seen:  # same link stored twice (once per token of a multi-token span)
                    stats["relations_duplicate_dropped"] += 1
                    continue
                seen.add(row)
                rel_rows.append(row)
            docs.append((doc_id, lang, zname, doc_name, len(keyed)))

    # Drop exact duplicate documents (see DUPLICATE_DOCS)
    by_name = {(d[2], d[3]): d[0] for d in docs}
    drop = set()
    for (zname, dup), orig in DUPLICATE_DOCS.items():
        a, b = by_name[(zname, dup)], by_name[(zname, orig)]
        sa = [(r[0], r[4], r[5], r[6]) for r in span_rows if r[2] == a]
        sb = [(r[0], r[4], r[5], r[6]) for r in span_rows if r[2] == b]
        assert sa == sb and sa, f"{dup} is no longer a duplicate of {orig}"
        drop.add(a)
    pref = tuple(f"{d}-" for d in drop)
    span_rows = [r for r in span_rows if r[2] not in drop]
    rel_rows = [r for r in rel_rows if not r[0].startswith(pref)]
    docs = [d for d in docs if d[0] not in drop]

    labels_of = {r[1]: r[0] for r in span_rows}
    spans_df = pd.DataFrame(span_rows, columns=["Stimulus", "span_id", "document", "language",
                                                "char_begin", "char_end", "text"])
    rel_df = pd.DataFrame(rel_rows, columns=["governor_span", "dependent_span", "raw_relation_label"])
    rel_df.insert(0, "StimulusA", rel_df["governor_span"].map(labels_of))
    rel_df.insert(1, "StimulusB", rel_df["dependent_span"].map(labels_of))
    rel_df["relation_label"] = rel_df["raw_relation_label"].replace({"*": ""}).str.lower()
    rel_df = rel_df.sort_values(["governor_span", "dependent_span", "raw_relation_label"])
    rel_df = rel_df[["StimulusA", "StimulusB", "governor_span", "dependent_span", "relation_label", "raw_relation_label"]]
    rel_df["relation_label"] = rel_df["relation_label"].replace({"": None})

    # A frame element "belongs" to the smell word it is linked to; precompute for convenience.
    sw = set(spans_df.loc[spans_df["Stimulus"] == "Smell_Word", "span_id"])
    link = collections.defaultdict(set)
    for g, d in zip(rel_df["governor_span"], rel_df["dependent_span"]):
        if d in sw and g not in sw:
            link[g].add(d)
        elif g in sw and d not in sw:
            link[d].add(g)
    spans_df["linked_smell_words"] = spans_df["span_id"].map(lambda s: ";".join(sorted(link.get(s, ()))) or None)
    spans_df = spans_df.set_index("Stimulus")

    docs_df = pd.DataFrame(docs, columns=["document", "language", "source_zip", "source_file", "n_spans"]).set_index("document")

    counts = spans_df.index.value_counts()
    stim = pd.DataFrame(
        [(lab, lab.replace("_", " ").lower(), LABELS[lab][0], "annotated text span type", LABELS[lab][1], int(counts.get(lab, 0)))
         for lab in LABELS],
        columns=["Stimulus", "name", "annotation_level", "stimulus_type", "description", "n_spans"],
    ).set_index("Stimulus")
    stim = stim[stim["n_spans"] > 0]

    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    docs_df.to_csv(HERE / "documents.csv", **CSV_KW)
    spans_df.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    rel_df.to_csv(HERE / "behavior_2.csv", index=False, **CSV_KW)
    for k, v in sorted(stats.items()):
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
