#!/usr/bin/env python
"""Processing workflow for brandao_2025.

Brandão PRP, Pereira DA, Bispo DDC, von Glehn F, Silveira-Moriyama L, Titze-de-Almeida SS, Nakanishi M,
de Araújo FS, Arganaraz ER, Ribeiro AP, dos Santos AL, Titze-de-Almeida R (2025). Sniffin' sticks smell
identification test: exploring measurement properties in an adult Brazilian healthcare professionals
sample. PeerJ 13: e19733. Data: Zenodo 10.5281/zenodo.15384922 (CC-BY-4.0).

Item-level responses (0/1) of 144 participants to the Brazilian-Portuguese Sniffin' Sticks 16-item
identification test. The data file has 15 items: 'orange' was left out because every participant
identified it (paper Table 3: 144 (100%); Table 4 note: "could not be included ... due to the lack of
variability"); its 144 responses are reconstructed here as correct and flagged.
Item answer options come from the article's Table 1 (JATS XML from Europe PMC, CC-BY-4.0).
Deterministic, offline, no PubChem (pens are natural/complex odors without CIDs).
"""
import hashlib
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = {"peerj-104137-raw_data_sniffing_data.csv": "d136680d0cc764a190de9939cb747c3b5c38ecdeb042ec7aea78c300498722fc", "PMC12577572.xml": "e0bda39cee8ce227df6430a693358d532585fec66f3903f3ddd84a9721651f21"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def table1_items():
    """Parse Table 1 (item number, Portuguese options, English options; target in bold)."""
    xml = (HERE / "PMC12577572.xml").read_text(encoding="utf-8")
    s = xml.index('id="table-1"')
    seg = xml[s:xml.index("</table-wrap>", s)]
    out = []
    for row in re.findall(r"<tr>(.*?)</tr>", seg, re.S)[1:]:
        cells = re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)
        for num, desc in (cells[0:2], cells[2:4]):
            n = int(re.sub(r"<[^>]+>", "", num).strip())
            pt, en = re.split(r"\(", desc.replace("<break/>", " "), maxsplit=1)
            en = en.rsplit(")", 1)[0]
            bold_en = re.findall(r"<bold>(.*?)</bold>", en)
            assert len(bold_en) == 1, (n, en)
            clean = lambda x: ", ".join(p.strip() for p in re.sub(r"<[^>]+>", "", x).split(","))
            out.append({"item_number": n, "target_en": bold_en[0].strip(), "options_en": clean(en),
                        "target_pt": re.findall(r"<bold>(.*?)</bold>", pt)[0].strip(), "options_pt": clean(pt)})
    return pd.DataFrame(out).sort_values("item_number")


def main():
    for name, digest in RAW.items():
        assert sha256(HERE / name) == digest, f"sha256 mismatch for {name}"
    items = table1_items()
    assert len(items) == 16
    # Data-file column names -> Table 1 English targets (spelling differences only)
    alias = {"cloves": "clove", "liquorice": "licorice"}
    st = items.assign(Stimulus=items["target_en"].str.lower()).set_index("Stimulus")
    st.insert(0, "name", st.index)
    st["stimulus_type"] = "Sniffin' Sticks identification pen (Brazilian Portuguese descriptor version)"
    st = st[["name", "item_number", "target_pt", "options_en", "options_pt", "stimulus_type"]]

    raw = pd.read_csv(HERE / "peerj-104137-raw_data_sniffing_data.csv", sep=";")
    raw = raw.rename(columns={raw.columns[0]: "Subject"})
    assert raw["Subject"].tolist() == list(range(1, 145))
    long = raw.melt(id_vars="Subject", var_name="raw_item", value_name="v")
    assert set(long["v"].unique()) <= {0, 1}
    long["Stimulus"] = long["raw_item"].map(lambda x: alias.get(x, x))
    assert set(long["Stimulus"]) <= set(st.index)
    long["correct"] = long["v"].astype(bool)
    long["reconstructed"] = False
    missing = sorted(set(st.index) - set(long["Stimulus"]))
    assert missing == ["orange"], missing
    # Orange: 144/144 correct per Table 3, omitted from the data file for lack of variance.
    orange = pd.DataFrame({"Subject": raw["Subject"], "Stimulus": "orange", "correct": True, "reconstructed": True})
    b1 = pd.concat([long[["Stimulus", "Subject", "correct", "reconstructed"]], orange])
    b1 = b1.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    subjects = pd.DataFrame({"Subject": raw["Subject"]}).set_index("Subject")
    subjects["group"] = "healthcare professional (SARS-CoV-2 negative)"

    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
