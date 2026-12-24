#!/usr/bin/env python
"""Processing workflow for villiere_2019.

Villière et al. 2019, Data in Brief 24:103725 (doi:10.1016/j.dib.2019.103725); data: Zenodo record
1213610 (doi:10.5281/zenodo.1213610), one xlsx with 8 sheets. 16 French red wines (8 Pinot Noir,
8 Cabernet Franc) characterised by (i) sensory descriptive analysis (16 panelists x 33 odour
descriptors, orthonasal x3 and retronasal x2 repetitions, 0-10 scores), (ii) HS-SPME-GC-MS
quantification of 45 target VOCs (ug/L in the headspace) and (iii) HS-SPME-GC-MS-O by 8 judges
(one run per judge per wine; detection and odour descriptor for 81 odorant zones).

Regenerates every [processed] file in manifest.toml from the committed raw files, deterministically
and offline (molecule properties come from cids_cache.json, built by build_cids_cache.py).

Design
- Stimuli: the 16 wines (natural products, CID blank) and the 81 GC-O odorant zones. A GC-O zone is
  identified by the source by a CAS number (single compound), "A and B" (two compounds reported for
  one zone -> mixtures.csv, no concentrations), "A or B" (isomers not discriminated -> CID blank) or
  an apex linear retention index "ApexI<LRI>" (unidentified -> CID blank).
- behavior_1.csv: panel ratings, long form (wine x panelist x modality x descriptor x repetition).
- behavior_2.csv: GC-O, long form (odorant zone x wine x judge), detected True/False + descriptor.
- physicochemical_1.csv: VOC concentrations, long form (wine x VOC).
"""
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
XLSX = HERE / "Dataset.characterization.flavor.wines_Zenodo_06April2018.xlsx"
XLSX_SHA256 = "a8c4472f0759b55e510239436172924d8d9980ff4c2b3a34f5f7692e88ad4a2f"
ARTICLE = HERE / "PMC6468180.xml"  # Europe PMC full-text JATS XML of the Data in Brief article (CC BY)
ARTICLE_SHA256 = "015d6e019a3259d9f3f8b05f11ee5e44e3e272c4af2410c2a2e707c0b2b70eed"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

WINES = [f"PN{i}" for i in range(1, 9)] + [f"CF{i}" for i in range(1, 9)]
N_GCO_JUDGES = 8
MODALITY = {"ortho": "orthonasal", "retro": "retronasal"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------- CAS handling
CAS_RE = re.compile(r"^(\d{2,7})-(\d{1,2})-(\d)$")


def cas_check_digit_ok(cas):
    """CAS check digit: sum of (position from the right x digit) over the body digits, mod 10."""
    body, check = cas[:-2].replace("-", ""), int(cas[-1])
    return sum(i * int(d) for i, d in enumerate(reversed(body), start=1)) % 10 == check


def normalize_cas(raw):
    """Return a valid CAS RN string or None.

    Rule (stated, applied to every CAS in the source): the middle group of a CAS RN always has two
    digits; a one-digit middle group is the result of a spreadsheet dropping a leading zero and is
    left-padded with '0' (source: List_GC-MS-O gives 2,3-butanedione as "431-3-8"; the GC-MS-O sheet
    and List_VOC give "431-03-8"). The result must pass the CAS check-digit test, else None.
    """
    s = str(raw).strip()
    m = CAS_RE.match(s)
    if not m:
        return None
    cas = f"{m.group(1)}-{m.group(2).zfill(2)}-{m.group(3)}"
    return cas if cas_check_digit_ok(cas) else None


# ---------------------------------------------------------------- source parsing
def clean_text(x):
    """Trim and collapse whitespace; the source has a no-break space in "Dimethyl\xa0Sulfide" (List_VOC)."""
    return " ".join(str(x).replace("\xa0", " ").split())


def read_sheets():
    xl = pd.ExcelFile(XLSX, engine="openpyxl")
    return {s: pd.read_excel(xl, s, header=None) for s in xl.sheet_names}


def wine_factors(sh):
    df = sh["Experimental _factors"]  # sheet name has a space in the source
    df = df.iloc[1:].set_axis(["Wine", "grape_variety", "vintage", "pdo"], axis=1)
    df["vintage"] = df["vintage"].astype(int)
    for c in ("Wine", "grape_variety", "pdo"):
        df[c] = df[c].astype(str).str.strip()
    assert df["Wine"].tolist() == WINES, df["Wine"].tolist()
    return df.set_index("Wine")


def voc_list(sh):
    """List_VOC: name, CAS (45 rows)."""
    df = sh["List_VOC"].set_axis(["name", "cas_raw"], axis=1)
    df["name"] = df["name"].map(clean_text)
    df["CAS"] = df["cas_raw"].map(normalize_cas)
    return df


def gco_list(sh):
    """List_GC-MS-O: 49 named compounds with CAS, then 34 'ApexI<LRI>' rows with no CAS."""
    df = sh["List_GC-MS-O"].set_axis(["name", "cas_raw"], axis=1)
    df["name"] = df["name"].map(clean_text)
    df["CAS"] = df["cas_raw"].map(lambda x: normalize_cas(x) if pd.notna(x) else None)
    return df


def gco_zone_keys(sh):
    """Odorant-zone keys of the GC-MS-O sheet, in column order (81 keys)."""
    keys = []
    for c in sh["GC-MS-O"].iloc[0, 1:]:
        k = str(c).split("_")[0]
        if k not in keys:
            keys.append(k)
    return keys


def parse_zone_key(key):
    """'431-03-8' | 'A and B' | 'A or B' | 'ApexI1001' -> (kind, [CAS...], lri)."""
    m = re.fullmatch(r"ApexI(\d+)", key)
    if m:
        return "unidentified", [], int(m.group(1))
    for sep, kind in ((" and ", "coelution"), (" or ", "ambiguous_isomer")):
        if sep in key:
            parts = [normalize_cas(p) for p in key.split(sep)]
            assert all(parts), key
            return kind, parts, None
    cas = normalize_cas(key)
    assert cas, key
    return "identified", [cas], None


def table4(path=ARTICLE):
    """Article Table 4 (LRI at apex, odorant, CAS). Returns list of (lri, name, cas_text, italic)."""
    root = ET.parse(path).getroot()
    tw = [t for t in root.iter("table-wrap") if t.get("id") == "tbl4"]
    assert len(tw) == 1
    rows = []
    for tr in tw[0].iter("tr"):
        cells = list(tr)
        txt = ["".join(c.itertext()).strip() for c in cells]
        if txt[0] == "LRI":
            continue
        italic = any(c.find(".//italic") is not None for c in cells)
        rows.append((int(txt[0]), txt[1], txt[2], italic))
    assert len(rows) == 44, len(rows)
    return rows


def compound_identifiers():
    """All CAS numbers given by the source with every name it gives them (used by build_cids_cache)."""
    sh = read_sheets()
    names = {}
    for df in (voc_list(sh), gco_list(sh)):
        for n, c in zip(df["name"], df["CAS"]):
            if isinstance(c, str):
                names.setdefault(c, set()).add(n)
    for k in gco_zone_keys(sh):
        for c in parse_zone_key(k)[1]:
            names.setdefault(c, set())
    return {c: sorted(v) for c, v in sorted(names.items())}


# ---------------------------------------------------------------- build tables
def load_cache():
    if not CACHE.exists():
        sys.exit("cids_cache.json missing: run build_cids_cache.py first")
    return json.loads(CACHE.read_text(encoding="utf-8"))


def main():
    for p, h in ((XLSX, XLSX_SHA256), (ARTICLE, ARTICLE_SHA256)):
        assert sha256(p) == h, f"sha256 mismatch for {p.name}"
    sh = read_sheets()
    cache = load_cache()
    cid_of = {cas: v["cid"] for cas, v in cache["lookups"].items()}

    factors = wine_factors(sh)
    vocs = voc_list(sh)
    gl = gco_list(sh)
    assert vocs["CAS"].notna().all() and len(vocs) == 45
    assert gl["CAS"].notna().sum() == 49 and len(gl) == 83
    gco_name = {c: n for c, n in zip(gl["CAS"], gl["name"]) if isinstance(c, str)}
    voc_name = dict(zip(vocs["CAS"], vocs["name"]))

    def cname(cas):
        return gco_name.get(cas) or voc_name.get(cas)

    # LRI from article Table 4. Single-compound rows (roman type) give the LRI of that compound;
    # the two italic rows ("4 (or 3)-Ethylphenol", "p (or m)-Cresol") are tentative isomer
    # identifications and give the LRI only of the matching ambiguous zone of the GC-MS-O sheet.
    t4_single, t4_ambig = {}, {}
    for lri, _name, cas_text, italic in table4():
        cas_all = tuple(sorted(normalize_cas(c) for c in re.findall(r"\d+-\d+-\d", cas_text)))
        assert all(cas_all), cas_text
        if italic:
            t4_ambig[cas_all] = lri
        else:
            assert len(cas_all) == 1
            t4_single[cas_all[0]] = lri

    # ---- stimuli: wines
    rows = []
    for w, f in factors.iterrows():
        rows.append({"Stimulus": w, "CID": None, "Mixture": None,
                     "name": f"red wine {w} ({f.grape_variety}, {f.vintage}, {f.pdo})", "CAS": None,
                     "stimulus_type": "wine", "identification": None, "lri_apex": None, "lri_source": None,
                     "grape_variety": f.grape_variety, "vintage": f.vintage, "pdo": f.pdo, "source_id": w})

    # ---- stimuli: GC-O odorant zones
    mixtures = []
    zone_id = {}
    for key in gco_zone_keys(sh):
        kind, cas_list, lri = parse_zone_key(key)
        # The source joins "123-07-9 and 620-17-7" with "and", but article Table 4 lists this zone in
        # italics as "4 (or 3)-Ethylphenol, 123-07-9 (or 620-17-7)": isomers not discriminated.
        # The article's statement is the more specific one, so the zone is treated as ambiguous.
        if kind == "coelution" and tuple(sorted(cas_list)) in t4_ambig:
            kind = "ambiguous_isomer"
        sid = "GCO_" + key.replace(" and ", "+").replace(" or ", "|")
        sid = "GCO_" + "+".join(cas_list) if kind == "coelution" else sid
        sid = "GCO_" + "|".join(cas_list) if kind == "ambiguous_isomer" else sid
        zone_id[key] = sid
        lri_source = "apex_id" if lri is not None else None
        cid = mixture = None
        if kind == "identified":
            cas = cas_list[0]
            cid = cid_of.get(cas)
            name = cname(cas)
            lri = t4_single.get(cas)
        elif kind == "coelution":
            mixture = sid
            name = " + ".join(cname(c) for c in cas_list)
            got = {t4_single[c] for c in cas_list if c in t4_single}
            lri = got.pop() if len(got) == 1 else None  # only when the listed components agree
            for c in cas_list:
                mixtures.append({"Mixture": mixture, "CID": cid_of.get(c), "name": cname(c), "CAS": c})
        elif kind == "ambiguous_isomer":
            name = " or ".join(cname(c) for c in cas_list)
            lri = t4_ambig.get(tuple(sorted(cas_list)))
        else:
            name = f"unidentified odorant zone (apex LRI {lri})"
        if lri is not None and lri_source is None:
            lri_source = "article_table4"
        rows.append({"Stimulus": sid, "CID": cid, "Mixture": mixture, "name": name,
                     "CAS": (";" if kind == "coelution" else " or ").join(cas_list) or None,
                     "stimulus_type": "gco_odorant_zone", "identification": kind, "lri_apex": lri,
                     "lri_source": lri_source, "grape_variety": None, "vintage": None, "pdo": None,
                     "source_id": key})
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    for c in ("CID", "lri_apex", "vintage"):
        stimuli[c] = stimuli[c].astype("Int64")
    assert stimuli.index.is_unique and len(stimuli) == 16 + 81
    mixtures = pd.DataFrame(mixtures).set_index("Mixture")
    mixtures["CID"] = mixtures["CID"].astype("Int64")

    # ---- subjects
    sens = sh["Sensory_descriptive_analysis"]
    sens_cols = [str(c) for c in sens.iloc[0, 1:]]
    panelists = sorted({c.split("_")[2] for c in sens_cols}, key=lambda s: int(s[len("Panelist"):]))
    assert len(panelists) == 16
    subj = [{"Subject": f"SDA_{p}", "group": "sensory descriptive panel", "source_label": p,
             "site": "USC 1422 GRAPPE, Ecole Supérieure d'Agricultures, Angers, France"} for p in panelists]
    subj += [{"Subject": f"GCO_Judge{j}", "group": "GC-MS-O judges", "source_label": f"Judge{j}",
              "site": "ONIRIS, UMR CNRS 6144 GEPEA, Nantes, France"} for j in range(1, N_GCO_JUDGES + 1)]
    subjects = pd.DataFrame(subj).set_index("Subject")

    # ---- behavior_1: sensory descriptive analysis
    desc_list = [str(x).strip() for x in sh["List_sensory_descriptors"][0]]
    token_to_desc = {d.title().replace(" ", ""): d.lower() for d in desc_list}  # "Bell pepper" -> "BellPepper"
    assert len(token_to_desc) == 33
    body = sens.iloc[1:17]
    assert body[0].astype(str).tolist() == WINES
    # rows 17-19 of the sheet hold only a footnote in column 0 (column-name legend); ignored.
    recs = []
    for j, col in enumerate(sens_cols, start=1):
        senso, mod, pan, tok, rep = col.split("_")
        assert senso == "Senso" and rep[0] == "r", col
        for w, v in zip(WINES, body[j]):
            recs.append((w, f"SDA_{pan}", MODALITY[mod], token_to_desc[tok], int(rep[1:]), float(v)))
    b1 = pd.DataFrame(recs, columns=["Stimulus", "Subject", "modality", "descriptor", "rep", "intensity_0_10"])
    b1 = b1.sort_values(["Stimulus", "Subject", "modality", "descriptor", "rep"],
                        key=lambda s: s.map({w: i for i, w in enumerate(WINES)}) if s.name == "Stimulus"
                        else (s.map(lambda x: int(x.split("Panelist")[1])) if s.name == "Subject" else s))
    b1 = b1.set_index("Stimulus")

    # ---- behavior_2: GC-MS-O
    g = sh["GC-MS-O"]
    gcols = [str(c) for c in g.iloc[0, 1:]]
    gbody = g.iloc[1:].set_axis(["Wine"] + gcols, axis=1)
    assert gbody["Wine"].astype(str).tolist() == WINES
    recs = []
    for key in gco_zone_keys(sh):
        n_src = gbody[f"{key}_Number_of_detection"].astype(int).tolist()
        for wi, w in enumerate(WINES):
            n = 0
            for j in range(1, N_GCO_JUDGES + 1):
                v = gbody[f"{key}_Odor_descriptor_Judge{j}"].iloc[wi]
                det = isinstance(v, str) and v.strip() != ""
                n += det
                raw = v.strip() if det else None
                recs.append((zone_id[key], w, f"GCO_Judge{j}", det, raw.lower() if det else None, raw))
            # a blank descriptor cell means "not detected": checked against the source detection count
            assert n == n_src[wi], (key, w, n, n_src[wi])
    b2 = pd.DataFrame(recs, columns=["Stimulus", "Wine", "Subject", "detected", "odor_descriptor",
                                     "raw_odor_descriptor"]).set_index("Stimulus")

    # ---- physicochemical_1: VOC quantification (ug/L in headspace)
    v = sh["VOC_quantification"]
    assert [str(x) for x in v.iloc[:3, 0]] == ["CAS", "Ion", "Retention_time_(min)"]
    assert v.iloc[3:, 0].astype(str).tolist() == WINES
    recs = []
    for j in range(1, v.shape[1]):
        cas = normalize_cas(v.iloc[0, j])
        assert cas in voc_name, v.iloc[0, j]
        for wi, w in enumerate(WINES):
            recs.append((w, cid_of.get(cas), cas, voc_name[cas], float(v.iloc[3 + wi, j]),
                         int(v.iloc[1, j]), float(v.iloc[2, j])))
    p1 = pd.DataFrame(recs, columns=["Stimulus", "CID", "CAS", "compound", "concentration_ug_L_headspace",
                                     "quant_ion_mz", "retention_time_min"])
    p1["CID"] = p1["CID"].astype("Int64")
    p1 = p1.sort_values(["Stimulus", "compound"], key=lambda s: s.map({w: i for i, w in enumerate(WINES)})
                        if s.name == "Stimulus" else s.str.lower()).set_index("Stimulus")

    # ---- molecules: single-compound zones, co-elution components, quantified VOCs
    cids = set(stimuli["CID"].dropna()) | set(mixtures["CID"].dropna()) | set(p1["CID"].dropna())
    props = cache["properties"]
    mol = pd.DataFrame([props[str(int(c))] for c in sorted(cids)]).set_index("CID")
    mol = mol[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    molecules_path = HERE / "molecules.csv"
    mol.to_csv(molecules_path, **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    p1.to_csv(HERE / "physicochemical_1.csv", **CSV_KW)
    print(f"stimuli {len(stimuli)}, molecules {len(mol)}, mixtures {mixtures.index.nunique()}, "
          f"behavior_1 {len(b1)}, behavior_2 {len(b2)}, physicochemical_1 {len(p1)}")


if __name__ == "__main__":
    main()
