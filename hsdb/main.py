#!/usr/bin/env python
"""Processing workflow for hsdb (HSDB 'Odor' and 'Odor Threshold (Complete)' via PubChem PUG-View).

Raw inputs (committed, written by fetch_raw.py; only SourceName == HSDB annotations):
    hsdb_odor_p1.json .. hsdb_odor_p3.json        heading "Odor"
    hsdb_odor_threshold_complete_p1.json          heading "Odor Threshold (Complete)"
plus cids_cache.json (build_cids_cache.py). Runs offline and deterministically.

Outputs:
    stimuli.csv     one row per HSDB record (Stimulus = HSDB record number, PubChem SourceID)
    molecules.csv   PubChem properties of the CIDs PubChem links to those records (from the cache)
    behavior_1.csv  odor character: one row per HSDB "Odor" statement
    behavior_2.csv  odor thresholds: one row per numeric value parsed from an "Odor Threshold
                    (Complete)" statement, or one row per clause/statement that was not parsed

Every rule that turns free text into structured fields is in this file (see ODOR VOCABULARY and
THRESHOLD PARSER below). Text is never edited; raw text is kept next to every derived field.
"""
import json
import re
from pathlib import Path

from decimal import Decimal

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
HSDB = "Hazardous Substances Data Bank (HSDB)"
ODOR_FILES = sorted(HERE.glob("hsdb_odor_p*.json"))
THR_FILES = sorted(HERE.glob("hsdb_odor_threshold_complete_p*.json"))


# ----------------------------------------------------------------------------------------------
# Raw loading
# ----------------------------------------------------------------------------------------------
def load(files):
    """Flatten annotations into statements (one per Data item; each has exactly one string)."""
    rows = []
    for f in files:
        for a in json.loads(f.read_text(encoding="utf-8"))["Annotations"]["Annotation"]:
            assert a["SourceName"] == HSDB
            for i, d in enumerate(a["Data"], start=1):
                swm = d["Value"]["StringWithMarkup"]
                assert len(swm) == 1
                rows.append({
                    "Stimulus": int(a["SourceID"]),
                    "statement": i,
                    "raw_text": swm[0]["String"].strip(),
                    "review_status": d.get("Description", ""),
                    "reference": " | ".join(r.strip() for r in d.get("Reference", [])),
                    "anid": int(a["ANID"]),
                    "_name": a["Name"],
                    "_cids": a.get("LinkedRecords", {}).get("CID", []),
                })
    return rows


# ----------------------------------------------------------------------------------------------
# ODOR VOCABULARY (behavior_1.odor_descriptors)
# Transparent rule: lowercase the statement; for each canonical descriptor below, search the listed
# whole-word patterns. A match is dropped if one of "not", "no", "non", "without" is among the two
# words before it (e.g. "not unpleasant", "without the pungency"). Matches are reported as the
# canonical term, unique, sorted, ';'-joined. Hedonic and intensity words (pleasant, strong, faint,
# characteristic, ...) are NOT descriptors and are never extracted. Unmatched text simply yields no
# descriptor; the raw text is always kept.
# ----------------------------------------------------------------------------------------------
VOCAB = {
    "acetic": ["acetic", "acetous"],
    "acrid": ["acrid"],
    "alcoholic": ["alcohol", "alcoholic", "alcohol-like"],
    "aldehydic": ["aldehyde", "aldehydic", "aldehyde-like"],
    "almond": ["almond", "almonds", "almond-like"],
    "amine": ["amine", "amines", "amine-like", "aminelike"],
    "ammonia": ["ammonia", "ammonia-like", "ammoniacal", "ammonical"],
    "anise": ["anise", "anise-like", "anethole"],
    "apple": ["apple", "apple-like"],
    "aromatic": ["aromatic"],
    "balsamic": ["balsamic"],
    "banana": ["banana", "banana-like"],
    "benzene": ["benzene", "benzene-like"],
    "burnt": ["burnt", "burned"],
    "buttery": ["butter", "buttery", "butter-like"],
    "cabbage": ["cabbage", "cabbage-like"],
    "camphor": ["camphor", "camphor-like", "camphoraceous", "camphoric"],
    "caramel": ["caramel", "caramel-like"],
    "chlorine": ["chlorine", "chlorine-like"],
    "chloroform": ["chloroform", "chloroform-like"],
    "citrus": ["citrus", "citrus-like", "lemon", "lemon-like"],
    "coconut": ["coconut", "coconut-like"],
    "earthy": ["earthy"],
    "ester": ["ester", "esters", "ester-like", "esterlike", "estery"],
    "ethereal": ["ethereal", "ether", "ether-like", "etherlike", "etheral"],
    "fatty": ["fatty", "fat-like"],
    "fishy": ["fishy", "fish", "fish-like"],
    "floral": ["floral", "flowery", "flower", "flowers", "flower-like"],
    "fruity": ["fruity", "fruit", "fruit-like", "fruits"],
    "garlic": ["garlic", "garlic-like", "garlicky"],
    "gasoline": ["gasoline", "gasoline-like"],
    "geranium": ["geranium", "geranium-like"],
    "green": ["green"],
    "hay": ["hay", "hay-like"],
    "herbaceous": ["herbaceous", "herbal"],
    "honey": ["honey", "honey-like"],
    "horseradish": ["horseradish", "horseradish-like", "horse radish"],
    "hydrocarbon": ["hydrocarbon", "hydrocarbon-like"],
    "hydrogen sulfide": ["hydrogen sulfide", "hydrogen sulphide"],
    "irritating": ["irritating"],
    "jasmine": ["jasmine", "jasmine-like"],
    "kerosene": ["kerosene", "kerosene-like"],
    "medicinal": ["medicinal"],
    "menthol": ["menthol", "menthol-like"],
    "mercaptan": ["mercaptan", "mercaptans", "mercaptan-like"],
    "minty": ["minty", "mint", "mint-like"],
    "moldy": ["moldy", "mouldy"],
    "musk": ["musk", "musky", "musk-like"],
    "musty": ["musty"],
    "mustard": ["mustard", "mustard-like"],
    "nutty": ["nutty", "nut-like", "nutlike"],
    "oily": ["oily"],
    "onion": ["onion", "onions", "onion-like"],
    "orange": ["orange", "orange-like"],
    "peppermint": ["peppermint", "peppermint-like"],
    "pepper": ["pepper", "peppery", "pepper-like"],
    "petroleum": ["petroleum", "petroleum-like"],
    "phenolic": ["phenolic", "phenol", "phenol-like"],
    "pine": ["pine", "piney", "pine-like", "piny"],
    "pineapple": ["pineapple", "pineapple-like"],
    "pungent": ["pungent"],
    "pyridine": ["pyridine", "pyridine-like"],
    "rancid": ["rancid"],
    "rose": ["rose", "rose-like", "rosy"],
    "rotten egg": ["rotten egg", "rotten eggs", "rotten-egg"],
    "rum": ["rum", "rum-like"],
    "sharp": ["sharp"],
    "skunk": ["skunk", "skunk-like", "skunky"],
    "smoky": ["smoky", "smoke-like", "smokey"],
    "soapy": ["soapy", "soap-like"],
    "solvent": ["solvent", "solvent-like"],
    "sour": ["sour"],
    "spicy": ["spicy", "spicey", "spice-like"],
    "suffocating": ["suffocating"],
    "sulfurous": ["sulfurous", "sulfur", "sulfur-like", "sulphurous", "sulphur"],
    "sweet": ["sweet", "sweetish"],
    "tarry": ["tarry", "tar", "tar-like"],
    "terpene": ["terpene", "terpene-like", "terpenic"],
    "turpentine": ["turpentine", "turpentine-like", "terebinthinate"],
    "urine": ["urine", "urine-like", "urinous"],
    "vanilla": ["vanilla", "vanilla-like"],
    "vinegar": ["vinegar", "vinegar-like"],
    "waxy": ["waxy"],
    "winey": ["winey", "wine", "wine-like", "vinous"],
    "woody": ["woody", "wood"],
}
_VOCAB_RE = {k: re.compile(r"(?<![a-z\-])(" + "|".join(re.escape(p) for p in sorted(v, key=len, reverse=True))
                           + r")(?![a-z])") for k, v in VOCAB.items()}
_NEG_RE = re.compile(r"\b(not|no|non|without)\b(\s+\S+)?\s*$")
ODORLESS_RE = re.compile(r"\bodou?r-?less\b|\bno odou?r\b|\bwithout odou?r\b|\bnon-?odorous\b|^none$")


def odor_descriptors(text):
    t = text.lower()
    found = set()
    for canon, rx in _VOCAB_RE.items():
        for m in rx.finditer(t):
            if not _NEG_RE.search(t[max(0, m.start() - 30):m.start()]):
                found.add(canon)
                break
    return ";".join(sorted(found))


# ----------------------------------------------------------------------------------------------
# THRESHOLD PARSER (behavior_2)
# 1. A statement is split into clauses at ';', at sentence ends ('. ' + capital or '/'), and before
#    ', in air' / ', in water' / 'and in water' style medium switches, and at ', ' followed by a new
#    value ("0.012 ppm= detection in air, 0.049 ppm= recognition in air") or by a new low/high/
#    irritating label ("Odor threshold low= 12 mg/cu-m, Odor threshold high= 300 mg/cu-m, ...").
# 2. Numbers: plain (2,500 / .43 / 4.5), scientific ("2.90x10-5", "1.00X10+2", "7.00x10(-1)",
#    "4.68 x 10+1"), and ranges "a-b", "a to b", "between a and b" sharing one unit.
# 3. A value mention = number or range followed by a recognised unit (UNITS). Numbers in "50%" style
#    population tokens are stored in population_pct, not treated as values.
# 4. A clause is 'excluded' if it contains a keyword showing the number is not an odor threshold
#    (EXCLUDE: irritation, taste, TLV, intolerable/strong odor levels, odor index, other media, ...).
# 5. A clause is 'parsed' when every number in it belongs to a value mention and either
#      - it has one mention, or
#      - it has two or more and each is tied to 'low'/'high' (Ruth 1986 style: statistic
#        reported_low / reported_high), or
#      - it has two mentions in different units joined by '=', '(' or 'or' (equivalent values), or
#      - all mentions share one unit and are joined only by ',', 'and', 'or' (a list of values).
#    Anything else with numbers is 'unparsed' (numeric fields blank, clause kept).
#    Statements with no number at all are kept as one 'no_value' row.
# 6. medium: 'air' / 'water' from words in the clause (or in a preceding number-free clause of the same
#    statement, e.g. "Detection, odor, in air; purity not specified: 2.6x10-3 mg/L"); else from the
#    unit when a value in the clause is in an air-concentration unit (mg/m3, ug/m3, uL/L, molecules/cm3;
#    equivalent values in one clause describe the same sample);
#    otherwise blank. Words for both air and water in one clause -> blank.
#    threshold_type: 'recognition' / 'detection' (detect, perception, perceptible, absolute) /
#    'unspecified'; both kinds of word -> 'unspecified'.
# 7. Common units, only where unit and medium are unambiguous (never a temperature/MW assumption):
#      threshold_ppm_v_v  air: ppm, ppm v/v, uL/L (x1); ppb (x1e-3)
#      threshold_mg_m3    air: mg/m3 (x1); ug/m3 (x1e-3); mg/L (x1e3); ug/L (x1); g/L (x1e6)
#      threshold_mg_L     water: mg/L, ppm w/v (x1); ug/L (x1e-3); g/L (x1e3)
#    ppm/ppb in water (w/w vs w/v not stated), mg/kg, mg/m (truncated unit), mg/mL and anything with a
#    blank medium keep value+unit only.
# ----------------------------------------------------------------------------------------------
NUM = r"(?:\d{1,3}(?:,\d{3})+(?!\d)|\d+(?:\.\d+)?|\.\d+)"
SCI = rf"{NUM}(?:\s*[xX×]\s*10\s*(?:\(\s*[-+−]?\s*\d+\s*\)|[-+−]\s*\d+)?)?"
RANGE = rf"(?:between\s+)?(?P<a>{SCI})(?:\s*(?:-|–|to|and|&)\s*(?P<b>{SCI}))?"
UNITS = [  # (regex, canonical unit). Longest / most specific first.
    (r"ppm\s*[,;(]?\s*\(?\s*v\s*/\s*v\s*\)?", "ppm_v_v"),
    (r"ppm\s*[,;(]?\s*\(?\s*w\s*/\s*v\s*\)?", "ppm_w_v"),
    (r"molecules\s*/\s*(?:cu\s*cm|cc|cm3)", "molecules/cm3"),
    (r"(?:mol|moles)\s*/\s*cu\s*cm", "mol/cm3 (as written)"),  # source wording; not converted
    (r"(?:mol|moles)\s*/\s*cu\s*m(?![a-z])", "mol/m3"),
    (r"(?:mol|moles)\s*/\s*l(?![a-z])", "mol/L"),
    (r"mg\s*/\s*(?:cu\s*-?\s*m|m3|m³)(?![a-z])", "mg/m3"),
    (r"(?:ug|µg|μg)\s*/\s*(?:cu\s*-?\s*m|m3|m³)(?![a-z])", "ug/m3"),
    (r"mg\s*/\s*ml(?![a-z])", "mg/mL"),
    (r"mg\s*/\s*kg(?![a-z])", "mg/kg"),
    (r"mg\s*/\s*l(?![a-z])", "mg/L"),
    (r"(?:ug|µg|μg)\s*/\s*l(?![a-z])", "ug/L"),
    (r"(?:ul|µl|μl)\s*/\s*l(?![a-z])", "uL/L"),
    (r"g\s*/\s*l(?![a-z])", "g/L"),
    (r"mg\s*/\s*m(?![a-z0-9³])", "mg/m"),  # truncated unit in source; kept, never converted
    (r"ppm(?![a-z])", "ppm"),
    (r"ppb(?![a-z])", "ppb"),
]
UNIT_RE = "|".join(f"(?P<u{i}>{rx})" for i, (rx, _) in enumerate(UNITS))
MENTION_RE = re.compile(rf"(?<![\w.]){RANGE}\s*(?:{UNIT_RE})", re.I)
ANYNUM_RE = re.compile(rf"(?<![\w.]){SCI}", re.I)
PCT_RE = re.compile(r"(\d+(?:\.\d+)?)\s*%")
# Conditions stated next to a value (temperature, pKa) are not values; they are blanked before the
# stray-number check and recorded in parse_note as 'condition_stated'. The clause text keeps them.
COND_RE = re.compile(r"(?:\bat\s+|@\s*)?\b\d+(?:\.\d+)?(?:\s*-\s*\d+(?:\.\d+)?)?\s*(?:°\s*C|deg\w*\.?(?:\s*C\b)?)"
                     r"|\bpKa\s+of\s+\d+(?:\.\d+)?", re.I)


# Chemical-name locants ("1-nitropropane", "2,4-dibromophenol", "2-NP") are not values either.
LOCANT_RE = re.compile(r"(?<![\w.])\d+(?:,\d+)*-(?=[A-Za-z])")


def blank(regex, text):
    """Replace matches with spaces of equal length (keeps character offsets valid)."""
    return regex.sub(lambda m: " " * len(m.group(0)), text)
AIR_UNITS = {"mg/m3", "ug/m3", "uL/L", "molecules/cm3"}
EXCLUDE = [
    "irritat", "taste", "tlv", "pel", "intoler", "toler", "unpleasant", "strong", "fatigue", "paralysis",
    "odor index", "odour index", "safety class", "safety factor", "noticeable", "non perception",
    "nonperception", "not detect", "undetect", "nonirritant", "organoleptic", "discomfort", "toxic",
    "exposure limit", "distinct odor", "readily", "beer", "butter", "spirits", "milk", " oil", "barely",
    "painful", "nauseat", "symptom", "eyelid", "pungency",
]
_CLAUSE_SPLIT = re.compile(
    r";|\.\s+(?-i:(?=[A-Z/(]))|,\s+(?=(?:and\s+)?\d[\d.,]*\s*(?:[xX]\s*10\S*\s*)?(?:ppm|ppb|mg|ug|ul)\b)|,\s+(?=(?:odou?r\s+)?(?:threshold\s+)?\(?(?:low|high|irritat))|,\s*(?=(?:and\s+)?in\s+(?:air|water)\b)|\s+and\s+(?=in\s+(?:air|water)\b)", re.I)


def to_dec(s):
    """Exact decimal value of a source number string ("2,500", ".43", "2.90x10-5", "2.14X10")."""
    s = s.replace("−", "-").replace(",", "")
    m = re.match(r"^\s*([\d.]+)\s*(?:([xX×])\s*10\s*\(?\s*([-+]?)\s*(\d*)\s*\)?)?\s*$", s)
    mant = Decimal(m.group(1) if not m.group(1).startswith(".") else "0" + m.group(1))
    if not m.group(2):
        return mant
    exp = int(m.group(4)) if m.group(4) else 1  # bare "x10" means times ten
    return mant.scaleb(-exp if m.group(3) == "-" else exp)


def num(d):
    """Decimal -> float without binary noise (0.83, not 0.8300000000000001)."""
    return None if d is None else float(str(d.normalize()))


def medium_of(text):
    t = text.lower()
    air, water = bool(re.search(r"\bair\b", t)), bool(re.search(r"\bwater\b", t))
    return "air" if air and not water else "water" if water and not air else ""


def type_of(text):
    t = text.lower()
    rec = "recogni" in t
    det = bool(re.search(r"detect|percept|perceiv|absolute", t))
    return "recognition" if rec and not det else "detection" if det and not rec else "unspecified"


def qualifier_of(before):
    b = before.lower()[-25:]
    if re.search(r"(<|less than|below|as low as|lower than)\s*$", b):
        return "<"
    if re.search(r"(>|greater than|more than|above|as high as|exceed\w*)\s*$", b):
        return ">"
    if re.search(r"(approx\w*\.?|about|ca\.|~|around|near|close to|on the order of|order of)\s*$", b):
        return "~"
    return ""


def convert(value, unit, medium):
    out = {"threshold_ppm_v_v": None, "threshold_mg_m3": None, "threshold_mg_L": None}
    if medium == "air":
        f = {"ppm": 0, "ppm_v_v": 0, "uL/L": 0, "ppb": -3}.get(unit)
        if f is not None:
            out["threshold_ppm_v_v"] = num(value.scaleb(f))
        f = {"mg/m3": 0, "ug/m3": -3, "mg/L": 3, "ug/L": 0, "g/L": 6}.get(unit)
        if f is not None:
            out["threshold_mg_m3"] = num(value.scaleb(f))
    elif medium == "water":
        f = {"mg/L": 0, "ppm_w_v": 0, "ug/L": -3, "g/L": 3}.get(unit)
        if f is not None:
            out["threshold_mg_L"] = num(value.scaleb(f))
    return out


def mentions(clause):
    out = []
    for m in MENTION_RE.finditer(clause):
        unit = next(UNITS[i][1] for i in range(len(UNITS)) if m.group(f"u{i}"))
        out.append({"start": m.start(), "end": m.end(), "a": m.group("a"), "b": m.group("b"), "unit": unit,
                    "text": m.group(0)})
    return out


def low_high(clause, ms, loose=True):
    """Tie each mention to 'low'/'high' in the gap right after it, else right before it."""
    tags = []
    for i, m in enumerate(ms):
        nxt = ms[i + 1]["start"] if i + 1 < len(ms) else len(clause)
        prv = ms[i - 1]["end"] if i > 0 else 0
        after = clause[m["end"]:nxt][:22].lower()
        before = clause[prv:m["start"]][-30:].lower()
        tight = re.search(r"(?<!as )\b(low|high)\b(?:\s+(?:odou?r\s+)?threshold)?\s*[=:,]?\s*$", before)
        a = re.search(r"^\s*\(\s*(?:odou?r\s+)?(low|high)(?:\s+odou?r)?\s*\)|^\s*(?:odou?r\s+)?(low|high)\b(?!\s+(?:odou?r\s+)?threshold)", after)
        b = re.search(r"(?<!as )\b(low|high)\b[^0-9]*$", before)
        tag = (tight.group(1) if tight else (a.group(1) or a.group(2)) if a else
               (b.group(1) if b and loose else None))
        tags.append(tag)
    return tags


def parse_statement(text):
    """Return a list of row dicts (without statement-level columns)."""
    clauses = [c.strip() for c in _CLAUSE_SPLIT.split(text) if c and c.strip()]
    rows, context = [], ""
    has_number = bool(ANYNUM_RE.search(text))
    for ci, clause in enumerate(clauses, start=1):
        clean = blank(COND_RE, blank(LOCANT_RE, blank(PCT_RE, clause)))
        nums = ANYNUM_RE.findall(clean)
        if not nums:
            context += " " + clause  # number-free clause: carries medium/type words forward
            continue
        base = {"clause": ci, "clause_text": clause}
        low = clause.lower()
        excl = [k for k in EXCLUDE if k in low]
        if excl:
            rows.append({**base, "parse_status": "excluded", "parse_note": "keyword:" + excl[0]})
            continue
        ms = [m for m in mentions(clause) if clean[m["start"]:m["end"]].strip()]
        pcts = PCT_RE.findall(clause)
        cond = clean != blank(LOCANT_RE, blank(PCT_RE, clause))
        rest = clean
        for m in sorted(ms, key=lambda m: -m["start"]):
            rest = rest[:m["start"]] + " " * (m["end"] - m["start"]) + rest[m["end"]:]
        stray = ANYNUM_RE.findall(rest)
        if not ms or stray:
            rows.append({**base, "parse_status": "unparsed",
                         "parse_note": "no_unit" if not ms else "number_without_unit"})
            continue
        if len(pcts) > 1:
            rows.append({**base, "parse_status": "unparsed", "parse_note": "several_percentages"})
            continue
        stats, note = [None] * len(ms), ""
        if len(ms) > 1:
            gaps = [clause[ms[i]["end"]:ms[i + 1]["start"]] for i in range(len(ms) - 1)]
            tags = low_high(clause, ms)
            if all(tags) and {"low", "high"} <= set(tags) and not any(m["b"] for m in ms):
                stats, note = [f"reported_{t}" for t in tags], "low_high"
            elif (len(ms) == 2 and ms[0]["unit"] != ms[1]["unit"] and bool(ms[0]["b"]) == bool(ms[1]["b"])
                  and re.fullmatch(r"\s*(=|\(|\(\s*=|\(\s*or|or|,\s*or|\[)\s*(ca\.|approx\.?|approximately|about)?\s*",
                                   gaps[0], re.I)):
                note = "equivalent_units"
            elif (len({m["unit"] for m in ms}) == 1
                  and all(re.fullmatch(r"\s*(,|and|or|,\s*and|,\s*or)\s*", g, re.I) for g in gaps)):
                note = "list"
            else:
                rows.append({**base, "parse_status": "unparsed", "parse_note": "multiple_values"})
                continue
        elif not ms[0]["b"]:
            tag = low_high(clause, ms, loose=False)[0]
            if tag:
                stats = [f"reported_{tag}"]
        medium = medium_of(clause) or medium_of(context)
        basis = "text" if medium else ""
        units = {m["unit"] for m in ms}
        if units & AIR_UNITS and medium == "water":
            rows.append({**base, "parse_status": "unparsed", "parse_note": "unit_medium_conflict"})
            continue
        if not medium and units & AIR_UNITS:
            medium, basis = "air", "unit"
        ttype = type_of(clause)
        if ttype == "unspecified":
            ttype = type_of(context)
        for m, stat in zip(ms, stats):
            vals = [("value", to_dec(m["a"]))] if not m["b"] else None
            if vals is None:
                a, b = to_dec(m["a"]), to_dec(m["b"])
                vals = [("range_min", min(a, b)), ("range_max", max(a, b))]
            q = qualifier_of(clause[:m["start"]])
            for vstat, v in vals:
                rows.append({
                    **base, "statistic": stat or vstat, "qualifier": q, "value": num(v), "unit": m["unit"],
                    "medium": medium, "medium_basis": basis, "threshold_type": ttype,
                    "population_pct": float(pcts[0]) if pcts else None,
                    **convert(v, m["unit"], medium),
                    "parse_status": "parsed",
                    "parse_note": ";".join(x for x in [note, "range" if m["b"] else "",
                                                       "condition_stated" if cond else "",
                                                       "unit_not_convertible" if m["unit"] in ("mg/m", "mg/mL") else ""] if x),
                    "value_text": m["text"],
                })
    if not rows:
        rows.append({"clause": 0, "clause_text": "", "parse_status": "no_value" if not has_number else "unparsed",
                     "parse_note": "" if not has_number else "numbers_only_in_context"})
    return rows


B2_COLS = ["Stimulus", "statement", "clause", "value_n", "statistic", "qualifier", "value", "unit", "medium",
           "medium_basis", "threshold_type", "population_pct", "threshold_ppm_v_v", "threshold_mg_m3",
           "threshold_mg_L", "parse_status", "parse_note", "value_text", "clause_text", "raw_text",
           "review_status", "reference", "anid"]


# ----------------------------------------------------------------------------------------------
def main():
    odor = load(ODOR_FILES)
    thr = load(THR_FILES)
    cache = json.loads((HERE / "cids_cache.json").read_text())

    # Stimuli: every HSDB record in either heading
    recs = {}
    for r in odor + thr:
        recs.setdefault(r["Stimulus"], (r["_name"], r["_cids"]))
    # Records whose PubChem-linked CID is not a usable structure for the named substance.
    # HSDB 953 CARBON BLACK: PubChem links a 1,035 Da model fragment (CID 172866199, name check
    # 'disagrees'); carbon black is not a discrete molecule, so the stimulus is left unresolved.
    exclude = {953: "PubChem-linked CID 172866199 is a model fragment, not the substance (carbon black)"}
    st = []
    for sid in sorted(recs):
        name, cids = recs[sid]
        lk = cache["lookups"][f"hsdb:{sid}"]
        cid = None if int(sid) in exclude else lk["cid"]
        reason = (exclude[int(sid)] if int(sid) in exclude else "" if cid is not None else
                  "no CID linked by PubChem" if not cids else f"{len(cids)} CIDs linked by PubChem")
        st.append({"Stimulus": sid, "CID": cid, "name": name,
                   "pubchem_linked_cids": ";".join(str(c) for c in cids) if len(cids) > 1 else "",
                   "unresolved_reason": reason,
                   # PubChem-name cross-check of the source CID (build_cids_cache.py): agrees / disagrees /
                   # no_hit. Informational only; it never changes the CID. Group records (e.g. "DIMETHYL
                   # PHENOL", "MONONITROTOLUENES") are linked by PubChem to one representative CID.
                   "cid_name_check": cache["name_crosscheck"].get(f"hsdb:{sid}", {}).get("status", ""),
                   "hsdb_url": f"https://pubchem.ncbi.nlm.nih.gov/source/hsdb/{sid}"})
    stimuli = pd.DataFrame(st).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # Molecules from the frozen cache
    cids = sorted(int(c) for c in stimuli["CID"].dropna().unique())
    molecules = pd.DataFrame([cache["properties"][str(c)] for c in cids]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # behavior_1: odor character
    b1 = pd.DataFrame(odor)
    b1["odorless"] = b1["raw_text"].str.lower().str.strip().str.contains(ODORLESS_RE)
    b1["odor_descriptors"] = b1["raw_text"].map(odor_descriptors)
    b1 = b1.rename(columns={"raw_text": "raw_odor"})
    b1 = b1[["Stimulus", "statement", "raw_odor", "odorless", "odor_descriptors", "review_status",
             "reference", "anid"]].sort_values(["Stimulus", "statement"]).set_index("Stimulus")

    # behavior_2: odor thresholds
    out = []
    for r in thr:
        for n, p in enumerate(parse_statement(r["raw_text"]), start=1):
            out.append({**{k: r[k] for k in ("Stimulus", "statement", "raw_text", "review_status",
                                              "reference", "anid")}, "value_n": n, **p})
    b2 = pd.DataFrame(out).reindex(columns=B2_COLS)
    b2 = b2.sort_values(["Stimulus", "statement", "value_n"]).set_index("Stimulus")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
