#!/usr/bin/env python
"""Processing workflow for forster_2025.

Forster F et al. (2025) Genome-wide association meta-analysis of human olfactory identification
discovers sex-specific and sex-differential genetic variants. Nat Commun 16:5434.
doi:10.1038/s41467-025-61330-y (PMC12219263, CC BY 4.0).

Regenerates every [processed] file in manifest.toml from the two committed raw files:
  41467_2025_61330_MOESM3_ESM.xlsx  Supplementary Data 1-27 (one sheet each)
  PMC12219263.1.xml                 JATS article (license; Methods text used for test versions)

Deterministic; runs offline. CIDs come only from cids_cache.json (built by build_cids_cache.py
with tools/pubchem_bulk.py). See STANDARDS.md section 10.

Stimuli are the 12 Sniffin' Sticks identification pens common to all four cohorts. They are odour
objects. A CID is given only where Supplementary Data 14 marks the pen as monomolecular
("confirmed solitary component") and does not report a composition change. Other pens are
mixtures whose listed components (from manufacturer safety data sheets, SD14) go in mixtures.csv.
"""
import hashlib
import json
import re
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
XLSX = HERE / "41467_2025_61330_MOESM3_ESM.xlsx"
XML = HERE / "PMC12219263.1.xml"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_SHA256 = {
    XLSX.name: "20e9671559f4bc292e9132c0cb0778cc4eaccb7603e44f9866bc13e1835b806e",
    XML.name: "4938f80d0004959517ffdfbaabf1a725e42cf300beb9f1edd5841bec17f94d0f",
}

# The 12 odours analysed (Methods: "the twelve odours that intersected across all four studies were
# investigated: orange, leather, cinnamon, peppermint, banana, lemon, liquorice, coffee, cloves,
# pineapple, rose and fish"). Order = Supplementary Data 2 row order.
ODOURS = ["orange", "leather", "cinnamon", "peppermint", "banana", "lemon",
          "liquorice", "coffee", "cloves", "pineapple", "rose", "fish"]

# Pen labels in Supplementary Data 14 (16-item kit, upper case, US spelling) for the 12 odours.
SD14_LABEL = {o: o.upper() for o in ODOURS}
SD14_LABEL.update({"liquorice": "LICORICE", "cloves": "CLOVE"})

# Cohort column labels in Supplementary Data 2 -> short Subject IDs.
COHORTS = {"LIFE-Adult": "LIFE-Adult", "CHRIS": "CHRIS",
           "ARIC (European Americans)": "ARIC", "Rhineland Study": "Rhineland"}
# Same cohorts in Supplementary Data 1 column headers.
SD1_COLS = {"LIFE-Adult": "LIFE-Adult", "CHRIS": "CHRIS", "ARIC": "ARIC", "Rhineland Study": "Rhineland"}

# Test version per cohort, from Methods ("Measurement of odour identification"): "determined with
# the Sniffin' Sticks Screening 12 (Rhineland Study, LIFE-Adult, ARIC) or the Sniffin' Sticks
# Screening 16 test (CHRIS)". The sentence is asserted to be present in the XML below.
TEST_VERSION = {"LIFE-Adult": "screening 12", "CHRIS": "screening 16",
                "ARIC": "screening 12", "Rhineland": "screening 12"}
TEST_SENTENCE = ("Sniffin’ Sticks Screening 12 (Rhineland Study, LIFE-Adult, ARIC) or the "
                 "Sniffin’ Sticks Screening 16 test (CHRIS)")

SEX = {"all": "all", "women": "female", "men": "male", "female": "female", "male": "male"}

# Components whose source description is an isomer mixture while PubChem's record for the given CAS
# is a single stereoisomer. The CAS-derived CID is kept (it is PubChem's mapping of the source
# identifier, not a choice) and the mismatch is flagged in mixtures.csv `cid_note` for users.
CID_NOTES = {
    "5392-40-5": "source: citral 'cis und trans'; PubChem CID for this CAS is the (E) isomer (geranial)",
    "111879-80-2": "source: 'e- and z-' isomers; PubChem CID for this CAS is the (12E) isomer",
}

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_raw():
    for name, digest in RAW_SHA256.items():
        got = sha256(HERE / name)
        if got != digest:
            raise SystemExit(f"{name}: sha256 {got} != expected {digest}")


def sheet(name):
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    rows = [list(r) for r in wb[name].iter_rows(values_only=True)]
    wb.close()
    return rows


def clean(v):
    """Cell -> trimmed single-line string ('' for empty)."""
    if v is None:
        return ""
    # A hyphenated word broken across lines in a cell ('cyclohex-3-ene-1-\ncarbaldehyde') is rejoined.
    return " ".join(re.sub(r"-[ \t]*\n\s*", "-", str(v)).split())


def num(v):
    s = clean(v)
    return float(s) if s else None


def cas_valid(cas):
    if not CAS_RE.match(cas):
        return False
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    return sum(int(d) * (i + 1) for i, d in enumerate(reversed(body))) % 10 == check


def clean_cas(raw):
    """Return (cas, note). cas is '' when the cell holds no CAS number."""
    s = clean(raw)
    # SD14 PINEAPPLE / Ethyl maltol is printed '4940-11-8-' (stray trailing hyphen); 4940-11-8 is
    # the valid CAS (checksum passes) of ethyl maltol, the name given in the same row.
    if s.endswith("-") and cas_valid(s.rstrip("-")):
        return s.rstrip("-"), "trailing hyphen removed from source CAS"
    if CAS_RE.match(s):
        if not cas_valid(s):
            return "", f"invalid CAS checksum in source: {s}"
        return s, ""
    return "", ""


PROP_RANGE = re.compile(r"^(>)?(\d+(?:\.\d+)?)-(<)?(\d+(?:\.\d+)?)%$")
PROP_UPPER = re.compile(r"^<(\d+(?:\.\d+)?)%$")


def parse_proportion(raw):
    """SD14 proportion text -> (min_pct, max_pct). Unparseable or blank -> (None, None).

    Bounds are kept as numbers; whether a bound is exclusive ('>0.1-<1%') is kept only in
    raw_proportion. Malformed source strings ('1=>2.5%', '>-.1-<1%') are left unparsed rather
    than guessed.
    """
    s = clean(raw).replace(" ", "")
    m = PROP_RANGE.match(s)
    if m:
        return float(m.group(2)), float(m.group(4))
    m = PROP_UPPER.match(s)
    if m:
        return None, float(m.group(1))
    return None, None


def sd14_components():
    """Supplementary Data 14 rows for the 12 study pens, in source order.

    Returns a DataFrame: Stimulus, component (1..n), CAS, name, raw_cas, raw_proportion,
    synonyms, changed_year, monomolecular, cas_note. Note rows (e.g. LEMON
    "[6 add'l @ >0.1-<1%]") are returned with is_note=True.
    """
    rows = sheet("14 SST components")
    hdr = [clean(c) for c in rows[1]]
    assert hdr[:9] == ["odour", "Changed year", "Monomolecular", "CAS", "Name", "proportion",
                       "Molecular_formula", "odour description", "Synonyms"], hdr
    label_to_stim = {v: k for k, v in SD14_LABEL.items()}
    out, pen, changed, mono = [], None, "", ""
    for r in rows[2:]:
        r = (r + [None] * 9)[:9]
        if clean(r[0]):
            pen = clean(r[0])
            changed, mono = clean(r[1]), clean(r[2])
        if pen not in label_to_stim or not any(clean(c) for c in r[3:9]):
            continue
        raw_cas = clean(r[3])
        cas, note = clean_cas(raw_cas)
        is_note = raw_cas.startswith("[")
        out.append(dict(Stimulus=label_to_stim[pen], CAS=cas, name=clean(r[4]), raw_cas=raw_cas,
                        raw_proportion=clean(r[5]), synonyms=clean(r[8]), changed_year=changed,
                        monomolecular=mono, cas_note=note, is_note=is_note))
    df = pd.DataFrame(out)
    df["component"] = 0
    keep = ~df["is_note"]
    df.loc[keep, "component"] = df[keep].groupby("Stimulus").cumcount() + 1
    return df


def load_cache():
    cache = json.loads(CACHE.read_text(encoding="utf-8"))
    assert cache["resolver"] == "pubchem_bulk"
    return cache


def cid_for(cache, cas):
    if not cas:
        return None
    hit = cache["lookups"].get(cas)
    if hit is None:
        raise SystemExit(f"{cas} missing from cids_cache.json; run build_cids_cache.py")
    return hit["cid"]


def build_stimuli_and_mixtures(cache):
    comp = sd14_components()
    pens = comp.groupby("Stimulus", sort=False)
    stim_rows, mix_rows = [], []
    for o in ODOURS:
        g = pens.get_group(o)
        comps = g[~g["is_note"]]
        notes = g[g["is_note"]]["raw_cas"].tolist()
        changed = g["changed_year"].iloc[0]
        mono = g["monomolecular"].iloc[0].upper() == "YES"
        # A pen gets a CID only if SD14 confirms a single component and reports no composition
        # change. CLOVE is marked monomolecular (eugenol 80-100%) but changed in 2021, after or
        # during cohort testing, so the pen tested cannot be pinned to one molecule: kept as a
        # one-component mixture instead.
        single = mono and not changed and len(comps) == 1
        cid = cid_for(cache, comps["CAS"].iloc[0]) if single else None
        if single and cid is None:
            raise SystemExit(f"{o}: monomolecular pen did not resolve")
        stim_rows.append(dict(
            Stimulus=o, CID=cid, Mixture=None if single else o, name=o,
            sst_label=SD14_LABEL[o],
            confirmed_monomolecular=mono,
            composition_changed_years=changed or None,
            n_listed_components=len(comps),
            components_note="; ".join(notes) or None,
        ))
        if single:
            continue
        for _, c in comps.iterrows():
            lo, hi = parse_proportion(c["raw_proportion"])
            mix_rows.append(dict(
                Mixture=o, component=int(c["component"]), CID=cid_for(cache, c["CAS"]),
                name=c["name"], CAS=c["CAS"] or None,
                concentration_pct_min=lo, concentration_pct_max=hi,
                raw_proportion=c["raw_proportion"] or None,
                raw_cas=c["raw_cas"] if c["raw_cas"] != c["CAS"] else None,
                cid_note=CID_NOTES.get(c["CAS"]),
            ))
    stimuli = pd.DataFrame(stim_rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    stimuli["n_listed_components"] = stimuli["n_listed_components"].astype("Int64")
    mixtures = pd.DataFrame(mix_rows).set_index("Mixture")
    mixtures["CID"] = mixtures["CID"].astype("Int64")
    if mixtures["raw_cas"].isna().all():
        mixtures = mixtures.drop(columns="raw_cas")
    return stimuli, mixtures


def build_molecules(cache, cids):
    cids = sorted({int(c) for c in cids})
    props = cache["properties"]
    rows = [props[str(c)] for c in cids]
    df = pd.DataFrame(rows)[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    return df.set_index("CID").sort_index()


def build_behavior_counts():
    """Supplementary Data 2, top block: correct / incorrect identifications per odour, cohort, sex."""
    rows = sheet("2 Odour identification")
    cohort_hdr = [clean(c) for c in rows[1]]
    col_hdr = [clean(c) for c in rows[2]]
    assert col_hdr[:2] == ["odour", "subgroup"], col_hdr
    cols = {}
    for j in range(2, 10, 2):
        assert col_hdr[j] == "correct" and col_hdr[j + 1] == "incorrect", col_hdr
        cols[COHORTS[cohort_hdr[j]]] = j
    out, odour = [], None
    for r in rows[3:]:
        if not any(clean(c) for c in r):
            break  # blank row separates the count block from the median-score block
        if clean(r[0]):
            odour = clean(r[0])
        raw_sex = clean(r[1])
        for subj, j in cols.items():
            nc, ni = int(r[j]), int(r[j + 1])
            out.append(dict(Stimulus=odour, Subject=subj, sex=SEX[raw_sex], raw_sex=raw_sex,
                            n_correct=nc, n_incorrect=ni, n_tested=nc + ni,
                            proportion_correct=nc / (nc + ni)))
    df = pd.DataFrame(out)
    assert sorted(df["Stimulus"].unique()) == sorted(ODOURS)
    order = {o: i for i, o in enumerate(ODOURS)}
    sex_order = {"all": 0, "female": 1, "male": 2}
    df = df.sort_values(["Stimulus", "Subject", "sex"],
                        key=lambda s: s.map(order) if s.name == "Stimulus"
                        else s.map(sex_order) if s.name == "sex" else s)
    return df.set_index("Stimulus")


def build_behavior_heritability():
    """Supplementary Data 4: LDSC SNP heritability per odour trait and sex (meta-analysis level).

    The 'SCORE' traits (12-item sum score) are not a stimulus and are not included here.
    """
    rows = sheet("4 Heritability")
    hdr = [clean(c) for c in rows[1]]
    assert hdr == ["phenotype", "h2", "h2_se", "intercept", "intercept_se", "lambda", "mean_chisq"], hdr
    out = []
    for r in rows[2:]:
        ph = clean(r[0])
        if not ph:
            continue
        trait, sex = ph.rsplit("_", 1)
        if trait == "SCORE":
            continue
        assert trait in ODOURS, trait
        out.append(dict(Stimulus=trait, sex=SEX[sex], h2_snp_ldsc=num(r[1]), h2_snp_ldsc_se=num(r[2]),
                        ldsc_intercept=num(r[3]), ldsc_intercept_se=num(r[4]),
                        lambda_gc=num(r[5]), mean_chisq=num(r[6])))
    df = pd.DataFrame(out)
    order = {o: i for i, o in enumerate(ODOURS)}
    sex_order = {"all": 0, "female": 1, "male": 2}
    df = df.sort_values(["Stimulus", "sex"],
                        key=lambda s: s.map(order) if s.name == "Stimulus" else s.map(sex_order))
    return df.set_index("Stimulus")


def parse_n(s):
    m = re.fullmatch(r"all ?= ?(\d+), men ?= ?(\d+), women ?= ?(\d+)", s)
    return dict(all=int(m.group(1)), men=int(m.group(2)), women=int(m.group(3)))


def build_subjects():
    """Cohort-level metadata as released in Supplementary Data 1 and 2 (no individual data)."""
    xml = XML.read_text(encoding="utf-8")
    assert TEST_SENTENCE in re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", xml)), "Methods sentence not found"
    sd1 = sheet("1 Study characteristics")
    hdr = [clean(c) for c in sd1[1]]
    assert hdr[0] == "Study name"
    field = {clean(r[0]): [clean(c) for c in r[1:5]] for r in sd1[2:] if clean(r[0])}
    recs = {}
    for j, col in enumerate(hdr[1:5]):
        subj = SD1_COLS[col]
        n_txt = field["Number of samples with phenotype assessments, covariates and genotype"][j]
        age_txt = field["Age (mean, sd), years"][j]
        smk_txt = field["Current smokers"][j]
        if subj == "ARIC":
            # ARIC reports two samples: 'smell item' (single-odour traits) and 'smell score' (sum score).
            m = re.fullmatch(r"White: smell score: (.+), smell item: (.+)", n_txt)
            n_item, n_score = parse_n(m.group(2)), parse_n(m.group(1))
            m = re.fullmatch(r"White, smell score: ([\d.]+) \(([\d.]+)\), smell item: ([\d.]+) \(([\d.]+)\)", age_txt)
            age, sd = float(m.group(3)), float(m.group(4))
            m = re.fullmatch(r"White, smell score \((\d+)\), smell item \((\d+)\)", smk_txt)
            smokers = int(m.group(2))
        else:
            n_item = n_score = parse_n(n_txt)
            m = re.fullmatch(r"([\d.]+) \(([\d.]+)\)", age_txt)
            age, sd = float(m.group(1)), float(m.group(2))
            smokers = int(smk_txt)
        recs[subj] = dict(
            Subject=subj, cohort_name=col, country=field["Country"][j],
            ancestry_included="European",
            study_type=field["Type of Study (Population-based or case-control)"][j].lower(),
            sniffin_sticks_test=TEST_VERSION[subj],
            n_all=n_item["all"], n_female=n_item["women"], n_male=n_item["men"],
            n_score_all=n_score["all"], n_score_female=n_score["women"], n_score_male=n_score["men"],
            age_mean_years=age, age_sd_years=sd, n_current_smokers=smokers,
        )
    # Ethnicity row: ARIC reads "Black and White, only Whites were included in this study"; the
    # paper describes all four as European-ancestry cohorts ("ARIC (European Americans)" in SD2).
    eth = field["Ethnicity"]
    assert eth[0] == eth[1] == eth[3] == "European" and "only Whites were included" in eth[2], eth

    # Supplementary Data 2, lower block: median (IQR) of the 0-12 identification score.
    rows = sheet("2 Odour identification")
    start = next(i for i, r in enumerate(rows) if clean(r[0]) == "trait")
    cohort_hdr = [clean(c) for c in rows[start - 1]]
    sub = None
    for r in rows[start + 1:start + 4]:
        sub = SEX[clean(r[1])]
        for j in range(2, 10, 2):
            s = COHORTS[cohort_hdr[j]]
            recs[s][f"id_score_median_0_12_{sub}"] = int(r[j])
            recs[s][f"id_score_iqr_{sub}"] = int(r[j + 1])
    return pd.DataFrame([recs[s] for s in ["LIFE-Adult", "CHRIS", "ARIC", "Rhineland"]]).set_index("Subject")


def main():
    check_raw()
    cache = load_cache()
    stimuli, mixtures = build_stimuli_and_mixtures(cache)
    cids = list(stimuli["CID"].dropna()) + list(mixtures["CID"].dropna())
    molecules = build_molecules(cache, cids)
    behavior_1 = build_behavior_counts()
    behavior_2 = build_behavior_heritability()
    subjects = build_subjects()

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mixtures.to_csv(HERE / "mixtures.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior_1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    behavior_2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
