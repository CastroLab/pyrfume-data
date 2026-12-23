#!/usr/bin/env python
"""Processing workflow for frechter_2019.

Frechter S, Bates AS, Tootoonian S, Dolan MJ, Manton J, Jamasb AR, Kohl J, Bock D, Jefferis GSXE
(2019) Functional and anatomical specificity in a higher olfactory centre. eLife 8:e44590.
Whole-cell patch-clamp recordings from Drosophila lateral horn neurons (LHONs, LHLNs) and
antennal lobe projection neurons (PNs) during odour stimulation.

Regenerates every [processed] file in manifest.toml from the [raw] files. Deterministic and
offline: molecules.csv is built from cids_cache.json alone. ``python main.py --build-cache``
(re)creates cids_cache.json with the offline PubChem resolver tools/pubchem_bulk.py (needs
$PUBCHEM_BULK_DIR); it is not needed for a normal run.

Inputs
- raw/elife-44590-supp1.csv (CC-BY-4.0, eLife): "Summary odor response data for recorded neurons
  expressed as baseline subtracted spike rate (Hz)", 406 cells x 45 odour codes.
- raw/elife-44590-supp3.csv (CC-BY-4.0, eLife): skeleton metadata with anatomical cell types (the
  PMC/eLife file named supp3.csv; the article XML caption numbering calls it Supplementary file 4).
- raw/elife-44590-supp5.csv (CC-BY-4.0, eLife): odour codes and their chemical groups.
- GPL_TRIALS part (see below): raw/physplitdata_trial_counts.csv, raw/physplitdata_cells.csv and
  raw/elife-44590-supp2.csv.

Odour identities: the eLife files give only 5-character odour codes. Names are the authors' own
long names for each code (jefferislab/lhns, data-raw/lm/processEPhys.R, `odours.long`), and CAS
numbers, solvents and dilution notes are copied from the authors' odour spreadsheet
(jefferislab/physplit.analysis, Shahar_Odors_new.xls, sheets "Sheet2"/"Sheet3"/"reorderd"). Both
are GPL-3 repositories; only these factual identifiers are used (see manifest `extra`).
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Per-trial spike counts from the physplitdata R package (GPL-3, Zenodo 10.5281/zenodo.3235950),
# extracted by extract_physplitdata.py. Kept switchable so the archive can be reduced to its
# CC-BY-only part (physiology_1.csv) if the maintainers do not accept GPL-3 data.
GPL_TRIALS = False

# code -> (name, CAS, solvent, dilution_note, kind)
#   name: authors' long name (lhns processEPhys.R `odours.long`, same order as the codes).
#   CAS / solvent / dilution_note: Shahar_Odors_new.xls ("A/B -Mineral oil" -> mineral oil,
#   "C/E - Water" -> water). dilution_note is verbatim; the paper's default is "liquid odors were
#   diluted to 0.2% (2 microliter in 1 ml) of mineral oil ... or distilled water; solid odors were
#   dissolved at 2 mg in 1 ml of solvent", with a further 1:8 air dilution.
#   kind: molecule | blank | unresolved
KEY = {
    "OilBl": ("Mineral Oil", "", "mineral oil", "", "blank"),
    "E2Hex": ("trans-2-Hexenal", "6728-26-3", "mineral oil", "", "molecule"),
    "GerAc": ("Geranyl acetate", "105-87-3", "mineral oil", "", "molecule"),
    "Prpyl": ("Propyl acetate", "109-60-4", "mineral oil", "", "molecule"),
    "IPenA": ("Isoamyl acetate", "123-92-2", "mineral oil", "", "molecule"),
    "Et3HB": ("Ethyl 3-hydroxybutyrate", "5405-41-4", "mineral oil", "", "molecule"),
    "Nonnl": ("Nonanal", "124-19-6", "mineral oil", "", "molecule"),
    # Sheet2 lists the solvent as "B -pure"; Sheet3 labels the code "#CiVAc 10%".
    "CiVAc": ("11-cis Vaccenyl Acetate", "6186-98-7", "", "B -pure; #CiVAc 10%", "molecule"),
    "MetSl": ("Methyl salicylate", "119-36-8", "mineral oil", "", "molecule"),
    "HexAc": ("Hexyl acetate", "142-92-7", "mineral oil", "hexyl acetate (4%) 0.4microL/5ML", "molecule"),
    # The spreadsheet code is "#PeEOL"; the recordings use "PeEtA" (same channel 11, same name).
    "PeEtA": ("Phenethyl alcohol", "60-12-8", "mineral oil", "phenethyl alcohol (41.5%) 4 microL/5ML", "molecule"),
    "AceAc": ("Acetoin acetate", "4906-24-5", "mineral oil", "", "molecule"),
    "EtHex": ("Ethyl hexanoate", "123-66-0", "mineral oil", "ethyl hexanoate (2%) 0.2 microL/5ML", "molecule"),
    "2PnAc": ("2-Phenethyl acetate", "103-45-7", "mineral oil", "(2)-Phenethyl acetate 11% 1.1 microL/5ML", "molecule"),
    # Composition not released ("5 Odor Blend (with acetoin?)").
    "5OdMx": ("5 odor mix", "", "mineral oil", "5 Odor Blend (with acetoin?)", "unresolved"),
    "BeZal": ("Benzaldehyde", "100-52-7", "mineral oil", "", "molecule"),
    "bCitr": ("β-Citronellol", "106-22-9", "mineral oil", "", "molecule"),
    "1HxOl": ("1-Hexanol", "111-27-3", "mineral oil", "", "molecule"),
    "Frnsl": ("Farnesol", "4602-84-0", "mineral oil", "", "molecule"),
    "WatBl": ("Water Blank", "", "water", "", "blank"),
    "Cdvrn": ("Cadaverine", "462-94-2", "water", "", "molecule"),
    "Sprmn": ("Spermine", "71-44-3", "water", "", "molecule"),
    "Acoin": ("Acetoin", "513-86-0", "water", "", "molecule"),
    "MtAct": ("Methyl acetate", "79-20-9", "water", "", "molecule"),
    "AcAcd": ("Acetic acid", "64-19-7", "water", "", "molecule"),
    "PrpnA": ("Propionic acid", "79-09-4", "water", "", "molecule"),
    "BtrAc": ("Butyric acid", "107-92-6", "water", "", "molecule"),
    "Amnia": ("Ammonia", "7664-41-7", "water", "Amonia 16micL(25%)/2ml", "molecule"),
    "Pyrdn": ("Pyridine", "110-86-1", "water", "", "molecule"),
    "PAcHd": ("Phenylacetaldehyde", "122-78-1", "water", "", "molecule"),
    # CAS from sheet "reorderd" (Sheet2 leaves it blank).
    "HCL36": ("HCl", "7647-01-0", "water", "HCL 3.6%  10microL/1ML", "molecule"),
    "PAcAc": ("Phenylacetic acid", "103-82-2", "water", "", "molecule"),
    "Vingr": ("Vinegar", "", "water", "Vineger - apple cider  10microL/1ML; #Vingr 1%", "unresolved"),
    "Geosn": ("Geosmin", "16423-19-1", "water", "#Geosn 0.2%", "molecule"),
    # Spreadsheet code "#ViGeO 1%,  0.2%": vinegar + geosmin. Neither component has a CID here
    # (vinegar is a natural product; geosmin is unresolved, see resolve_codes), so no mixtures.csv.
    "VinGe": ("Vinegar and Geosmin mix", "", "water", "#ViGeO 1%,  0.2%", "unresolved"),
    "PEtAm": ("Phenethylamine", "64-04-0", "water", "", "molecule"),
    # Blank1/Blank2/Blank3 and FlyFM are named only by these codes in the sources.
    "ClrBL": ("Blank1", "", "", "", "blank"),
    "ClrB2": ("Blank2", "", "", "", "blank"),
    "FlyFM": ("FlyFM", "", "", "", "unresolved"),
    "EtAmn": ("Ethylamine", "75-04-7", "water", "", "molecule"),
    # "MtAmn" is not expanded anywhere in the sources; left unresolved rather than guessed.
    "MtAmn": ("MtAmn", "", "", "", "unresolved"),
    "Ptscn": ("Putrescine", "110-60-1", "water", "I am using the Dihydrochloride salt", "molecule"),
    "Lnlol": ("Linalool", "78-70-6", "water", "", "molecule"),
    "23BTD": ("2,3-Butanedione", "431-03-8", "water", "", "molecule"),
    "Sprdn": ("Spermidine", "124-20-9", "water", "", "molecule"),
    # Long name "CO2" (no CAS given); looked up by the name "carbon dioxide".
    "CO21P": ("CO2", "", "", "", "molecule"),
    "OilBL": ("Mineral Oil", "", "mineral oil", "", "blank"),
    "Vlncn": ("Valencene", "4630-07-3", "mineral oil", "", "molecule"),
    "MtLrt": ("Methyl laurate", "111-82-0", "mineral oil", "", "molecule"),
    "MtPlt": ("Methyl palmitate", "112-39-0", "mineral oil", "", "molecule"),
    "MtMst": ("Methyl myristate", "124-10-7", "mineral oil", "", "molecule"),
    # Spreadsheet code "4EtGuq".
    "4EGeQ": ("4-Ethylguaiacol", "2785-89-9", "mineral oil", "", "molecule"),
    "NoNNl": ("Nonanal2", "124-19-6", "mineral oil", "#Nonnl Sput1", "molecule"),
    "HeXAC": ("Hexyl acetate", "142-92-7", "mineral oil", "#HexAc Sput2", "molecule"),
    "ClrB1": ("Blank3", "", "", "", "blank"),
    "EtAct": ("Ethyl acetate 10^8", "141-78-6", "mineral oil", "Ethyl acetate 10-8; (20microL-->1ml)*3 -->10microL-->1ml; 8*10-8", "molecule"),
    "E2hex": ("Trans-2-hexenal 10^7", "6728-26-3", "mineral oil", "Trans-2-hexenal 10-7; (20microL-->1ml)*3 -->100microL-->1ml; 8*10-7", "molecule"),
    "2Btnn": ("2-butanone 10^6", "78-93-3", "mineral oil", "2-butanone 10-6; (20microL-->1ml)*3; 8*10-6", "molecule"),
    "MetSL": ("Methyl salicylate 10^6", "119-36-8", "mineral oil", "Methyl salicylate 10-6; (20microL-->1ml)*3; 8*10-6", "molecule"),
}
NAME_LOOKUP = {"CO21P": "carbon dioxide"}  # stimuli identified by name only
GROUP_CLASS = {"PN": "PN", "L": "LHLN", "O": "LHON"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def lookup_name(code):
    """Name sent to the resolver as a confirming identifier: concentration suffix stripped,
    lowercased (the resolver matches synonyms case-insensitively)."""
    if code in NAME_LOOKUP:
        return NAME_LOOKUP[code]
    name = re.sub(r"\s*10\^\d+$", "", KEY[code][0]).replace("β-", "beta-").replace("Nonanal2", "Nonanal")
    return name.lower()


def build_cache():
    """Freeze CAS (and confirming name) lookups with tools/pubchem_bulk.py. Network-free."""
    sys.path.insert(0, str(HERE.parent / "tools"))
    from pubchem_bulk import cids_to_properties, resolve
    mols = [c for c, v in KEY.items() if v[4] == "molecule"]
    cas = sorted({KEY[c][1] for c in mols if KEY[c][1]})
    names = sorted({lookup_name(c) for c in mols})
    hits = resolve(names=names, cas=cas)
    lookups = {}
    for ident in cas + names:
        h = hits[ident]
        lookups[ident] = {"cid": h["best"] if len(h["cids"]) == 1 else None,
                          "via": "cas" if ident in cas else "name", "candidates": h["cids"]}
    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    props = cids_to_properties(cids)
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": "2026-12-23",
             "lookups": dict(sorted(lookups.items())),
             "properties": {str(k): props[k] for k in sorted(props)}}
    CACHE.write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")


def resolve_codes(cache):
    """code -> (CID or None, how). CAS is the primary identifier (STANDARDS §5); the name is a
    second identifier. If both resolve uniquely but disagree, the stimulus is left unresolved
    rather than choosing one. This happens only for geosmin: CAS 16423-19-1 -> CID 15559490
    ((+)-geosmin) but name "geosmin" -> CID 29746 ((-)-geosmin); the sheet gives the CAS usually
    sold as (+/-)-geosmin, which has no separate PubChem record here, so no CID is assigned."""
    lk = cache["lookups"]
    out, conflicts = {}, []
    for code, (name, cas, _, _, kind) in KEY.items():
        if kind != "molecule":
            out[code] = (None, "")
            continue
        n = lk.get(lookup_name(code), {}).get("cid")
        c = lk.get(cas, {}).get("cid") if cas else None
        if c is not None and n is not None and n != c:
            out[code] = (None, "cas_name_conflict")
            conflicts.append((code, c, n))
        elif c is not None:
            out[code] = (c, "cas")
        elif not cas and n is not None:
            out[code] = (n, "name")
        else:
            out[code] = (None, "unresolved")
    assert [x[0] for x in conflicts] == ["Geosn"], conflicts
    return out


def chemical_groups():
    g = pd.read_csv(RAW / "elife-44590-supp5.csv", encoding="utf-8-sig")
    # The released file has 'no' replaced by '0' in two places: header "terpe0id" (terpenoid) and
    # odour code "0nnl" (Nonnl, nonanal; it is the only aldehyde+alkane code missing otherwise).
    g = g.rename(columns={"terpene/terpe0id": "terpene/terpenoid"})
    g["odor"] = g["odor"].replace({"0nnl": "Nonnl"})
    cols = [c for c in g.columns if c != "odor"]
    return {r["odor"]: ";".join(c for c in cols if r[c] == 1) for _, r in g.iterrows()}


def main():
    cache = json.loads(CACHE.read_text(encoding="utf-8"))
    sup = pd.read_csv(RAW / "elife-44590-supp1.csv")
    odour_cols = [c for c in sup.columns if c not in ("id", "group", "functional.cell.type")]

    # 1. Measurements, CC-BY part: the released summary matrix in long form.
    # QC (qc_report.json) shows that each value equals, exactly, max(smoothed PSTH) over 500 ms
    # windows centred 0.80-2.15 s (i.e. spanning 0.55-2.40 s) minus the mean of the windows centred
    # 0.25 and 0.30 s (spanning 0-0.55 s), from physplitdata::smSpikes: the paper's "maximum
    # response in the window 0.55-2.4 s ... compared with a baseline ... 0-0.55 s".
    p1 = sup.melt(id_vars="id", value_vars=odour_cols, var_name="Stimulus",
                  value_name="peak_rate_minus_baseline_Hz").dropna(subset=["peak_rate_minus_baseline_Hz"])
    p1 = p1.rename(columns={"id": "Subject"}).sort_values(["Subject", "Stimulus"])
    p1 = p1[["Stimulus", "Subject", "peak_rate_minus_baseline_Hz"]].set_index("Stimulus")

    tables = {"physiology_1.csv": p1}
    used = set(odour_cols)
    cells = sorted(sup["id"])

    # 2. Measurements, GPL part: per-trial spike counts (one row per cell x presentation x trial).
    if GPL_TRIALS:
        tc = pd.read_csv(RAW / "physplitdata_trial_counts.csv")
        p2 = tc.rename(columns={"cell": "Subject", "odour": "Stimulus", "wave": "presentation"})
        p2 = p2[["Stimulus", "Subject", "presentation", "trial", "valve_dur_ms",
                 "spike_count_0_550ms", "spike_count_700_2200ms"]]
        p2 = p2.sort_values(["Subject", "presentation", "trial"]).set_index("Stimulus")
        tables["physiology_2.csv"] = p2
        used |= set(tc["odour"])
        cells = sorted(set(cells) | set(tc["cell"]))
    unknown = used - set(KEY)
    assert not unknown, unknown

    # 3. Stimuli
    cid_of = resolve_codes(cache)
    groups = chemical_groups()
    rows = []
    for code in sorted(used):
        name, cas, solvent, note, kind = KEY[code]
        cid, how = cid_of[code]
        rows.append({"Stimulus": code, "CID": cid,
                     "name": name, "CAS": cas or None, "solvent": solvent or None,
                     "dilution_note": note or None, "stimulus_type": kind if cid or kind != "molecule" else "unresolved",
                     "cid_note": {"cas": None, "name": "resolved by name", "": None}.get(how, how),
                     "chemical_groups": groups.get(code) or None,
                     "in_elife_supp1": code in odour_cols})
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # 4. Molecules: every CID used by a stimulus, from the frozen cache.
    cids = sorted({int(c) for c in stimuli["CID"].dropna()})
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # 5. Subjects: one row per recorded cell.
    subj = pd.DataFrame({"Subject": cells})
    subj["species"] = "Drosophila melanogaster"
    s1 = sup.set_index("id")
    subj["cell_class"] = subj["Subject"].map(s1["group"]).map(GROUP_CLASS)
    subj["functional_cell_type"] = subj["Subject"].map(s1["functional.cell.type"])
    sk = pd.read_csv(RAW / "elife-44590-supp3.csv", dtype=str, keep_default_na=False)
    sk = sk[sk["skeleton.type"] == "DyeFill"].copy()
    sk["Subject"] = "nm20" + sk["id"]  # dye-fill ids are the cell id without the "nm20" prefix
    sk = sk.set_index("Subject")
    for src, dst in [("cell.type", "anatomical_cell_type"), ("anatomy.group", "anatomy_group"),
                     ("pnt", "primary_neurite_tract"), ("type", "anatomical_class")]:
        # ("tract" is blank for every dye-filled cell, so it is not carried over.)
        subj[dst] = subj["Subject"].map(sk[src].str.strip().replace("", pd.NA))
    if GPL_TRIALS:
        db = pd.read_csv(RAW / "physplitdata_cells.csv", dtype=str, keep_default_na=False).set_index("cell")
        db = db.replace("", pd.NA)
        drivers = pd.read_csv(RAW / "elife-44590-supp2.csv", dtype=str).set_index("Cross name")
        drivers.index = drivers.index.str.strip()
        subj["physplitdb_group"] = subj["Subject"].map(db["Group"])
        subj["driver_line"] = subj["Subject"].map(db["cross"])
        # supp2 RRIDs exist only for GAL4 lines whose supp2 names ("MZ19-Gal4") differ from the
        # PhySplitDB cross names ("MZ19"); they are not matched by guesswork, so only AD/DBD.
        for src, dst in [("AD", "driver_AD"), ("DBD", "driver_DBD")]:
            subj[dst] = subj["driver_line"].map(drivers[src].str.strip().replace("", pd.NA))
        subj["sex"] = subj["Subject"].map(db["sex"])
        subj["anatomy_type_physplitdb"] = subj["Subject"].map(db["Anatomy.type"])
        subj["primary_neurite_cluster"] = subj["Subject"].map(db["Parentcluster"])
        subj["neuron_side"] = subj["Subject"].map(db["NeuronSide"])
        subj["old_odour_concentration"] = subj["Subject"].map(db["old_odour_concentration"]).map(
            {"True": True, "False": False})
        subj["in_elife_supp1"] = subj["Subject"].isin(s1.index)
    subjects = subj.set_index("Subject")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    for fname, df in tables.items():
        df.to_csv(HERE / fname, **CSV_KW)


if __name__ == "__main__":
    if "--build-cache" in sys.argv[1:]:
        build_cache()
    else:
        main()
