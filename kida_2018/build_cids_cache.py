#!/usr/bin/env python
"""Build cids_cache.json for kida_2018 with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

The source identifies odorants by name only (no CAS/SMILES). Structures are drawn in Fig. 1a
(7 screening odorants), Fig. 6a (acetophenone analogs) and Suppl. Fig. 26A (eugenol acetate,
benzyl acetate, n-amyl acetate); we transcribe those drawings to SMILES (no stereocentres or
double-bond geometry are drawn) and use them as a second, source-derived identifier.
The eugenol-analog structures (Suppl. Fig. 25B) are too low-resolution to read, so MMP, GU,
MIEG and MEG/EV rely on name only.

Decision rule per odorant (STANDARDS §5: structure preferred over names; never pick among
candidates by preference):
  * structure candidates = InChIKey hits of the figure SMILES (if a legible figure structure exists).
  * name candidates = PubChem synonym hits of the paper's spelling; if none, of the alternative
    spellings listed below (each with a reason).
  * figure structure gives exactly one CID                      -> accept it (name agreement recorded).
  * no figure structure and the name gives exactly one CID      -> accept it.
  * otherwise (no hit, or several name CIDs and no structure)   -> null.
Two odorants have a name/structure disagreement, both recorded in the cache and the PR:
  HAC "2-hydroxy acetophenone": the spelling matches 2-hydroxy-1-phenylethanone, but Fig. 6a draws
      the OH on the ring ortho to the acetyl (2'-hydroxyacetophenone) -> structure wins.
  ME "menthone": the synonym matches a stereo-specific record; Fig. 6a draws no stereocentres and the
      paper names no isomer -> the stereo-unspecified structure CID is used.

Run:  PUBCHEM_BULK_DIR=/home/user/pubchem python3 kida_2018/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

sys.path.insert(0, str(HERE))
from main import ODORANTS  # noqa: E402  (code -> paper spelling)

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR

# Alternative spellings, tried only when the paper's spelling has no synonym hit.
ALT_NAMES = {
    "AA": ["n-amyl acetate", "amyl acetate", "pentyl acetate"],   # paper: "N-amyl acetate"
    "MAC": ["4'-methylacetophenone", "4-methylacetophenone"],      # paper: "4-methyl acetophenone"
    "HAC": ["2'-hydroxyacetophenone"],                             # paper: "2-hydroxy acetophenone"; Fig. 6a draws ring-OH ortho to the acetyl
    "MMP": ["2-methoxy-4-methylphenol"],                           # paper: "2-methoxy-4-methyl phenol"
    "EGA": ["eugenyl acetate"],                                    # paper: "eugenol acetate"
}

# Structures transcribed from the paper's figures (no stereo drawn).
FIG_SMILES = {
    "AC": "CC(=O)c1ccccc1",                    # Fig. 1a
    "CH": "O=C1CCCCC1",                        # Fig. 1a
    "EG": "C=CCc1ccc(O)c(OC)c1",               # Fig. 1a
    "HP": "CCCCCCC=O",                         # Fig. 1a
    "2H": "CCCCCC(C)=O",                       # Fig. 1a
    "MB": "COC(=O)c1ccccc1",                   # Fig. 1a
    "AA": "CCCCCOC(C)=O",                      # Fig. 1a, Suppl. Fig. 26A
    "MAC": "CC(=O)c1ccc(C)cc1",                # Fig. 6a
    "PP": "CCC(=O)c1ccccc1",                   # Fig. 6a
    "BA": "O=Cc1ccccc1",                       # Fig. 6a
    "HAC": "CC(=O)c1ccccc1O",                  # Fig. 6a
    "ME": "CC(C)C1CCC(C)CC1=O",                # Fig. 6a (no stereocentres drawn)
    "EGA": "C=CCc1ccc(OC(C)=O)c(OC)c1",        # Suppl. Fig. 26A
    "BeA": "CC(=O)OCc1ccccc1",                 # Suppl. Fig. 26A
}
# Fig. 6a's methyl salicylate drawing is too small to see the ring OH reliably; name only.


def main():
    names = sorted({n for c, n in ODORANTS.items()} | {a for v in ALT_NAMES.values() for a in v})
    smiles = sorted(set(FIG_SMILES.values()))
    res = resolve(names=names, smiles=smiles)  # the single resolve call for this archive
    # resolve() keys name results by one original spelling per case-folded name; index case-folded
    norm = lambda x: " ".join(str(x).strip().lower().split())
    res = {**{norm(k): v for k, v in res.items() if v.get("via") == "synonym"},
           **{k: v for k, v in res.items() if v.get("via") != "synonym"}}

    lookups, decisions = {}, {}
    for code, paper_name in ODORANTS.items():
        tried = [paper_name] + ALT_NAMES.get(code, [])
        name_q, name_c = paper_name, []
        for q in tried:
            if res[norm(q)]["cids"]:
                name_q, name_c = q, res[norm(q)]["cids"]
                break
        smi = FIG_SMILES.get(code)
        struct_c = res[smi]["cids"] if smi else None
        cid, via, why = None, None, ""
        if smi is not None and len(struct_c) == 1:
            cid = struct_c[0]
            via = "smiles_from_figure+name" if name_c == struct_c else "smiles_from_figure"
            if name_c != struct_c:
                why = f"name '{name_q}' gives {name_c}; figure structure gives {struct_c}; structure used"
        elif smi is None and len(name_c) == 1:
            cid, via = name_c[0], "name"
        else:
            why = f"unresolved: name CIDs {name_c}, figure-structure CIDs {struct_c}"
        lookups[paper_name] = {
            "cid": cid, "via": via, "code": code, "name_query": name_q,
            "candidates": name_c, "figure_smiles": smi, "figure_structure_candidates": struct_c,
            "names_tried": tried,
        }
        if why:
            lookups[paper_name]["note"] = why
        decisions[code] = (cid, via, why)

    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    # also fetch the rejected name candidates so reviewers can see what the names pointed to
    rejected = sorted({c for v in lookups.values() for c in v["candidates"]} - set(cids))
    props = cids_to_properties(cids + rejected)  # the single properties call for this archive
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(c): props[c] for c in cids},
        "rejected_candidate_properties": {str(c): props[c] for c in rejected if c in props},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    for k, v in decisions.items():
        print(k, *v)


if __name__ == "__main__":
    main()
