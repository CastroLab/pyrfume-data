#!/usr/bin/env python
"""Build cids_cache.json for arya_2015 with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files); main.py then reads only
the frozen cache. Usage:  python arya_2015/build_cids_cache.py   (from the repo root)

Identifiers: the source (Table S1 headers, Table S6 headers, Methods text) gives odorant
*names* only, no CAS/SMILES. Each odorant is looked up by its source spelling; where the
source spelling is not a PubChem synonym, documented spelling variants of the same name are
tried (listed in NAME_QUERIES, each with the reason). A CID is accepted only when all name
queries for an odorant together give exactly one CID; otherwise the odorant stays unresolved
(cid = null) and the candidates are recorded. No CID is chosen by hand.

CROSSCHECK_CAS: CAS numbers that are NOT stated in the source. They are looked up only to
cross-check the name-derived CID in qc_report.json; they never decide a CID.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used

# Stimulus name (as used in stimuli.csv) -> name queries, source spelling first.
NAME_QUERIES = {
    "hexanal": ["Hexanal"],
    # Table S1 header reads "CitDGRP*" (an editing artifact); Table S6 and the Methods say "Citral".
    "citral": ["Citral"],
    "2-heptanone": ["2-Heptanone"],
    # Source spelling "2-Phenyl ethyl alcohol"; the same name without the space is also tried.
    "2-phenyl ethyl alcohol": ["2-Phenyl ethyl alcohol", "2-Phenylethyl alcohol"],
    "methyl salicylate": ["Methyl salicylate"],
    "benzaldehyde": ["Benzaldehyde"],
    "acetophenone": ["Acetophenone"],
    "eugenol": ["Eugenol"],
    "helional": ["Helional"],
    "l-carvone": ["l-Carvone"],
    "d-carvone": ["d-Carvone"],
    "1-hexanol": ["1-Hexanol"],
    "ethyl acetate": ["Ethyl acetate"],
    "ethyl butyrate": ["Ethyl butyrate"],
}

CROSSCHECK_CAS = {
    "hexanal": "66-25-1",
    "citral": "5392-40-5",
    "2-heptanone": "110-43-0",
    "2-phenyl ethyl alcohol": "60-12-8",
    "methyl salicylate": "119-36-8",
    "benzaldehyde": "100-52-7",
    "acetophenone": "98-86-2",
    "eugenol": "97-53-0",
    "helional": "1205-17-0",
    "l-carvone": "6485-40-1",  # (R)-(-)-carvone
    "d-carvone": "2244-16-8",  # (S)-(+)-carvone
    "1-hexanol": "111-27-3",
    "ethyl acetate": "141-78-6",
    "ethyl butyrate": "105-54-4",
}


def main():
    names = sorted({q for qs in NAME_QUERIES.values() for q in qs})
    cas = sorted(CROSSCHECK_CAS.values())
    hits = resolve(names=names, cas=cas)  # one batch for all identifiers

    lookups, crosscheck = {}, {}
    for stim, queries in NAME_QUERIES.items():
        per_query = {q: hits[q]["cids"] for q in queries}
        union = sorted({c for cs in per_query.values() for c in cs})
        lookups[queries[0]] = {  # keyed by the identifier as given in the source
            "stimulus": stim,
            "cid": union[0] if len(union) == 1 else None,
            "via": "name",
            "queries": per_query,
            "candidates": union,
        }
        c = CROSSCHECK_CAS[stim]
        crosscheck[stim] = {"cas": c, "cids": hits[c]["cids"]}

    cids = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "crosscheck_cas_not_from_source": crosscheck,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, default=str) + "\n")
    for s, v in lookups.items():
        print(f"{s:24s} cid={v['cid']} candidates={v['candidates']} cas_check={crosscheck[v['stimulus']]['cids']}")


if __name__ == "__main__":
    main()
