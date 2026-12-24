#!/usr/bin/env python
"""Processing workflow for the chebi archive (ChEBI release 258, olfaction-related roles).

Input : chebi_olfaction_extract.obo (verbatim stanza subset of chebi.obo, made by extract_chebi.py)
        cids_cache.json            (frozen PubChem bulk lookups, made by build_cids_cache.py)
Output: roles.csv, stimuli.csv, molecules.csv, behavior_1.csv

Deterministic and offline. See STANDARDS.md §10 and manifest.toml [source] extra.

Role selection (documented, reproducible; see ROLES below):
  * ChEBI role terms whose ChEBI definition refers to smell / odour / olfactory communication /
    odorant receptors are tier "odor": fragrance, flavouring agent ("improve the taste or odour"),
    pheromone ("olfactory communication"), alarm pheromone, odorant receptor agonist, odorant
    receptor antagonist, plastic odor agent ("reduces odor").
  * The rest of the semiochemical branch (semiochemical, kairomone) is tier "semiochemical":
    chemical signals between organisms, overwhelmingly perceived by olfaction, but the ChEBI
    definition does not restrict the sensory channel.
  * insect attractant / insect repellent are tier "insect_behavior": behaviour-modifying chemicals
    whose ChEBI definitions do not name the sense (many act via olfaction, e.g. DEET, lures).
  * EXCLUDED: sweetening agent (CHEBI:50505, is_a flavouring agent). It is a taste (gustatory)
    role with no odour link in its definition; it is NOT used to infer 'flavouring agent' either.
    Also not considered: cosmetic, volatile oil component, fumigant (non-perceptual roles).

Relations (one row per stimulus x included role, strongest relation wins):
  has_role             : entity has `relationship: RO:0000087 <role>` in the release.
  has_role_via_role_isa: entity has role R', and R' is_a+ R within the included roles
                         (e.g. alarm pheromone -> pheromone -> semiochemical).
  has_role_via_entity_isa: entity is_a+ E (ChEBI entity hierarchy) and E has R by one of the
                         above. Follows OWL semantics of the ChEBI has_role axioms.
"""
import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
EXTRACT = HERE / "chebi_olfaction_extract.obo"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RELEASE = 258
HAS_ROLE = "RO:0000087"

# role id -> (tier, included, rationale)
ROLES = {
    "CHEBI:48318": ("odor", True, "definition: 'imparting an agreeable or attractive smell'"),
    "CHEBI:35617": ("odor", True, "definition: 'used to added improve the taste or odour of a food'"),
    "CHEBI:26013": ("odor", True, "definition: 'semiochemical used in olfactory communication'"),
    "CHEBI:72575": ("odor", True, "is_a pheromone (olfactory communication)"),
    "CHEBI:62873": ("odor", True, "definition: 'binds to and activates an odorant receptor'"),
    "CHEBI:76531": ("odor", True, "definition: 'antagonist at the odorant receptor'"),
    "CHEBI:747343": ("odor", True, "definition: 'plastic additive that reduces odor'"),
    "CHEBI:26645": ("semiochemical", True,
                    "chemical messenger between organisms; sensory channel not specified by ChEBI"),
    "CHEBI:83074": ("semiochemical", True,
                    "inter-species semiochemical; sensory channel not specified by ChEBI"),
    "CHEBI:24850": ("insect_behavior", True,
                    "'chemical that attracts insects'; sensory channel not specified by ChEBI"),
    "CHEBI:71692": ("insect_behavior", True,
                    "insecticide 'that acts as a repellent'; sensory channel not specified by ChEBI"),
    "CHEBI:50505": ("taste", False,
                    "EXCLUDED: gustatory role (sweetness) with no odour link in its definition; "
                    "not propagated to flavouring agent"),
}


def chebi_num(cid):
    return int(cid.split(":")[1])


def parse_obo(path):
    terms = {}
    cur = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("["):
            cur = {"is_a": [], "roles": [], "cas": [], "inchikey": "", "smiles": "", "star": "",
                   "def": "", "name": ""}
            continue
        if cur is None:
            continue
        if line.startswith("id: "):
            cur["id"] = line[4:].strip()
            terms[cur["id"]] = cur
        elif line.startswith("name: "):
            cur["name"] = line[6:].strip()
        elif line.startswith("def: "):
            m = re.match(r'def: "(.*)" \[', line)
            cur["def"] = m.group(1) if m else line[5:]
        elif line.startswith("subset: "):
            m = re.match(r"subset: (\d):STAR", line)
            if m:
                cur["star"] = m.group(1)
        elif line.startswith("is_a: "):
            cur["is_a"].append(line[6:].split()[0])
        elif line.startswith(f"relationship: {HAS_ROLE} "):
            cur["roles"].append(line.split()[2])
        elif line.startswith("xref: cas:"):
            cur["cas"].append(line.split()[1][4:])
        elif line.startswith("property_value: chemrof:inchi_key_string "):
            cur["inchikey"] = line.split('"')[1]
        elif line.startswith("property_value: chemrof:smiles_string "):
            cur["smiles"] = line.split('"', 1)[1].rsplit('"', 1)[0]
    return terms


def ancestors_within(terms, start, allowed):
    """is_a ancestors of `start` (excluding itself) that are in `allowed`, walking through any term."""
    out, stack, seen = set(), [start], {start}
    while stack:
        for p in terms.get(stack.pop(), {}).get("is_a", []):
            if p not in seen:
                seen.add(p)
                stack.append(p)
                if p in allowed:
                    out.add(p)
    return out


def role_rows(terms):
    included = {r for r, v in ROLES.items() if v[1]}
    candidate = set(ROLES)
    missing = candidate - set(terms)
    assert not missing, f"role terms missing from extract: {sorted(missing)}"
    # Guard: every role term in the extract must be documented in ROLES, so a new ChEBI release
    # that adds a sub-role forces a conscious include/exclude decision here.
    undocumented = [i for i in terms if i not in candidate and ancestors_within(terms, i, candidate)]
    assert not undocumented, f"undocumented sub-roles: {undocumented}"

    # entity -> {role: (relation, via set)} from the entity's own has_role axioms
    own = {}
    for eid, t in terms.items():
        if eid in candidate:
            continue
        d = {}
        direct = sorted({r for r in t["roles"] if r in included}, key=chebi_num)
        for r in direct:
            d[r] = ("has_role", set())
        for r in direct:  # excluded roles (sweetening agent) are not walked up
            for anc in ancestors_within(terms, r, included):
                if anc in d and d[anc][0] == "has_role":
                    continue
                d[anc] = ("has_role_via_role_isa", d.get(anc, ("", set()))[1] | {r})
        if d:
            own[eid] = d
    rows = {}
    for eid in terms:
        if eid in candidate:
            continue
        roles = {r: (rel, set(via)) for r, (rel, via) in own.get(eid, {}).items()}
        for anc in ancestors_within(terms, eid, set(own)):
            for r in own[anc]:
                if r in roles and roles[r][0] != "has_role_via_entity_isa":
                    continue
                roles[r] = ("has_role_via_entity_isa", roles.get(r, ("", set()))[1] | {anc})
        for r, (rel, via) in roles.items():
            rows[(eid, r)] = (rel, via)
    return rows


def choose_cid(t, lookups):
    """InChIKey -> CID. A unique InChIKey hit is accepted; several hits are accepted only if a
    ChEBI CAS xref picks exactly one of them (STANDARDS §5: second identifier from the source)."""
    if not t["inchikey"]:
        return None, "no_structure"
    hit = lookups.get(f"inchikey:{t['inchikey']}", {"candidates": []})
    cands = hit["candidates"]
    if len(cands) == 1:
        return cands[0], "inchikey"
    if not cands:
        return None, "inchikey_not_in_pubchem"
    cas_hits = set()
    for c in t["cas"]:
        cas_hits |= set(lookups.get(f"cas:{c}", {"candidates": []})["candidates"])
    both = sorted(set(cands) & cas_hits)
    if len(both) == 1:
        return both[0], "inchikey+cas"
    return None, "inchikey_ambiguous"


def main():
    terms = parse_obo(EXTRACT)
    rows = role_rows(terms)
    cache = json.loads(CACHE.read_text())
    lookups, props = cache["lookups"], cache["properties"]

    # behavior_1.csv
    recs = []
    for (eid, r), (rel, via) in rows.items():
        recs.append({"Stimulus": eid, "role_chebi_id": r, "role_name": terms[r]["name"],
                     "role_tier": ROLES[r][0], "relation": rel,
                     "via_chebi_id": ";".join(sorted(via, key=chebi_num)),
                     "chebi_release": RELEASE})
    beh = pd.DataFrame(recs)
    beh["_s"] = beh["Stimulus"].map(chebi_num)
    beh["_r"] = beh["role_chebi_id"].map(chebi_num)
    beh = beh.sort_values(["_s", "_r"]).drop(columns=["_s", "_r"]).set_index("Stimulus")

    # stimuli.csv
    stim_ids = sorted(set(beh.index), key=chebi_num)
    srecs = []
    for eid in stim_ids:
        t = terms[eid]
        cid, status = choose_cid(t, lookups)
        srecs.append({"Stimulus": eid, "CID": cid, "name": t["name"],
                      "CAS": ";".join(sorted(set(t["cas"]))), "inchikey": t["inchikey"],
                      "chebi_smiles": t["smiles"], "chebi_star": int(t["star"]) if t["star"] else None,
                      "cid_status": status})
    stim = pd.DataFrame(srecs).set_index("Stimulus")
    stim["CID"] = stim["CID"].astype("Int64")
    stim["chebi_star"] = stim["chebi_star"].astype("Int64")

    # molecules.csv
    cids = sorted(set(int(c) for c in stim["CID"].dropna()))
    mol = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    mol = mol[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # roles.csv
    rrecs = []
    for r in sorted(ROLES, key=chebi_num):
        tier, inc, why = ROLES[r]
        parents = [p for p in terms[r]["is_a"]]
        sub = beh[beh["role_chebi_id"] == r]
        rrecs.append({"role_chebi_id": r, "role_name": terms[r]["name"], "tier": tier,
                      "included": inc, "parent_chebi_id": ";".join(parents),
                      "n_stimuli_has_role": int((sub["relation"] == "has_role").sum()),
                      "n_stimuli_total": int(len(sub)),
                      "rationale": why, "chebi_definition": terms[r]["def"]})
    roles = pd.DataFrame(rrecs).set_index("role_chebi_id")

    roles.to_csv(HERE / "roles.csv", **CSV_KW)
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    mol.to_csv(HERE / "molecules.csv", **CSV_KW)
    beh.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
