#!/usr/bin/env python
"""Build chebi_olfaction_extract.obo from the full ChEBI release file chebi.obo.gz.

The full ontology (release 258, 47.8 MB gzipped / 262 MB uncompressed) is kept remote
(url + sha256 in manifest.toml [raw]). This script downloads it if absent, verifies its sha256,
and writes a verbatim subset of [Term] stanzas that is sufficient to rebuild every processed
table with main.py:

  1. Candidate role terms: every role (descendant of CHEBI:50906 'role') in the is_a closure
     below the CANDIDATE_ROLE_ROOTS. This is deliberately a superset of the roles main.py
     includes (e.g. it keeps 'sweetening agent' so the exclusion is visible and testable).
  2. Every non-obsolete entity with `relationship: RO:0000087 <candidate role>` (has role).
  3. Every non-obsolete is_a descendant of the entities in (2), so main.py can propagate roles
     down the entity hierarchy (OWL semantics: C SubClassOf D, D SubClassOf has_role some R
     entails C SubClassOf has_role some R).

Stanzas are copied byte-for-byte (header lines too), in the order they appear in the release,
so the extract is deterministic for a given input file.

Usage:  python chebi/extract_chebi.py [path/to/chebi.obo.gz]
        (default path: $CHEBI_RAW_DIR/chebi.obo.gz, else ~/raw/chebi/chebi.obo.gz)
"""
import collections
import gzip
import hashlib
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "chebi_olfaction_extract.obo"

# Release-pinned source. The "current" URL is overwritten monthly; after release 259 is out the
# same file is expected under archive/rel258/ontology/ (the layout used for rel257 and earlier).
URLS = [
    "https://ftp.ebi.ac.uk/pub/databases/chebi/archive/rel258/ontology/chebi.obo.gz",
    "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi.obo.gz",
]
SHA256 = "6724a218f7d39ecfaa5f40619f886fd63766f05cd671835f607c5b7ac56bc91f"
SIZE = 47768313
RELEASE = "258"

ROLE_ROOT = "CHEBI:50906"  # role
CANDIDATE_ROLE_ROOTS = [
    "CHEBI:48318",   # fragrance
    "CHEBI:35617",   # flavouring agent (includes sweetening agent, CHEBI:50505)
    "CHEBI:26645",   # semiochemical (includes pheromone, alarm pheromone, kairomone)
    "CHEBI:62873",   # odorant receptor agonist
    "CHEBI:76531",   # odorant receptor antagonist
    "CHEBI:747343",  # plastic odor agent
    "CHEBI:24850",   # insect attractant
    "CHEBI:71692",   # insect repellent
]
HAS_ROLE = "RO:0000087"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    for url in URLS:
        try:
            print(f"downloading {url}", file=sys.stderr)
            urllib.request.urlretrieve(url, path)
            if sha256(path) == SHA256:
                return
        except Exception as e:  # try the next mirror
            print(f"  failed: {e}", file=sys.stderr)
    raise SystemExit("could not obtain chebi.obo.gz with the expected sha256")


def read_stanzas(path):
    """Yield (header_lines, [stanza_lines...]) where each stanza is a list of raw lines."""
    header, stanzas, cur = [], [], None
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        for line in fh:
            if line.startswith("["):
                cur = [line]
                stanzas.append(cur)
            elif cur is None:
                header.append(line)
            else:
                cur.append(line)
    return header, stanzas


def parse(stanza):
    t = {"type": stanza[0].strip(), "is_a": [], "roles": [], "obsolete": False, "id": None}
    for line in stanza[1:]:
        if line.startswith("id: "):
            t["id"] = line[4:].strip()
        elif line.startswith("is_a: "):
            t["is_a"].append(line[6:].split()[0])
        elif line.startswith(f"relationship: {HAS_ROLE} "):
            t["roles"].append(line.split()[2])
        elif line.startswith("is_obsolete: true"):
            t["obsolete"] = True
    return t


def descendants(children, root):
    out, stack = set(), [root]
    while stack:
        for k in children.get(stack.pop(), ()):
            if k not in out:
                out.add(k)
                stack.append(k)
    return out


def main():
    default = Path(os.environ.get("CHEBI_RAW_DIR", Path.home() / "raw" / "chebi")) / "chebi.obo.gz"
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else default
    if not src.exists():
        fetch(src)
    got = sha256(src)
    if got != SHA256:
        raise SystemExit(f"sha256 mismatch for {src}: {got}")
    header, stanzas = read_stanzas(src)
    terms = [parse(s) for s in stanzas]
    live = {t["id"]: t for t in terms if t["type"] == "[Term]" and t["id"] and not t["obsolete"]}
    children = collections.defaultdict(list)
    for t in live.values():
        for p in t["is_a"]:
            children[p].append(t["id"])

    all_roles = descendants(children, ROLE_ROOT)
    cand_roles = set()
    for r in CANDIDATE_ROLE_ROOTS:
        assert r in all_roles, f"{r} is not a role in this release"
        cand_roles |= {r} | (descendants(children, r) & all_roles)
    direct = {i for i, t in live.items() if set(t["roles"]) & cand_roles}
    inherited = set()
    for e in direct:
        inherited |= descendants(children, e)
    keep = cand_roles | direct | inherited

    with open(OUT, "w", encoding="utf-8", newline="") as out:
        out.write("! Verbatim subset of ChEBI release %s chebi.obo (sha256 %s), made by extract_chebi.py.\n"
                  % (RELEASE, SHA256))
        out.write("! ChEBI data is from https://www.ebi.ac.uk/chebi - the version of ChEBI is %s. CC BY 4.0.\n"
                  % RELEASE)
        out.writelines(header)
        for s, t in zip(stanzas, terms):
            if t["type"] == "[Term]" and t["id"] in keep and not t["obsolete"]:
                out.writelines(s)
    print(f"roles={len(cand_roles)} direct={len(direct)} inherited_only={len(inherited - direct)} "
          f"stanzas={len(keep)} -> {OUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
