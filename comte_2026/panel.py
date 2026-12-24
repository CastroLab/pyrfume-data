"""Stimulus panel for comte_2026 (data only; imported by main.py and build_cids_cache.py).

PANEL maps the source's compound code (P1..P26, as in SSR_SpicOR5_SpicOR75.xlsx, sheet
"Screen panel OR*", column B "Pn / <abbreviation>") to:
  - abbr:  the abbreviation exactly as written in the xlsx label
  - short: the abbreviation used for structure building (identical to abbr except where noted)
  - cas:   CAS number from Table S2 "Pheromone compounds" of Li et al. 2023, PNAS 120:e2221166120
           (SI Appendix, doi:10.1073/pnas.2221166120). Comte et al. 2026 (Methods) state: "The
           screening panel of moth pheromone compounds was the same as the one used for SlituOR5,
           SlituOR75, SlitOR5, and SlitOR75 characterization [11]" ([11] = Li et al. 2023).
           Used only as a second identifier to confirm the structure-derived CID.
  - full:  full name from the same Table S2.
CONTROLS are the three control stimuli present in every sheet.
"""

PANEL = {
    "P1": {"abbr": "(Z)-5-10:OAc", "cas": "67446-07-5", "full": "(Z)-5-decenyl acetate"},
    "P2": {"abbr": "12:OAc", "cas": "112-66-3", "full": "dodecyl acetate"},
    "P3": {"abbr": "(E)-7-12:OAc", "cas": "16677-06-8", "full": "(E)-7-dodecenyl acetate"},
    "P4": {"abbr": "(Z)-7-12:OAc", "cas": "14959-86-5", "full": "(Z)-7-dodecenyl acetate"},
    "P5": {"abbr": "(Z)-7-12:OH", "cas": "20056-92-2", "full": "(Z)-7-dodecen-1-ol"},
    "P6": {"abbr": "(Z)-9-12:OAc", "cas": "16974-11-1", "full": "(Z)-9-dodecenyl acetate"},
    # Source label "(Z,E)-7,9,12:OAc" has a comma where the chain-length dash belongs; the panel
    # table of Li et al. 2023 lists "(Z,E)-7,9-12:OAc" = (Z,E)-7,9-dodecadienyl acetate.
    "P7": {"abbr": "(Z,E)-7,9,12:OAc", "short": "(Z,E)-7,9-12:OAc", "cas": "55774-32-8",
           "full": "(Z,E)-7,9-dodecadienyl acetate"},
    "P8": {"abbr": "Δ11-12:OAc", "short": "11-12:OAc", "cas": "35153-10-7", "full": "11-dodecenyl acetate"},
    # Source label "14:Oac" (lower-case c) = 14:OAc, tetradecyl acetate.
    "P9": {"abbr": "14:Oac", "short": "14:OAc", "cas": "638-59-5", "full": "tetradecyl acetate"},
    "P10": {"abbr": "(Z)-9-14:OAc", "cas": "16725-53-4", "full": "(Z)-9-tetradecenyl acetate"},
    "P11": {"abbr": "(Z)-9-14:OH", "cas": "35153-15-2", "full": "(Z)-9-tetradecen-1-ol"},
    "P12": {"abbr": "(Z)-9-14:Al", "cas": "53939-27-8", "full": "(Z)-9-tetradecenal"},
    "P13": {"abbr": "(E)-11-14:OAc", "cas": "33189-72-9", "full": "(E)-11-tetradecenyl acetate"},
    "P14": {"abbr": "(Z,E)-9,11-14:OAc", "cas": "50767-79-8", "full": "(Z,E)-9,11-tetradecadienyl acetate"},
    "P15": {"abbr": "(Z,E)-9,11-14:OH", "cas": "63025-02-5", "full": "(Z,E)-9,11-tetradecadien-1-ol"},
    "P16": {"abbr": "(Z)-11-14:OAc", "cas": "20711-10-8", "full": "(Z)-11-tetradecenyl acetate"},
    "P17": {"abbr": "(Z,Z)-9,11-14:OAc", "cas": "54664-98-1", "full": "(Z,Z)-9,11-tetradecadienyl acetate"},
    # Li et al. 2023 Table S2 gives no CAS ("-") for (E,E)-9,12-14:OAc.
    "P18": {"abbr": "(E,E)-9,12-14:OAc", "cas": "", "full": "(E,E)-9,12-tetradecadienyl acetate"},
    "P19": {"abbr": "(Z,E)-9,12-14:OAc", "cas": "30507-70-1", "full": "(Z,E)-9,12-tetradecadienyl acetate"},
    "P20": {"abbr": "(Z,E)-9,12-14:OH", "cas": "51937-00-9", "full": "(Z,E)-9,12-tetradecadien-1-ol"},
    "P21": {"abbr": "(E,E)-10,12-14:OAc", "cas": "69775-61-7", "full": "(E,E)-10,12-tetradecadienyl acetate"},
    "P22": {"abbr": "(Z,Z)-9,12-14:OAc", "cas": "51354-22-4", "full": "(Z,Z)-9,12-tetradecadienyl acetate"},
    "P23": {"abbr": "(Z)-9-16:Al", "cas": "56219-04-6", "full": "(Z)-9-hexadecenal"},
    "P24": {"abbr": "(Z)-11-16:OAc", "cas": "34010-21-4", "full": "(Z)-11-hexadecenyl acetate"},
    "P25": {"abbr": "(Z)-11-16:OH", "cas": "56683-54-6", "full": "(Z)-11-hexadecen-1-ol"},
    "P26": {"abbr": "(Z)-11-16:Al", "cas": "53939-28-9", "full": "(Z)-11-hexadecenal"},
}

# Controls. cVA = cis-vaccenyl acetate, the DmelOR67d ligand (paper Methods: "10 ug of
# cis-vaccenyl acetate (cVA)"); short "(Z)-11-18:OAc". CAS values here are standard registry
# numbers for these two well-defined compounds, used only to confirm the structure lookup.
CONTROLS = {
    "cVA": {"short": "(Z)-11-18:OAc", "cas": "6186-98-7", "full": "cis-vaccenyl acetate"},
    "hexane": {"smiles": "CCCCCC", "cas": "110-54-3", "full": "hexane"},
    "blank": {},  # empty stimulus cartridge (no CID)
}


def short(code):
    ent = PANEL.get(code) or CONTROLS.get(code)
    return ent.get("short", ent.get("abbr"))
