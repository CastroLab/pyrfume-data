#!/usr/bin/env python
"""Processing workflow for adak_2020 (UCI #496 Alcohol QCM Sensor Dataset).

Regenerates every [processed] file in manifest.toml from the committed raw zip
(uci496_alcohol_qcm_sensor_dataset.zip, verified by sha256) and cids_cache.json.
Deterministic and offline. See STANDARDS.md §10.

Raw layout (each of QCM3/6/7/10/12.csv, ';'-separated, 25 data rows):
  - 10 response columns headed "<air>_<gas>" for the 5 concentrations (Table 1 of the paper),
    each header appearing twice: first occurrence = channel 1, second = channel 2 (UCI:
    "There are two channels in the sensor ... channel 1 ... channel 2"; paper: "Data from
    channel 1 and 2 are collected, and frequencies are measured in Hz").
  - 5 one-hot class columns: 1-Octanol, 1-Propanol, 2-Butanol, 2-propanol, 1-isobutanol.
  - Rows: 5 consecutive rows per alcohol = the "five samples ... taken in each gas
    concentration" (paper §2); the sample index is the row's position within its alcohol block.
"""
import hashlib
import io
import json
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_ZIP = HERE / "uci496_alcohol_qcm_sensor_dataset.zip"
RAW_SHA256 = "70232d29cf0a8c52b1f128b24cccd631dae0eee5d894a9dcb183fea5df245fd7"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Sensors in UCI/paper order with MIP:NP ratios (UCI "Variable Information"; paper Table 2).
SENSORS = [("QCM3", 1.0, 1.0), ("QCM6", 1.0, 0.0), ("QCM7", 1.0, 0.5), ("QCM10", 1.0, 2.0), ("QCM12", 0.0, 1.0)]

# Alcohols: (one-hot column header exactly as in the raw CSVs, condensed formula exactly as
# printed in the paper's Introduction, SMILES transcribed 1:1 from that formula).
# The SMILES is a direct transcription of the source's structural formula, not a lookup by
# guess: it is the identifier used to resolve the CID (via InChIKey). The source name is
# looked up too and must agree whenever it matches anything. "1-isobutanol" is the source's
# (non-standard) name; its formula (CH3)2CHCH2OH is 2-methylpropan-1-ol (isobutanol).
ALCOHOLS = [
    ("1-Octanol", "CH3(CH2)7OH", "CCCCCCCCO"),
    ("1-Propanol", "CH3CH2CH2OH", "CCCO"),
    ("2-Butanol", "CH3CH(OH)CH2CH3", "CCC(C)O"),  # no stereo given -> unspecified-stereo CID
    ("2-propanol", "CH3CHOHCH3", "CC(C)O"),
    ("1-isobutanol", "(CH3)2CHCH2OH", "CC(C)CO"),
]

# Concentration levels (UCI "Variable Information"; paper Table 1 "Proportion of air in each
# gas concentration", columns "Air ratio (ml)" and "Gas ratio (ml)").
# Source-name lookups that disagree with the formula and are knowingly overridden by it.
# "1-isobutanol" is not a standard name. In the PubChem synonym table it matches only CID
# 131751222, an unrelated acetylated glycoside (C21H27NO10, MW 453.44, IUPAC
# "[4,5-diacetyloxy-6-[4-[(methoxycarbonylamino)methyl]phenoxy]-2-methyloxan-3-yl] acetate"),
# i.e. a spurious depositor synonym. The paper's formula (CH3)2CHCH2OH is unambiguous
# (2-methylpropan-1-ol, CID 6560), so the formula wins. Any other disagreement aborts.
NAME_CONFLICTS_ACCEPTED = {"1-isobutanol": 131751222}

CONCENTRATIONS = [(1, "0.799", "0.201"), (2, "0.700", "0.300"), (3, "0.600", "0.400"),
                  (4, "0.501", "0.499"), (5, "0.400", "0.600")]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def stimulus_id(alcohol, level):
    return f"{alcohol.lower()}_c{level}"


def read_raw():
    """Return {sensor: DataFrame of raw strings} straight from the zip."""
    if sha256(RAW_ZIP) != RAW_SHA256:
        raise SystemExit(f"sha256 mismatch for {RAW_ZIP.name}")
    out = {}
    with zipfile.ZipFile(RAW_ZIP) as zf:
        for sensor, _, _ in SENSORS:
            text = zf.read(f"QCM Sensor Alcohol Dataset/{sensor}.csv").decode("ascii")
            df = pd.read_csv(io.StringIO(text), sep=";", header=None, dtype=str)
            out[sensor] = df
    return out


def check_header(sensor, header):
    exp = []
    for _, air, gas in CONCENTRATIONS:
        exp += [f"{air}_{gas}"] * 2
    exp += [a for a, _, _ in ALCOHOLS]
    if header != exp:
        raise SystemExit(f"{sensor}: unexpected header {header}")


def main():
    cache = json.loads(CACHE.read_text())
    lookups, props = cache["lookups"], cache["properties"]

    # 1. Molecules / CIDs, from the frozen cache only. CID comes from the SMILES transcribed
    #    from the source formula; the source name must agree if it matched anything.
    cid_of = {}
    for alc, formula, smi in ALCOHOLS:
        s = lookups[smi]
        if s["cid"] is None:
            raise SystemExit(f"{alc}: SMILES {smi} unresolved")
        n = lookups[alc]
        if n["candidates"] and s["cid"] not in n["candidates"] and \
                n["candidates"] != [NAME_CONFLICTS_ACCEPTED.get(alc)]:
            raise SystemExit(f"{alc}: name lookup {n['candidates']} disagrees with SMILES {s['cid']}")
        cid_of[alc] = s["cid"]
    molecules = pd.DataFrame([props[str(c)] for c in sorted(set(cid_of.values()))])
    molecules = molecules[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    molecules = molecules.set_index("CID").sort_index()

    # 2. Stimuli: alcohol x concentration level (25).
    rows = []
    for alc, formula, smi in ALCOHOLS:
        for level, air, gas in CONCENTRATIONS:
            rows.append({
                "Stimulus": stimulus_id(alc, level),
                "CID": cid_of[alc],
                "name": alc,  # source spelling (raw CSV header)
                "formula_in_source": formula,
                "concentration_level": level,
                "air_ratio_ml": float(air),
                "gas_ratio_ml": float(gas),
                # Derived: gas_ratio_ml / (air_ratio_ml + gas_ratio_ml); the two always sum to 1.000 ml.
                "gas_fraction_v_v": round(float(gas) / (float(air) + float(gas)), 6),
                "carrier_gas": "air",
            })
    stimuli = pd.DataFrame(rows).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")

    # 3. Subjects: the 5 QCM sensors.
    subjects = pd.DataFrame([{
        "Subject": s, "model": s, "technology": "QCM", "coating": "MIP/NP",
        "mip_ratio": m, "np_ratio": n, "n_channels": 2,
    } for s, m, n in SENSORS]).set_index("Subject")

    # 4. Measurements, long form: one row per sensor x channel x alcohol x concentration x sample.
    raw = read_raw()
    meas = []
    for sensor, _, _ in SENSORS:
        df = raw[sensor]
        check_header(sensor, df.iloc[0].tolist())
        data = df.iloc[1:].reset_index(drop=True)
        if len(data) != 25:
            raise SystemExit(f"{sensor}: {len(data)} data rows, expected 25")
        onehot = data.iloc[:, 10:15].astype(int)
        if not (onehot.sum(axis=1) == 1).all():
            raise SystemExit(f"{sensor}: class columns are not one-hot")
        seen = {}
        for i in range(len(data)):
            alc = ALCOHOLS[int(onehot.iloc[i].values.argmax())][0]
            seen[alc] = seen.get(alc, 0) + 1
            sample = seen[alc]
            for j, (level, _, _) in enumerate(CONCENTRATIONS):
                for ch in (1, 2):
                    meas.append({
                        "Stimulus": stimulus_id(alc, level),
                        "Subject": sensor,
                        "channel": ch,
                        "sample": sample,
                        "frequency_shift_Hz": float(data.iat[i, 2 * j + ch - 1]),
                        "raw_row": i + 2,  # 1-based line number in the raw CSV (line 1 = header)
                    })
        if sorted(seen.values()) != [5] * 5:
            raise SystemExit(f"{sensor}: samples per alcohol {seen}")
    phys = pd.DataFrame(meas).set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    phys.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
