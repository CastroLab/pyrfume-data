#!/usr/bin/env python
"""Processing workflow for kato_2022.

Kato M, Okumura T, Tsubo Y, Honda J, Sugiyama M, Touhara K, Okamoto M (2022). Spatiotemporal
dynamics of odor representations in the human brain revealed by EEG decoding. PNAS 119(21),
e2114966119. Data: Zenodo 10.5281/zenodo.6387085 (CC-BY-4.0).

Regenerates every [processed] file in manifest.toml from the small members of the Zenodo zip
committed under raw/ (pulled by extract_members.py). Deterministic and offline: CIDs and
molecule properties come from cids_cache.json (offline PubChem bulk resolver).

Odor identity. The data code odors by olfactometer trigger channel (2,3,6,7,9,10,16,17,21,22 in
the per-run .txt logs) and by event labels ('1-2', '1-8', ...) in the decoding outputs. Neither the
zip nor the paper prints a code -> name table, so the mapping is established and asserted here:
  1. The authors' code assigns labels positionally to the ascending trigger codes
     (Script/Function/decoding/DecodingFormat.m: eventNo = unique(event) -> EventLabels;
     save_prepdata.m: ChNum = [2 3 6 7 9 10 16 17 21 22]). Parsed and checked below.
  2. The per-subject pleasantness-during-EEG matrix (ProcData/Perception/RawData) equals the
     per-trigger-code means of the .txt logs in that ascending order (218/220 cells exactly; the
     two others differ by one trial the authors dropped for a missing EEG trigger).
  3. Inter-subject means/SDs of every released perceptual matrix in that column order reproduce
     SI Appendix Table S1 (intensity, pleasantness, trigeminal) and Table S2 (45 similarity means),
     whose rows are labelled with the odor abbreviations in the order of the paper's Methods list.
  4. The true-class marginals of the released cross-subject multiclass confusion matrices equal
     SI Table S4 (valid EEG trials per subject x named odor) cell for cell (22 x 10).
All four hold, so code 2 = allyl caproate, 3 = fructone, ..., 22 = '4-pentanoic acid'.
"""
import hashlib
import itertools
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io as sio

HERE = Path(__file__).resolve().parent
ZIPROOT = HERE / "raw" / "Kato_et_al"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Subject IDs exactly as listed in the authors' scripts (Figure2_decoding.m SubIDs); the paper's
# SI Table S4 numbers them sub01..sub22 in this order (verified in check 4).
SUBJECTS = ["KM26_s01", "KM26_s02", "KM26_s03", "KM26_s04", "KM26_s05", "KM26_s06", "KM26_s08",
            "KM26_s09", "KM32_s01", "KM32_s02", "KM32_s05", "KM32_s07", "KM32_s08", "KM32_s09",
            "KM32_s10", "KM32_s11", "KM32_s12", "KM32_s13", "KM32_s14", "KM32_s15", "KM32_s16",
            "KM32_s17"]

# Paper Materials and Methods, "Odor Selection" (also SI Appendix), in the order printed there:
# name (as printed), abbreviation, dilution in propylene glycol (%), supplier. Santa = Santa Cruz.
ODORS = [
    ("allyl caproate", "Ally", 10, "TCI"),
    ("fructone", "Fru", 10, "TCI"),
    ("citral", "Cit", 1, "TCI"),
    ("linalool", "Lin", 1, "Santa"),
    ("vanillin", "Van", 8, "TCI"),
    ("acetophenone", "Ace", 1, "TCI"),
    ("hexanal", "Hex", 1, "TCI"),
    ("alpha-pinene", "Pin", 10, "Sigma"),
    ("cyclodithalfarol", "Cyc", 1, "TCI"),
    ("4-pentanoic acid", "4Pe", 10, "TCI"),
]
# Extra identifier for a stimulus whose printed name is not in PubChem: the CAS listed for the same
# odorant in the Dravnieks (1985) atlas, which the paper cites (ref. 62) as the source list of all
# 10 odorants (pyrfume dravnieks_1985/Dravnieks_molecules.xlsx: 'Cyclodithalfarol', 55704-78-4).
EXTRA_CAS = {"cyclodithalfarol": "55704-78-4"}

# SI Appendix Table S1: inter-subject mean (SD), paper odor order.
S1 = {
    "intensity": ([3.3, 3.1, 2.9, 2.9, 3.2, 3.3, 3.1, 3.4, 4.5, 3.7],
                  [0.5, 0.6, 0.5, 0.7, 0.5, 0.8, 0.8, 0.7, 0.7, 0.8]),
    "pleasantness_duringEEG": ([3.4, 2.8, 3.5, 3.2, 2.9, 2.9, 2.6, 3.0, 1.4, 2.0],
                               [0.7, 0.8, 0.6, 0.5, 0.7, 0.9, 0.7, 0.8, 0.5, 0.8]),
    "trigeminal": ([57.3, 60.4, 51.4, 51.7, 59.0, 57.3, 56.1, 62.0, 53.6, 54.1],
                   [20.1, 18.4, 19.0, 17.5, 19.8, 19.4, 19.5, 19.8, 17.0, 17.5]),
}
# SI Table S2: mean similarity, lower triangle row by row (Fru-Ally; Cit-Ally, Cit-Fru; ...).
S2_LOWER = [66.4, 65.3, 60.5, 59.4, 54.5, 63.5, 50.5, 53.7, 53.0, 53.7, 58.5, 48.3, 53.6, 47.9, 48.8,
            55.3, 61.0, 52.2, 48.8, 55.5, 47.8, 48.9, 54.3, 56.8, 50.9, 42.2, 54.7, 45.8,
            14.2, 21.2, 18.5, 24.3, 22.0, 24.1, 21.5, 18.5,
            42.7, 40.6, 39.4, 37.5, 37.3, 36.6, 38.3, 33.1, 44.3]
# SI Table S4: valid EEG trials, sub01..sub22 x (Ally .. 4Pe).
S4 = [[30, 29, 29, 30, 30, 30, 30, 30, 26, 28], [27, 28, 25, 28, 28, 26, 27, 22, 21, 25],
      [30, 30, 28, 26, 29, 30, 29, 27, 30, 29], [30, 30, 30, 30, 30, 30, 30, 30, 30, 30],
      [24, 23, 21, 22, 21, 18, 26, 25, 25, 23], [27, 27, 30, 29, 27, 30, 28, 27, 30, 29],
      [21, 26, 20, 20, 21, 19, 19, 22, 18, 23], [30, 30, 30, 30, 29, 29, 30, 29, 30, 30],
      [30, 30, 29, 30, 30, 29, 29, 30, 30, 30], [28, 26, 29, 23, 25, 26, 22, 28, 26, 26],
      [28, 29, 30, 27, 29, 27, 28, 29, 30, 28], [30, 30, 30, 30, 30, 30, 30, 30, 30, 29],
      [30, 29, 29, 30, 29, 30, 30, 29, 30, 30], [30, 30, 30, 30, 30, 30, 29, 30, 30, 30],
      [29, 29, 29, 29, 29, 30, 24, 30, 29, 27], [30, 30, 29, 30, 29, 30, 30, 29, 30, 29],
      [29, 25, 29, 27, 30, 30, 23, 30, 29, 30], [30, 30, 30, 30, 30, 30, 29, 30, 30, 29],
      [30, 30, 25, 29, 30, 29, 30, 28, 30, 30], [30, 30, 29, 30, 30, 30, 29, 30, 29, 30],
      [30, 30, 30, 30, 30, 30, 29, 30, 30, 30], [30, 30, 29, 29, 27, 30, 30, 29, 30, 30]]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_raw():
    frozen = json.loads((HERE / "raw_sha256.json").read_text())
    for name, digest in frozen.items():
        p = HERE / "raw" / name
        if not p.exists():
            raise SystemExit(f"missing {p}; run extract_members.py")
        if sha256(p) != digest:
            raise SystemExit(f"sha256 mismatch: {p}")


def h5(path, key):
    """Read a MATLAB v7.3 array. h5py returns MATLAB dims reversed (A(i,j,k) -> a[k,j,i])."""
    with h5py.File(path, "r") as f:
        return f[key][()]


# ---------------------------------------------------------------- odor code mapping
def parse_codes():
    fmt = (ZIPROOT / "Script/Function/decoding/DecodingFormat.m").read_text()
    labels = re.findall(r"'([0-9]+-[0-9]+)'", re.search(r"cfg\.EventLabels\s*=\s*\{([^}]*)\}", fmt).group(1))
    assert "eventNo         = unique(event);" in fmt  # labels are given to sorted trigger codes
    prep = (ZIPROOT / "Script/Function/Preprocessing/save_prepdata.m").read_text()
    codes = [int(x) for x in re.search(r"ChNum\s*=\s*\[([^\]]*)\]", prep).group(1).split()]
    assert codes == sorted(codes) and len(codes) == len(labels) == 10
    assert codes == [2, 3, 6, 7, 9, 10, 16, 17, 21, 22]
    return codes, labels


def read_trials():
    rows = []
    for f in sorted((ZIPROOT / "RawData").glob("KM*_s*_*.txt")):
        subj, run = f.stem[:8], int(f.stem[9:])
        d = pd.read_csv(f, header=None, names=["trial", "code", "rating", "rt"])
        d = d.dropna(how="all")  # KM32_s02_10.txt ends with an empty CRLF line
        d.insert(0, "Subject", subj)
        d.insert(1, "run", run)
        rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    d["trial"] = d["trial"].astype(int)
    d["code"] = d["code"].astype(int)
    d["rating"] = d["rating"].astype(int)
    return d


def check_mapping(codes, trials, percep, conf_x):
    # 2. txt per-code means (authors' validity rule: rating > 0 and a response time) vs matrix
    ok = trials[(trials.rating > 0) & trials.rt.notna()]
    m = ok.groupby(["Subject", "code"]).rating.mean().unstack().loc[SUBJECTS, codes].to_numpy()
    eq = np.isclose(m, percep["pleasantness_duringEEG"])
    assert eq.sum() == 218, eq.sum()
    for i, j in zip(*np.where(~eq)):  # the two exceptions are one dropped trial: x/29 vs x/30
        s = ok[(ok.Subject == SUBJECTS[i]) & (ok.code == codes[j])].rating
        assert len(s) == 30 and any(np.isclose((s.sum() - k) / 29, percep["pleasantness_duringEEG"][i, j])
                                    for k in range(1, 6))
    # 3. SI Table S1 / S2
    for key, (mean, sd) in S1.items():
        x = percep[key]
        assert np.allclose(x.mean(0), mean, atol=0.051), key
        assert np.allclose(x.std(0, ddof=1), sd, atol=0.051), key
    sim = percep["similarity"].mean(1)  # (45 pairs,)
    lower = {}
    for k, (i, j) in enumerate(itertools.combinations(range(10), 2)):
        lower[(j, i)] = sim[k]
    flat = [lower[(r, c)] for r in range(1, 10) for c in range(r)]
    assert np.allclose(flat, S2_LOWER, atol=0.051)
    # 4. SI Table S4 = true-class marginals of the cross-subject confusion matrices
    true_marg = conf_x.sum(axis=1)  # (true, time, subject)
    assert (true_marg == true_marg[:, :1, :]).all()
    assert (true_marg[:, 0, :].T == np.array(S4)).all()


# ---------------------------------------------------------------- tables
def stimuli_table(codes, labels, cache):
    lk = cache["lookups"]
    rows = []
    for code, label, (name, abbr, pct, supplier) in zip(codes, labels, ODORS):
        cid = lk[name]["cid"]
        cas, via = "", "name"
        if cid is None and name in EXTRA_CAS:
            cas = EXTRA_CAS[name]
            cid = lk[cas]["cid"]
            via = "cas_from_dravnieks_atlas"
        rows.append(dict(Stimulus=code, CID=cid, name=name, abbreviation=abbr, event_label=label,
                         CAS=cas, cid_lookup=(via if cid is not None else "unresolved"),
                         concentration_pct=pct, solvent="propylene glycol", supplier=supplier))
    df = pd.DataFrame(rows).set_index("Stimulus")
    df["CID"] = df["CID"].astype("Int64")
    return df


def molecules_table(cids, cache):
    props = cache["properties"]
    rows = [props[str(c)] for c in sorted(set(int(c) for c in cids))]
    df = pd.DataFrame(rows).set_index("CID").sort_index()
    return df[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]


def main():
    verify_raw()
    cache = json.loads(CACHE.read_text())
    codes, labels = parse_codes()
    trials = read_trials()
    assert sorted(trials.Subject.unique()) == sorted(SUBJECTS)
    assert set(trials.code) == set(codes)

    pr = ZIPROOT / "ProcData/Perception/RawData"
    percep = {}
    for k in ["intensity", "pleasantness_duringEEG", "trigeminal", "unip_pleasant", "unip_unpleasant"]:
        percep[k] = h5(pr / f"{k}.mat", "percep")  # MATLAB 10 odors x 22 subjects -> (22, 10)
        assert percep[k].shape == (22, 10)
    percep["quality"] = h5(pr / "quality.mat", "percep")  # MATLAB 10 x 44 x 22 -> (22, 44, 10)
    percep["similarity"] = h5(pr / "similarity.mat", "percep")  # MATLAB 22 x 45 -> (45, 22)
    assert percep["quality"].shape == (22, 44, 10) and percep["similarity"].shape == (45, 22)

    dec = ZIPROOT / "Analysis/Decoding"
    conf_x = sio.loadmat(dec / "multiclass_crosssubject/GroupConfmat.mat")  # MATLAB v5 file
    times_cx = conf_x["times"].ravel().astype(int)
    conf_x = conf_x["Confmat"]  # (true, predicted, time, held-out subject)
    check_mapping(codes, trials, percep, conf_x)

    stimuli = stimuli_table(codes, labels, cache)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    molecules_table(stimuli["CID"].dropna(), cache).to_csv(HERE / "molecules.csv", **CSV_KW)

    # subjects
    n_trials = trials.groupby("Subject").size()
    subjects = pd.DataFrame({"Subject": SUBJECTS,
                             "paper_subject": [f"sub{i:02d}" for i in range(1, 23)],
                             "n_eeg_trials_logged": [int(n_trials[s]) for s in SUBJECTS],
                             "n_eeg_trials_valid": conf_x.sum(axis=1)[:, 0, :].sum(0).astype(int)}).set_index("Subject")
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)

    # behavior_1: per subject x odor scalar ratings, as released
    b1 = []
    for i, s in enumerate(SUBJECTS):
        for j, c in enumerate(codes):
            b1.append(dict(Stimulus=c, Subject=s,
                           intensity_1_5=percep["intensity"][i, j],
                           pleasantness_eeg_mean_1_5=percep["pleasantness_duringEEG"][i, j],
                           unipolar_pleasantness_1_5=percep["unip_pleasant"][i, j],
                           unipolar_unpleasantness_1_5=percep["unip_unpleasant"][i, j],
                           trigeminal_lateralization_pct_correct=percep["trigeminal"][i, j]))
    b1 = pd.DataFrame(b1).sort_values(["Stimulus", "Subject"]).set_index("Stimulus")
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)

    # behavior_2: per-trial pleasantness during EEG, from the run logs
    t = trials.copy()
    responded = t.rt.notna()  # no key press within 7 s -> RT NaN; the shown number is not a rating
    t["responded"] = responded
    t["no_odor_reported"] = responded & (t.rating == 0)  # instructed: report 0 if no odor sensed
    t["pleasantness_1_5"] = t.rating.where(responded & (t.rating > 0)).astype("Int64")
    t["rt_ms"] = t.rt.astype("Int64")
    b2 = (t.rename(columns={"code": "Stimulus", "rating": "raw_rating_0_5"})
          [["Stimulus", "Subject", "run", "trial", "pleasantness_1_5", "raw_rating_0_5", "rt_ms",
            "responded", "no_odor_reported"]]
          .sort_values(["Subject", "run", "trial"]).set_index("Stimulus"))
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)

    # behavior_3: quality, 44 descriptors (names not released; index = position in quality.mat)
    q = percep["quality"]
    b3 = [dict(Stimulus=c, Subject=s, descriptor_index=d + 1, applicability_1_5=q[i, d, j])
          for i, s in enumerate(SUBJECTS) for d in range(44) for j, c in enumerate(codes)]
    b3 = pd.DataFrame(b3).sort_values(["Stimulus", "Subject", "descriptor_index"]).set_index("Stimulus")
    b3.to_csv(HERE / "behavior_3.csv", **CSV_KW)

    # behavior_4: pairwise similarity (mean of forward and reverse presentation)
    pairs = list(itertools.combinations(range(10), 2))
    b4 = [dict(StimulusA=codes[a], StimulusB=codes[b], Subject=s,
               similarity_0_100=percep["similarity"][k, i])
          for k, (a, b) in enumerate(pairs) for i, s in enumerate(SUBJECTS)]
    b4 = pd.DataFrame(b4).set_index("StimulusA")
    b4.to_csv(HERE / "behavior_4.csv", **CSV_KW)

    # physiology_1/2: pairwise decoding accuracy (subject-wise holdout CV / leave-one-subject-out)
    for n, folder in [(1, "pairwise_subjectwise"), (2, "pairwise_crosssubject")]:
        path = dec / folder / "GroupAccs.mat"
        acc = h5(path, "Accs")  # MATLAB time x subject x pair -> (pair, subject, time)
        times = h5(path, "times").ravel().astype(int)
        with h5py.File(path, "r") as f:
            titles = ["".join(map(chr, f[r][()].ravel())) for r in f["TitleLabels"][()].ravel()]
        expect = [f"{labels[a]}vs{labels[b]}" for a, b in pairs]
        assert titles == expect and acc.shape == (45, 22, 35)
        assert times.tolist() == list(range(-200, 1501, 50))
        rows = []
        for k, (a, b) in enumerate(pairs):
            for i, s in enumerate(SUBJECTS):
                for ti, tm in enumerate(times):
                    rows.append((codes[a], codes[b], s, tm, acc[k, i, ti]))
        df = pd.DataFrame(rows, columns=["StimulusA", "StimulusB", "Subject", "time_ms",
                                         "decoding_accuracy_0_1"]).set_index("StimulusA")
        df.to_csv(HERE / f"physiology_{n}.csv", **CSV_KW)

    # physiology_3/4: 10-class decoding confusion counts (subject-wise / cross-subject)
    with h5py.File(dec / "multiclass_subjectwise/GroupConfmat.mat", "r") as f:
        cs = f["Confmat"][()]  # MATLAB (true, predicted, time, subject) -> (subject, time, predicted, true)
        times_cs = f["times"][()].ravel().astype(int)
    cs = cs.transpose(3, 2, 1, 0)  # -> (true, predicted, time, subject), like conf_x
    for conf, times in [(cs, times_cs), (conf_x, times_cx)]:
        assert conf.shape == (10, 10, 35, 22) and times.tolist() == list(range(-200, 1501, 50))
        tm = conf.sum(axis=1)
        assert (tm == tm[:, :1, :]).all()  # true-class totals cannot depend on time; predicted can
        assert not (conf.sum(axis=0) == conf.sum(axis=0)[:, :1, :]).all()
    for n, conf, times in [(3, cs, times_cs), (4, conf_x, times_cx)]:
        rows = [(codes[a], codes[b], s, tm, int(conf[a, b, ti, i]))
                for a in range(10) for b in range(10) for i, s in enumerate(SUBJECTS)
                for ti, tm in enumerate(times)]
        assert all(float(conf[a, b, ti, i]).is_integer()
                   for a in range(10) for b in range(10) for i in range(22) for ti in range(35))
        df = pd.DataFrame(rows, columns=["Stimulus", "predicted_Stimulus", "Subject", "time_ms",
                                         "n_predictions"]).set_index("Stimulus")
        df.to_csv(HERE / f"physiology_{n}.csv", **CSV_KW)


if __name__ == "__main__":
    main()
