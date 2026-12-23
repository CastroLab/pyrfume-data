#!/usr/bin/env python
"""Extract the compact raw intermediates for churgin_2023 from the Zenodo release.

Source: Zenodo record 14252278 (doi:10.5281/zenodo.14252278, CC-BY-4.0), single file
``odor-loci-of-individuality.zip`` (5.7 GB). Only ~1,850 small members are needed, so this script
reads them by HTTP range requests (``remotezip``) instead of downloading the whole zip. A local copy
of the zip (``--zip``) or a directory where the members were already extracted (``--extracted``,
verified member-by-member against the zip's CRC-32) may be used instead.

Members used (all under odor-loci-of-individuality/OLOI_experiments/):
  ORNvsPN_analysis_ALLDATA/{orn,pn}_alldata/<recording>/
      *clusterResponses_Volumes{,2}.mat              grnResponse (13 odors x clusters x 20 volumes), t
      *clusterResponses_Volumes{,2}_manualLabels.mat clusterLabels (glomerulus name per cluster)
      fly*_behavior.mat (or fly*_odorExperience.mat) occ, preocc (behavioural occupancy fractions)
  ORNvsPN_analysis_ALLDATA/plot_individual_fly_data/{gh146rawdata,orcorawdata}.csv and
      ALL{PN,ORN}flyindices{,L,R}.csv            authors' own exported peak-response matrices
                                                 (copied verbatim; used by main.py for QC)
The directory listing of the zip also gives the behavioural assay of every recording: the same
recording folders appear under ORN_analysis/ornflies and PN_analysis/allData (OCT vs MCH) or under
ORN_analysis_oct_vs_air_choice/ornflies_oct_vs_air and PN_analysis_oct_vs_air_choice/alldata
(OCT vs air).

Outputs (in raw/):
  recordings.csv                one row per recording (lobe x odor-panel delivery)
  glomerulus_timecourses.csv.gz dF/F time course (20 volumes) per recording x labelled cluster x odor,
                                only for clusters whose manual label is a glomerulus name in the
                                authors' 39-glomerulus list (utilities/odorPanel_12_DoORData.mat,
                                publishedOR.gh146glomerulusNames); numbered (unlabelled) clusters
                                are not used by the authors and are not extracted.
  glomerulus_list.csv           the authors' 39 glomerulus names (publishedOR.gh146glomerulusNames),
                                in their order (defines the authors' matrix row order)
  zip_members.csv               name, size, CRC-32 of every member used (provenance)
  gh146rawdata.csv, orcorawdata.csv, ALL*flyindices*.csv  verbatim copies

Dependencies beyond STANDARDS §10: remotezip (range-request zip reader). Run once; main.py only
reads the outputs.
"""
import argparse
import csv
import gzip
import io
import shutil
import zlib
from pathlib import Path

import numpy as np
import scipy.io as sio

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
URL = "https://zenodo.org/api/records/14252278/files/odor-loci-of-individuality.zip/content"
ROOT = "odor-loci-of-individuality/OLOI_experiments/"
ALLDATA = ROOT + "ORNvsPN_analysis_ALLDATA/"
ASSAY_DIRS = {
    ("ORN", "OCT-MCH"): ROOT + "ORN_analysis/ornflies/",
    ("ORN", "OCT-AIR"): ROOT + "ORN_analysis_oct_vs_air_choice/ornflies_oct_vs_air/",
    ("PN", "OCT-MCH"): ROOT + "PN_analysis/allData/",
    ("PN", "OCT-AIR"): ROOT + "PN_analysis_oct_vs_air_choice/alldata/",
}
VERBATIM = ["gh146rawdata.csv", "orcorawdata.csv", "ALLPNflyindices.csv", "ALLPNflyindicesL.csv",
            "ALLPNflyindicesR.csv", "ALLORNflyindices.csv", "ALLORNflyindicesL.csv",
            "ALLORNflyindicesR.csv"]
GLOM_LIST = ROOT + "utilities/odorPanel_12_DoORData.mat"
N_ODORS, N_VOL = 13, 20


class Source:
    """Reads zip members from the remote zip, a local zip, or a verified extracted directory."""

    def __init__(self, zip_path=None, extracted=None):
        import zipfile
        if zip_path:
            self.zf = zipfile.ZipFile(zip_path)
        else:
            import remotezip
            self.zf = remotezip.RemoteZip(URL)
        self.info = {i.filename: i for i in self.zf.infolist()}
        self.extracted = Path(extracted) if extracted else None

    def names(self):
        return sorted(self.info)

    def read(self, name):
        info = self.info[name]
        if self.extracted is not None and (self.extracted / name).exists():
            data = (self.extracted / name).read_bytes()
        else:
            data = self.zf.read(name)
        if len(data) != info.file_size or (zlib.crc32(data) & 0xFFFFFFFF) != info.CRC:
            raise ValueError(f"size/CRC-32 mismatch for {name}")
        return data


def loadmat(data, **kw):
    return sio.loadmat(io.BytesIO(data), **kw)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", help="local copy of odor-loci-of-individuality.zip")
    ap.add_argument("--extracted", help="directory with members already extracted (CRC-verified)")
    args = ap.parse_args()
    src = Source(args.zip, args.extracted)
    names = src.names()
    RAW.mkdir(exist_ok=True)

    gloms = loadmat(src.read(GLOM_LIST), squeeze_me=True, struct_as_record=False)
    glom_names = [str(g) for g in gloms["publishedOR"].gh146glomerulusNames]
    used = [GLOM_LIST]

    assay_of = {}
    for (ct, assay), d in ASSAY_DIRS.items():
        for n in names:
            if n.startswith(d):
                rec = n[len(d):].split("/")[0]
                if rec:
                    if assay_of.get((ct, rec), assay) != assay:
                        raise ValueError(f"{ct} {rec} listed under two assays")
                    assay_of[(ct, rec)] = assay

    rec_rows, tc_rows = [], []
    for ct, sub in [("ORN", "orn_alldata/"), ("PN", "pn_alldata/")]:
        prefix = ALLDATA + sub
        recs = sorted({n[len(prefix):].split("/")[0] for n in names
                       if n.startswith(prefix) and n[len(prefix):].split("/")[0]})
        for rec in recs:
            members = sorted(n for n in names if n.startswith(prefix + rec + "/") and not n.endswith("/"))
            fn = [m.split("/")[-1] for m in members]
            resp = [m for m, f in zip(members, fn) if "clusterResponses_Volumes" in f and not f.endswith("_manualLabels.mat")]
            labs = [m for m, f in zip(members, fn) if "clusterResponses_Volumes" in f and f.endswith("_manualLabels.mat")]
            # behaviour file is fly*_behavior.mat, except 10 PN recordings (191202 flies 12, 14, 17,
            # OCT-AIR) where it is fly*_odorExperience.mat with the same variables (occ, preocc);
            # the authors' scripts load whichever is present.
            beh = [m for m in members if m.endswith("_behavior.mat") or m.endswith("_odorExperience.mat")]
            if not (len(resp) == len(labs) == len(beh) == 1 and len(members) == 3):
                raise ValueError(f"unexpected member set for {rec}: {members}")
            used += members
            r = loadmat(src.read(resp[0]), variable_names=["grnResponse", "t"])
            g = np.asarray(r["grnResponse"], dtype=float)
            if g.ndim == 2:  # a single cluster is stored as 13 x 20
                g = g[:, None, :]
            t = np.ravel(r["t"])
            if g.shape[0] != N_ODORS or g.shape[2] != N_VOL or len(t) != N_VOL:
                raise ValueError(f"{rec}: grnResponse shape {g.shape}, t {t.shape}")
            lab = loadmat(src.read(labs[0]), squeeze_me=True)["clusterLabels"]
            lab = [x if isinstance(x, str) else "" for x in np.atleast_1d(lab)]  # empty cells -> ""
            # Some label files list more entries than there are clusters; the extra entries are
            # empty or numeric placeholders (never a glomerulus name), so MATLAB never indexes them.
            if len(lab) < g.shape[1] or any(x in glom_names for x in lab[g.shape[1]:]):
                raise ValueError(f"{rec}: {len(lab)} labels for {g.shape[1]} clusters")
            n_extra_labels = len(lab) - g.shape[1]
            lab = lab[:g.shape[1]]
            b = loadmat(src.read(beh[0]), squeeze_me=True)
            rec_rows.append({
                "cell_type": ct, "recording": rec, "assay": assay_of[(ct, rec)],
                "n_clusters": g.shape[1], "n_extra_label_entries": n_extra_labels, "labels": ";".join(lab),
                "t_first_s": repr(float(t[0])), "t_last_s": repr(float(t[-1])),
                "occ": repr(float(b["occ"])), "preocc": repr(float(b["preocc"])),
                "response_file": resp[0].split("/")[-1], "behavior_file": beh[0].split("/")[-1],
            })
            for j, name in enumerate(lab):
                if name not in glom_names:
                    continue
                for o in range(N_ODORS):
                    tc_rows.append([ct, rec, j + 1, name, o + 1] + [repr(float(v)) for v in g[o, j, :]])

    with open(RAW / "recordings.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rec_rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rec_rows)
    header = ["cell_type", "recording", "cluster", "label", "odor_index"] + [f"v{k:02d}" for k in range(1, N_VOL + 1)]
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(header)
    w.writerows(tc_rows)
    with open(RAW / "glomerulus_timecourses.csv.gz", "wb") as fh:
        with gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, filename="") as gz:  # deterministic bytes
            gz.write(buf.getvalue().encode())
    with open(RAW / "glomerulus_list.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["index", "glomerulus"])
        w.writerows([[i + 1, g] for i, g in enumerate(glom_names)])
    for f in VERBATIM:
        n = ALLDATA + "plot_individual_fly_data/" + f
        (RAW / f).write_bytes(src.read(n))
        used.append(n)
    with open(RAW / "zip_members.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["member", "size_bytes", "crc32"])
        for n in sorted(used):
            w.writerow([n, src.info[n].file_size, f"{src.info[n].CRC:08x}"])
    print(len(rec_rows), "recordings;", len(tc_rows), "time-course rows")


if __name__ == "__main__":
    main()
