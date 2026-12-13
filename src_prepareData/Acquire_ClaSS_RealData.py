"""Prepare ClaSS-compatible TXT + metadata for FLiPS.

Acquisition rules are adapted from the three dataset_creation notebooks
in the ClaSS supporting repository (Ermshaus, Schäfer, Leser, 2024).
Run with Python 3.11 and wfdb 3.4.1; see README_RealData.txt.
No segmentation or original-signal redistribution is performed.
"""
from pathlib import Path
import argparse
import ast
import csv
import io
import tempfile
import urllib.request
import zipfile
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SETS = {"mHealth": 90, "MIT-BIH-Arr": 96, "MIT-BIH-VE": 22}
PHYSIO = {"MIT-BIH-Arr": "mitdb", "MIT-BIH-VE": "vfdb"}
COLS = [(5, "X-Acc"), (6, "Y-Acc"), (7, "Z-Acc"),
        (8, "X-Gyro"), (9, "Y-Gyro"), (10, "Z-Gyro"),
        (11, "X-Mag"), (12, "Y-Mag"), (13, "Z-Mag")]

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read_reference(ds):
    path = HERE / "reference_metadata" / ds / "meta_data.csv"
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            name = row["name"]
            cp = tuple(ast.literal_eval(row["true_cps"]))
            require(int(row["Window_size"]) == 0 and int(row["margin"]) == 0,
                    f"Unexpected legacy metadata: {name}")
            require(name not in result or result[name] == cp,
                    f"Conflicting duplicate reference: {name}")
            result[name] = cp
    require(len(result) == SETS[ds], f"Unexpected reference count: {ds}")
    return result

def mhealth_logs(archive):
    """Support UCI archives with log files directly or in an inner ZIP."""
    logs = {}
    def collect(zf, depth=0):
        for member in zf.infolist():
            if member.is_dir():
                continue
            base = Path(member.filename).name
            if base.lower().endswith(".log"):
                require(base not in logs, f"Duplicate log: {base}")
                logs[base] = zf.read(member)
            elif base.lower().endswith(".zip") and depth < 2:
                with zipfile.ZipFile(io.BytesIO(zf.read(member))) as inner:
                    collect(inner, depth+1)
    with zipfile.ZipFile(archive) as zf:
        collect(zf)
    return logs

def iter_mhealth(archive):
    logs = mhealth_logs(archive)
    for subject in range(1, 11):
        name = f"mHealth_subject{subject}.log"
        require(name in logs, f"Missing {name} in {archive}")
        ts = pd.read_csv(io.BytesIO(logs.pop(name)), sep="\t", header=None)
        require(ts.shape[1] == 24, f"Expected 24 columns: {name}")
        ts = ts.drop(ts[ts.iloc[:, -1] == 0].index)
        labels = ts.iloc[:, -1].to_numpy()
        cps = np.flatnonzero(labels[1:] != labels[:-1]) + 1
        for col, suffix in COLS:
            yield f"mHealth_Subject{subject}_Ankle_{suffix}", cps, ts.iloc[:, col].to_numpy()

def iter_physionet(ds, local_root=None):
    import wfdb
    db = PHYSIO[ds]
    if local_root is None:
        url = f"https://physionet.org/files/{db}/1.0.0/RECORDS"
        with urllib.request.urlopen(url, timeout=120) as response:
            records = response.read().decode("utf-8").splitlines()
    else:
        records = (local_root / db / "RECORDS").read_text(encoding="utf-8").splitlines()
    for subject in records:
        subject = subject.strip()
        if not subject:
            continue
        if local_root is None:
            rec = wfdb.rdrecord(subject, pn_dir=f"{db}/1.0.0")
            ann = wfdb.rdann(subject, "atr", pn_dir=f"{db}/1.0.0")
        else:
            record = str(local_root / db / subject)
            rec = wfdb.rdrecord(record)
            ann = wfdb.rdann(record, "atr")
        cps = np.asarray(ann.sample)[np.asarray(ann.symbol) == "+"][1:]
        for signal, sig_name in enumerate(rec.sig_name):
            # The official VE notebook does not append a channel index.
            # Repeated keys therefore use the LAST channel, just as data[name]=ts.
            name = f"{ds}_{sig_name}_Subject{subject}"
            yield name, cps, rec.p_signal[:, signal]

def prepare_one(ds, iterator, stage, reference):
    dst = stage / ds
    txt = dst / ds
    txt.mkdir(parents=True)
    seen = {}
    repeats = 0
    for name, cp, x in iterator:
        cp = tuple(int(c) for c in cp)
        require(name in reference, f"Unexpected series: {ds}/{name}")
        require(cp == reference[name], f"GT mismatch: {ds}/{name}")
        x = np.asarray(x, dtype=np.float64)
        require(x.ndim == 1 and len(x) and np.isfinite(x).all(),
                f"Invalid time series: {ds}/{name}")
        require(all(0 < c < len(x) for c in cp), f"CP outside series: {name}")
        if name in seen:
            require(ds == "MIT-BIH-VE" and seen[name][0] == cp,
                    f"Unexpected duplicate: {ds}/{name}")
            repeats += 1
        path = txt / (name + ".txt")
        np.savetxt(path, x, fmt="%.17g")
        require(np.array_equal(np.loadtxt(path, ndmin=1), x),
                f"TXT round-trip mismatch: {name}")
        seen[name] = (cp, len(x))
    require(set(seen) == set(reference),
            f"Missing series in {ds}: {sorted(set(reference)-set(seen))}")
    require(repeats == (22 if ds == "MIT-BIH-VE" else 0),
            f"Unexpected duplicate count: {ds}: {repeats}")
    with (dst / "meta_data.csv").open("w", encoding="utf-8", newline="") as f:
        # MATLAB's legacy-compatible reader requires quoted CP fields.
        f.write("name,Window_size,margin,true_cps\n")
        for name in sorted(seen):
            cp, _ = seen[name]
            f.write(f'{name},0,0,"[{",".join(map(str,cp))}]"\n')
    print(f"{ds}: {len(seen)} unique series; "
          f"{sum(v[1] for v in seen.values())} samples; "
          f"{repeats} repeated keys; names and GT PASS", flush=True)
    return seen

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mhealth-zip", type=Path,
                        default=HERE.parent / "original" / "mhealth+dataset.zip")
    parser.add_argument("--output", type=Path,
                        default=HERE.parent / "original" / "realData" / "datasets")
    parser.add_argument("--physionet-local", type=Path,
                        help="Optional folder containing mitdb/ and vfdb/ with RECORDS, .hea, .dat, .atr files")
    args = parser.parse_args()
    require(args.mhealth_zip.is_file(), f"Missing UCI archive: {args.mhealth_zip}")
    output = args.output.resolve()
    for ds in SETS:
        require(not (output / ds).exists(), f"Output already exists: {output / ds}")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="class_realdata_", dir=output) as tmp:
        stage = Path(tmp)
        for ds in SETS:
            ref = read_reference(ds)
            iterator = (iter_mhealth(args.mhealth_zip) if ds == "mHealth"
                        else iter_physionet(ds, args.physionet_local))
            prepare_one(ds, iterator, stage, ref)
        for ds in SETS:
            (stage / ds).rename(output / ds)
    print("PASS: 208 unique series prepared. Next: Prepare_RealData in MATLAB.")

if __name__ == "__main__":
    main()
