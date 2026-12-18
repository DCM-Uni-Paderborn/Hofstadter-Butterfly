"""Package or recover the exact CP2K input triplets (no outputs or jobs)."""

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/dft_audit"
NAMES = {
    "input_proj_dos.inp": "input_sha256",
    "atoms.xyz": "xyz_sha256",
    "cell.dat": "cell_sha256",
}


def cases():
    with (DATA / "calculations.csv").open() as fp:
        for row in csv.DictReader(fp):
            config = f"{row['index']}_angle_{float(row['angle_deg']):.1f}"
            path = Path(row["series"]) / config
            if path.is_absolute() or ".." in path.parts:
                raise ValueError(path)
            yield path, row


def verify(buf, key):
    if not key or hashlib.sha256(buf).hexdigest() != key:
        raise ValueError(f"Incorrect input digest {key}")


def pack(raw):
    objects = {}
    for path, row in cases():
        for name, field in NAMES.items():
            buf = (raw / "Results_from_cluster" / path / name).read_bytes()
            key = row[field]
            verify(buf, key)
            objects[key] = np.frombuffer(buf, dtype=np.uint8)
    np.savez_compressed(DATA / "inputs.npz", **dict(sorted(objects.items())))


def check(destination):
    with np.load(DATA / "inputs.npz", allow_pickle=False) as archive:
        cases_checked = set()
        keys = set()
        for path, row in cases():
            if path in cases_checked:
                raise ValueError(path)
            cases_checked.add(path)
            for name, field in NAMES.items():
                key = row[field]
                keys.add(key)
                buf = archive[key].tobytes()
                verify(buf, key)
                if destination is not None:
                    folder = destination / path
                    folder.mkdir(parents=True, exist_ok=True)
                    with (folder / name).open("xb") as fp:
                        fp.write(buf)
        assert keys == set(archive.files)
        print(f"Verified {len(cases_checked)} decks, {len(keys)} distinct files.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", type=Path, help="author archive root for rebuilding")
    parser.add_argument("--extract", type=Path, help="empty destination directory")
    args = parser.parse_args()
    if args.pack:
        pack(args.pack)
    check(args.extract)
