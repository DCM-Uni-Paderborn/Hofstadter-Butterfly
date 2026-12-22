"""Extract the lower sheet for each series and the one accepted outer-SCF case."""

import argparse
import hashlib
import math
import re
from pathlib import Path

import numpy as np
from graphene_distances import table
from graphene_inputs import DATA, cases, verify


def identifier(r):
    n = math.isqrt(int(r["lower_c"]) // 2)
    name = f"{r['basis'].split('-')[0]}_{n}_{float(r['separation_angstrom']):.2f}"
    if int(r["index"]) == 0:
        return name
    if name == "SZV_25_2.15" and int(r["index"]) == 33:
        return name + "_outer"


def generate(dest, check=False):
    seen = set()
    with np.load(DATA / "inputs.npz") as archive:
        for _, r in cases():
            name = identifier(r)
            if name is None:
                continue
            folder = dest / name
            assert name not in seen
            seen.add(name)
            if not check:
                folder.mkdir(parents=True, exist_ok=True)
            for key, file in (
                ("cell", "cell.dat"),
                ("input", "input_proj_dos.inp"),
                ("xyz", "atoms.xyz"),
            ):
                sha = r[key + "_sha256"]
                buf = archive[sha].tobytes()
                verify(buf, sha)
                if key == "xyz":
                    lower = int(r["lower_c"])
                    atoms = buf.splitlines(keepends=True)[2 : lower + 2]
                    assert len(atoms) == lower
                    assert all(
                        a.split()[0] == b"C" and float(a.split()[-1]) == 0
                        for a in atoms
                    )
                    buf = f"{lower}\n\n".encode() + b"".join(atoms)
                if check or (folder / file).exists():
                    assert (folder / file).read_bytes() == buf
                else:
                    (folder / file).write_bytes(buf)
    assert len(seen) == 17


def collect(dest):
    """Keep the spin energies, occupations and Fermi levels, not peak-normalized DOS."""
    generate(dest, check=True)
    records, spectra = [], {}
    for _, r in cases():
        name = identifier(r)
        if name is None:
            continue
        folder = dest / name
        text = (folder / "sheet.out").read_text()
        assert "SCF run converged" in text and "SCF run NOT converged" not in text
        assert "PROGRAM ENDED" in text and "ABORT" not in text
        assert "CP2K version 2023.1" in text
        assert "Atomic guess:" in text
        n = int(r["lower_c"])
        assert [int(t) for t in re.findall(r"Number of electrons:\s+(\d+)", text)] == [
            2 * n
        ] * 2
        nmo = 2 * n + 300
        assert [
            int(t) for t in re.findall(r"Number of molecular orbitals:\s+(\d+)", text)
        ] == [nmo] * 2
        steps = sum(map(int, re.findall(r"SCF run converged in\s+(\d+)", text)))
        assert steps > 0
        if int(r["index"]):
            assert "outer SCF loop converged" in text
        energy = float(
            re.search(r"ENERGY\| Total FORCE_EVAL.*?:\s+([-+.0-9Ee]+)", text)[1]
        )
        columns = []
        record = {
            "name": name,
            "source": r["series"],
            "index": int(r["index"]),
            "lower_c": n,
            "nmo_per_spin": nmo,
            "scf_steps": steps,
            "energy_ha": energy,
        }
        for spin in ("ALPHA", "BETA"):
            (path,) = folder.glob(f"graphene_pdos-{spin}_list1-1.pdos")
            with path.open() as f:
                header = next(f)
            assert f"list 1 of {n} atoms" in header
            ef = float(re.search(r"E\(Fermi\)\s*=\s*([-+.0-9Ee]+)", header)[1])
            levels = np.loadtxt(path)
            mo, e, occ = levels[:, :3].T
            kind = folder / f"graphene_pdos-{spin}_k1-1.pdos"
            np.testing.assert_array_equal(
                levels[:, :3], np.loadtxt(kind, usecols=(0, 1, 2))
            )
            np.testing.assert_allclose(levels[:, 3:].sum(1), 1.0, atol=2e-5, rtol=0)
            np.testing.assert_array_equal(mo, np.arange(1, nmo + 1))
            assert np.all(np.diff(e) >= 0) and e[0] < ef < e[-1]
            assert np.all((occ >= 0) & (occ <= 1)) and abs(occ.sum() - 2 * n) < 0.1
            if columns:
                assert record["fermi_ha"] == ef
            record["fermi_ha"] = ef
            record[spin.lower() + "_sha256"] = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
            columns.append(np.column_stack([e, occ]))
        records.append(record)
        spectra[name] = np.stack(columns)
    assert len(records) == len(spectra) == 17
    np.savez_compressed(DATA / "matched_sheets.npz", **spectra)
    table("matched_sheets", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--extract", type=Path)
    mode.add_argument("--collect", type=Path)
    args = parser.parse_args()
    if args.extract:
        generate(args.extract)
    else:
        collect(args.collect)
