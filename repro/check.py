"""Check input records, then replay the paper with freshly derived values."""
from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
import tempfile
from hashlib import sha256
from pathlib import Path

import numpy as np

from electronic import ROOT, RY, derive

DATA = ROOT.parent / "data"
FENCE = chr(96) * 3


def read_csv(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream))[1:]


def verify_inputs() -> None:
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Electronic record hash mismatch for {name}")
    for folder, count in [("inputs", 32), ("W", 14)]:
        cases = read_csv(ROOT / folder / "cases.csv")
        files = {r[0]: r[-1 if folder == "inputs" else -2] for r in cases
                 if r[0] != "base"}
        if len(files) != count:
            raise ValueError(f"Unexpected case count in {folder}")
        for tag, expected in files.items():
            path = ROOT / folder / tag / "scf.in"
            if sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError(f"Input hash mismatch in {path}")


def verify_norms(result: dict) -> None:
    text = (DATA / "S3-orbitals.md").read_text(encoding="utf-8")
    for site, norms in result["S3_norms"].items():
        row, = [r for r in text.splitlines() if r.startswith(f"| {site} |")]
        expected = np.array(row.strip("|").split("|")[-4:], float)
        np.testing.assert_allclose(norms, expected, atol=5e-7, rtol=0)


def rebuild_w(data: Path) -> None:
    """Native force retains the SCF correction. Remove Hubbard only once."""
    records = read_csv(ROOT / "W/components.csv")
    keys = [(tag, int(i), int(j)) for tag, i, j, *_ in records]
    lookup = {(r[0], int(r[1])): r[2:] for r in read_csv(data / "W-residual.csv")}
    if len(lookup) != 15 * 96 or sorted(keys) != sorted(
        (tag, i, j) for tag, i in lookup for j in (1, 2, 3)
    ):
        raise ValueError("Incomplete or duplicate W components")
    native, direct, total, hub = np.array([r[3:] for r in records], float).T
    np.testing.assert_allclose(native + direct, total, rtol=0, atol=1e-10)
    residual = (native - hub) * (RY / 0.529177210903)
    ref = [float(lookup[tag, i][j - 1]) for tag, i, j in keys]
    np.testing.assert_allclose(residual, ref, rtol=0, atol=1e-11)
    values = dict(zip(keys, residual))
    with (data / "W-residual.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["case", "atom", "x_eV_A", "y_eV_A", "z_eV_A"])
        for tag, i in lookup:
            writer.writerow([tag, i, *(values[tag, i, j] for j in (1, 2, 3))])


def replace_table(text: str, name: str, values: dict[str, list[float]]) -> str:
    start = f"\n{FENCE}csv {name}\n"
    prefix, tail = text.split(start)
    old, suffix = tail.split("\n" + FENCE, 1)
    header, *rows = old.splitlines()
    if len(rows) != len(values):
        raise ValueError(name)
    output = [header]
    for tag, *ref in csv.reader(rows):
        row = values[tag]
        np.testing.assert_allclose(row, np.array(ref, float), atol=1e-11, rtol=0)
        output.append(",".join([tag, *map(str, row)]))
    return prefix + start + "\n".join(output) + "\n" + FENCE + suffix


def prepare(data: Path, result: dict) -> None:
    """Only the temporary copies of the tables receive the new values."""
    plan = result["plan"]
    path = data / "weights.json"
    ref = json.loads(path.read_text())
    if plan["labels"] != ref["labels"]:
        raise ValueError("Probe order mismatch")
    for el in ("Mo", "W"):
        for key, value in plan[el].items():
            np.testing.assert_allclose(value, ref[el][key], atol=1e-11, rtol=0)
        print(el, "d shift (eV) %.8f, coverage %.6f%%" %
              (plan[el]["dbar"], 100 * plan[el]["coverage"]))
    path.write_text(json.dumps(plan, allow_nan=False), encoding="utf-8")
    delta = result["W_minus_Mo"]
    weights = {k: [v, delta[k]] for k, v in zip(delta, plan["Mo"]["weights"])}
    path = data / "S4-replay.md"
    text = replace_table(path.read_text(encoding="utf-8"), "weights", weights)
    text = replace_table(text, "levels", result["levels"])
    forces = text.split(f"\n{FENCE}csv forces\n")[1].split("\n" + FENCE)[0]
    if list(csv.reader(forces.splitlines()))[1:] != read_csv(data / "forces.csv"):
        raise ValueError("S4.4 and forces.csv differ")
    path.write_text(text, encoding="utf-8")
    rebuild_w(data)


def replay(data: Path) -> None:
    for script in ("replay", "patterns", "cross", "force_difference",
                   "subspace", "cancellation", "bond_groups", "pair"):
        proc = subprocess.run([sys.executable, "-B", "-X", "utf8", script + ".py"],
                              check=True, cwd=data, stdout=subprocess.PIPE,
                              encoding="utf-8")
        lines = proc.stdout.splitlines()
        if script == "cancellation":
            case = next(line for line in lines if line.startswith("10 W "))
            np.testing.assert_allclose(np.array(case.split()[2:6], float),
                                       [1.845, -1.183, .662, .677],
                                       rtol=0, atol=.0005)
            print("S6.7 W, near / other / sum / norm ratio", *case.split()[2:6])
        if script == "subspace":
            for el, expected in (("Mo", 72.5), ("W", 64.0)):
                row = next(r for r in lines if r.startswith(f"{el} V10 True "))
                np.testing.assert_allclose(float(row.split()[6]), expected,
                                           rtol=0, atol=.05)
        if script == "force_difference":
            print("3.6   cosine / norm ratio / relative squared error (%)")
            for line in lines:
                if line.startswith(("hop ", "level ", "sum ")):
                    print(line)
        if "--verbose" in sys.argv:
            print(proc.stdout)
        print("OK", script + ".py")


def main() -> None:
    verify_inputs()
    result = derive()
    verify_norms(result)
    print("OK 46 SCF inputs, 26 matrix inputs and two W tensors")
    print("Relative tensor differences", result["W_tensor_relative_errors"])
    with tempfile.TemporaryDirectory() as directory:
        data = Path(directory) / "data"
        shutil.copytree(DATA, data)
        prepare(data, result)
        print("OK 36 weights, eight level rows and 4320 W force components")
        replay(data)
    print("PASS  Electronic blocks to force comparisons. No SCF calculation.")


if __name__ == "__main__":
    main()
