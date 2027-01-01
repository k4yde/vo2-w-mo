"""Reconstruct Fig. 5 from the archived forces. Run with Python and NumPy."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from replay import CONV, O, V, directions, remove, rows

ROOT = Path(__file__).resolve().parent
Array = NDArray[np.float64]


def load_forces() -> dict[str, Array]:
    """Return residual forces in eV/angstrom, retaining the SCF correction."""
    text = (ROOT / "S4-replay.md").read_text(encoding="utf8")
    data: dict[str, Array] = {}
    for name, atom, *values in rows(text, "forces"):
        total, hub, direct = np.array(values, float).reshape(3, 3)
        field = data.setdefault(name, np.full((96, 3), np.nan))
        field[int(atom) - 1] = (total - hub - direct) * CONV
    with (ROOT / "W-residual.csv").open() as stream:
        for row in csv.DictReader(stream):
            field = data.setdefault("W_" + row["case"], np.full((96, 3), np.nan))
            field[int(row["atom"]) - 1] = [float(row[c + "_eV_A"]) for c in "xyz"]
    if len(data) != 47 or not all(np.isfinite(f).all() for f in data.values()):
        raise ValueError("Incomplete force record")
    return data


def check_pair(data: dict[str, Array]) -> None:
    mode = directions()[0][2].reshape(96, 3)
    for el, sign in (("Mo", 1), ("W", -1)):
        for tag in ("ortho", "atomic"):
            shift = data[tag + el] - data["u34_" + el + "800"]
            parts = (mode * shift).sum(axis=1)[[0, 87]]
            if not sign * parts[1] > 0 > sign * parts.sum():
                raise ValueError("Unexpected pair response")
            print(tag + el, "dopant, dimer partner, pair", *parts, parts.sum())


def main() -> None:
    data = load_forces()
    check_pair(data)
    plan = json.loads((ROOT / "weights.json").read_text())
    refs = {}
    with (ROOT / "final.csv").open() as stream:
        for tag, site, axis, p, y in list(csv.reader(stream))[1:]:
            refs[tag, int(site), axis] = (float(p), float(y))
    mo = [c + str(i + 1) for c in "ps" for i in O]
    bonds = {
        "Mo": np.stack([data[k] - data["u34_Mo800"] for k in mo]),
        "W": np.stack([data["W_" + k] - data["W_base"] for k in plan["labels"]]),
    }
    print("target_from_source_group_mode  cosine  norm ratio  squared error (relative)")
    with (ROOT / "before.csv").open() as stream:
        early = {(tag, int(i), c): (float(p), y)
                 for tag, i, c, p, y in list(csv.reader(stream))[1:]}
    if early.keys() != refs.keys() or len(refs) != 4 * 2 * 3 * (6 + 9 + 10):
        raise ValueError("Incomplete set of Cartesian components")
    for key, (prediction, target_value) in early.items():
        if prediction != refs[key][0] or (key[0].startswith("W_") and target_value):
            raise ValueError("Mismatch in the archived predictions")
    for el, lo, hi in (("Mo", 0.50, 1.90), ("W", -0.50, -1.65)):
        # Hold the target weights and the interpolated on-site direction fixed.
        weights = np.array(plan[el]["weights"])
        frac = (plan[el]["dbar"] - lo) / (hi - lo)
        axis = ((1 - frac) * data["trial" + el] + frac * data["ortho" + el]
                - data["u34_" + el + "800"])
        prefix = "W_" if el == "W" else ""
        odd = (data[prefix + "plus"] - data[prefix + "minus"]) / 2
        for group, ids in (("O6", O), ("V9", V[V != 87]), ("V10", V)):
            r = axis[ids].ravel()
            for source, fields in bonds.items():
                pred = weights @ fields[:, ids].reshape(12, -1)
                target = odd[ids].ravel()
                for mode in ("raw", "projected"):
                    tag = f"{el}_from_{source}_{group}_{mode}"
                    if mode == "projected":
                        pred, target = remove(pred, r), remove(target, r)
                    expected = [refs[tag, i + 1, c] for i in ids for c in "xyz"]
                    # S4 uses printed forces, so allow rounding in Ry/bohr.
                    np.testing.assert_allclose(
                        np.column_stack((pred, target)), expected, atol=1e-5, rtol=0
                    )
                    ratio = np.linalg.norm(pred) / np.linalg.norm(target)
                    cosine = (pred @ target) / (ratio * (target @ target))
                    error = np.sum((pred - target) ** 2) / (target @ target)
                    print(tag, f"{cosine:.6f} {ratio:.6f} {error:.6f}")


if __name__ == "__main__":
    main()
