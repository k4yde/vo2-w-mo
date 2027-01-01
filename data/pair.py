"""Reproduce Tables S7.2, S7.3 and the chain-axis comparison in S7.1."""
from __future__ import annotations

import csv
from itertools import product
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]
ROOT = Path(__file__).resolve().parent
RY_BOHR = 13.605693122994 / 0.529177210903


def geometry() -> tuple[Array, Array]:
    """Fixed M1 lattice (angstrom), nearest-image pair axis and S7.1 mode."""
    cell = np.array([[11.486, 0, 0], [0, 9.034, 0],
                     [-5.791785939, 0, 9.056363268]])
    dopant = np.array([.1210, .4875, .0125])
    partner = np.array([.8790, .5125, .9875])
    offsets = np.array(list(product((-1, 0, 1), repeat=3)))
    images = (partner - dopant + offsets) @ cell
    pair = images[np.argmin(np.linalg.norm(images, axis=1))]
    axis = pair / np.linalg.norm(pair)
    metal = np.array([.0982462091, .0943440056, -.0940798933])
    oxygen = np.array([.0118982688, -.0377375282, .0189008596])
    signs = np.array([[1, 1, 1], [1, -1, 1], [-1, 1, -1], [-1, -1, -1]])
    block = np.vstack((metal * signs, oxygen * signs,
                       oxygen * signs[[1, 0, 3, 2]]))
    mode = np.tile(block, (8, 1))
    np.testing.assert_allclose(mode[0], -mode[87])
    np.testing.assert_allclose(np.linalg.norm(mode), 1, atol=1e-9, rtol=0)
    return axis, mode


def decompose(delta: Array, axis: Array, mode: Array) -> Array:
    """Signed contributions, retaining the normalization over all 96 sites."""
    h = mode[0]
    parallel = (h @ axis) * axis
    pair_force = delta[0] - delta[87]
    other = np.ones(96, dtype=bool)
    other[[0, 87]] = False
    terms = np.array([parallel @ pair_force, (h - parallel) @ pair_force,
                      np.sum(mode[other] * delta[other])])
    np.testing.assert_allclose(terms.sum(), np.sum(mode * delta), atol=1e-12)
    return terms


def main() -> None:
    axis, mode = geometry()
    with (ROOT / "forces.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    print("U N pristine Mo W parallel transverse other94 W-Mo")
    # The monoclinic a axis follows the chain, tilted from the short bond.
    chain = np.array([1.0, 0.0, 0.0])
    chain_rows: list[tuple[int, float, float]] = []
    for u, prefix in [(0, "u0_"), (3.4, "u34_")]:
        for n in (800, 801):
            fields = []
            for site in ("P", "Mo", "W"):
                tag = f"{prefix}{site}{n}"
                group = sorted((r for r in rows if r["run"] == tag),
                               key=lambda row: int(row["atom"]))
                if [int(r["atom"]) for r in group] != list(range(1, 97)):
                    raise ValueError(tag)
                fields.append(np.array([[r[k] for k in ("Tx", "Ty", "Tz")]
                                        for r in group], float) * RY_BOHR)
            forces = [np.sum(mode * field) for field in fields]
            parts = decompose(fields[2] - fields[1], axis, mode)
            print(u, n, *(f"{v:+.8f}" for v in [*forces, *parts, sum(parts)]))
            if u == 3.4:
                along, lateral, _ = decompose(fields[2] - fields[1], chain, mode)
                # Both signed shares use the net projection over all 96 atoms.
                net = forces[2] - forces[1]
                chain_rows.append((n, 100 * along / net, 100 * lateral / net))

    angle = np.degrees(np.arctan2(np.linalg.norm(axis[1:]), abs(axis[0])))
    print(f"Short bond to chain axis (degrees): {angle:.2f}")
    print("U N chain_parallel_pct chain_lateral_pct")
    for n, longitudinal_pct, lateral_pct in chain_rows:
        print(3.4, n, f"{longitudinal_pct:.1f}", f"{lateral_pct:.1f}")


if __name__ == "__main__":
    main()
