"""Replay Sec. 3.6 and Table S6.9 from S4.2-S4.4 with no force fit."""

from itertools import product
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from numpy.typing import NDArray

from replay import O, V, check, rows

Array = NDArray[np.float64]
MO, W = "u34_Mo800", "u34_W800"


def read_forces(text: str) -> dict[str, Array]:
    """Keep S4 units (Ry/bohr) throughout. All reported ratios are dimensionless."""
    runs: dict[str, Array] = {}
    for name, atom, *values in rows(text, "forces"):
        i = int(atom) - 1
        run = runs.setdefault(name, np.full((96, 9), np.nan))
        if not 0 <= i < 96 or len(values) != 9 or not np.isnan(run[i]).all():
            raise ValueError((name, atom))
        run[i] = np.asarray(values, dtype=float)
    if any(not np.isfinite(run).all() for run in runs.values()):
        raise ValueError("Incomplete force table")
    return runs


def level_terms(text: str, runs: dict[str, Array]) -> tuple[Array, Array]:
    """Average opposite shifts after orienting both towards W minus Mo."""
    levels = {}
    for name, *values in rows(text, "levels"):
        d, p9, p42, vbm = map(float, values)
        levels[name] = np.array([d - vbm, d - (p9 + p42) / 2])
    gap = levels[W] - levels[MO]
    response = np.zeros_like(runs[MO])
    for base, shift, sign, ref in [(MO, "orthoMo", 1, 1.03157),
                                   (W, "orthoW", -1, 0.99517)]:
        # A common denominator gives a negative fraction for the W shift.
        fraction = float(np.mean((levels[shift] - levels[base]) / gap))
        check(sign * fraction, ref, 5)
        response += (runs[shift] - runs[base]) / (2 * fraction)
    total = response[:, :3]
    # For the ortho-atomic shift, the Hubbard block includes the direct force.
    return total, total - response[:, 3:6]


def hopping_terms(text: str, runs: dict[str, Array]) -> tuple[Array, Array]:
    """Retain Hubbard forces and subtract the explicit hopping force only."""
    weights = {k: float(w) for k, _, w in rows(text, "weights")}
    order = [f"{orb}{i + 1}" for orb in ("p", "s") for i in O]
    w = np.array([weights[key] for key in order]).reshape(2, 6)
    if not np.all(w > 0):
        raise ValueError("Expected positive W-Mo weights in S4.3")
    changes = np.stack([runs[key] - runs[MO] for key in order])
    bonds = (changes[:, :, :3] - changes[:, :, 6:]).reshape(2, 6, 96, 3)
    terms = (w[:, :, None, None] * bonds).reshape(12, 96, 3)
    mean_sum = np.einsum("i,ijak->ak", w.mean(axis=1), bonds)
    return terms, mean_sum


def metrics(target: Array, estimate: Array) -> Array:
    """Return cosine, norm ratio and relative squared error in percent."""
    y, p = target.ravel(), estimate.ravel()
    c = (y @ p) / (norm(y) * norm(p))
    r = norm(p) / norm(y)
    error = 100 * (1 + r**2 - 2 * r * c)
    np.testing.assert_allclose(error, 100 * (norm(y - p) / norm(y))**2)
    return np.array([c, r, error])


def main() -> None:
    text = Path(__file__).with_name("S4-replay.md").read_text(encoding="utf8")
    runs = read_forces(text)
    target = runs[W][:, :3] - runs[MO][:, :3]
    terms, mean_sum = hopping_terms(text, runs)
    hop = terms.sum(axis=0)
    level, implicit = level_terms(text, runs)
    single = [metrics(target[V], term[V])[0] for term in terms]
    check([min(single), max(single)], [-0.091, 0.409])
    basis = terms[:, V].reshape(12, -1)
    signed = np.array(list(product((1, -1), repeat=12))) @ basis
    y = target[V].ravel()
    cosines = (signed @ y) / (norm(signed, axis=1) * norm(y))
    if not np.all(cosines[1:] < cosines[0] - 1e-12):
        raise ValueError("All-positive assignment is not the unique maximum")
    print("Single-term range", min(single), max(single))
    print("All-positive maximum over 4096 signs", cosines[0])
    print("Sec. 3.6: cosine, norm ratio, relative squared error (%)")
    for label, estimate, c, r, e in [
        ("hop", hop, 0.981, 0.503, 26.6),
        ("level", level, 0.972, 0.645, 16.2),
        ("sum", hop + level, 0.994, 1.127, 2.9),
    ]:
        values = metrics(target[V], estimate[V])
        check(values[:2], [c, r])
        check(values[2], e, 1)
        print(label, values)
    # Each 12-site block starts with four metals. Site 1 is the dopant.
    all_v = np.array([i for i in range(1, 96) if i % 12 < 4])
    partner = 88 - 1
    groups = [
        ("Ten shared V", V, [26.60, 16.17, 2.91, 11.48, 20.01, 2.35]),
        ("Nine V", V[V != partner], [24.48, 27.12, 2.20, 25.69, 3.40, 4.46]),
        ("Dimer partner", [partner], [28.14, 8.22, 3.44, 1.16, 32.08, 0.81]),
        ("All 31 V", all_v, [27.42, 15.97, 2.85, 11.50, 19.01, 2.67]),
        ("Six nearest O", O, [42.20, 37.27, 32.92, 345.30, 156.03, 67.40]),
        ("All 96 atoms", np.arange(96), [46.02, 35.01, 24.33, 277.63, 196.78, 37.62]),
    ]
    # The last estimate is an after-the-fact scale check.
    estimates = [hop, level, hop + level, implicit, hop + implicit, 2 * mean_sum]
    print("Table S6.9: relative squared errors (%) in printed column order")
    for name, atoms, expected in groups:
        values = [metrics(target[atoms], x[atoms])[2] for x in estimates]
        check(values, expected, 2)
        print(name, *(f"{value:.2f}" for value in values))
    for atoms, ref in [(V, 0.989), (O, 0.848)]:
        check(metrics(target[atoms], mean_sum[atoms])[0], ref)


if __name__ == "__main__":
    main()
