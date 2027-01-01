"""Reproduce Table S6.6 with Python 3.11+ and NumPy. Run from any directory."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
Array = NDArray[np.float64]
O = [9, 22, 29, 35, 42, 68]
V = [2, 3, 14, 26, 27, 38, 40, 63, 87, 88]
ALL_V = [i for i in range(2, 97) if (i - 1) % 12 < 4]
GROUPS = [("O6", O, True), ("V9", V[:-1], True), ("V10", V, True),
          ("V31", ALL_V, True), ("V10", V, False)]


def forces() -> dict[str, Array]:
    """Read electronic Table S4.4 and the W archive into eV/angstrom."""
    data: dict[str, Array] = {}
    for name, prefix in [("forces.csv", ""), ("W-residual.csv", "W_")]:
        with (ROOT / name).open(newline="") as stream:
            reader = csv.reader(stream)
            next(reader)
            for tag, site, *values in reader:
                field = data.setdefault(prefix + tag, np.full((96, 3), np.nan))
                i = int(site) - 1
                if not 0 <= i < 96 or np.isfinite(field[i]).any():
                    raise ValueError((tag, site))
                if prefix:
                    field[i] = np.array(values, float)
                else:
                    # ALPHA is already in the Hubbard term for ortho-atomic runs.
                    t, h, d = np.array(values, float).reshape(3, 3)
                    field[i] = (t - h - d) * (13.605693122994 / 0.529177210903)
    if not all(np.isfinite(x).all() for x in data.values()):
        raise ValueError("Incomplete force data")
    return data


def scores(y: Array, x: Array, w: Array) -> list[float]:
    """Remove the 2p span after any group-specific uniform-shift projection."""
    fp = x[:, :6]
    u, sigma, _ = np.linalg.svd(fp, full_matrices=False)
    if sigma[-1] <= sigma[0] * max(fp.shape) * np.finfo(float).eps:
        raise ValueError("Unexpected rank loss in the six 2p responses")
    q = np.eye(y.size) - u @ u.T
    z = q @ y
    b = q @ (x[:, 6:] @ w[6:])
    err = y - x @ w
    fit = np.linalg.lstsq(fp, y, rcond=None)[0]
    np.testing.assert_allclose(y - fp @ fit, z, atol=1e-12)
    np.testing.assert_allclose(q @ err, z - b, atol=1e-12)
    scale = 100 / (y @ y)
    return [scale * (z @ z), scale * (err @ err), scale * norm(z - b)**2,
            100 * (1 - norm(z - b)**2 / (z @ z)),
            (z @ b) / (norm(z) * norm(b)), norm(b) / norm(z)]


def main() -> None:
    f = forces()
    plan = json.loads((ROOT / "weights.json").read_text(encoding="utf8"))
    if plan["labels"] != [f"O{i}{s}" for s in ("", "S") for i in O]:
        raise ValueError("Unexpected bond order")
    print("cell group removed fit_pct full_pct outside_pct reduction_pct cos ratio")
    for el, lo, hi, prefix in [("Mo", .5, 1.90, ""), ("W", -.5, -1.65, "W_")]:
        # Interpolate the uniform shift axis at the mean local operator shift.
        frac = (plan[el]["dbar"] - lo) / (hi - lo)
        axis = ((1 - frac) * f["trial" + el] + frac * f["ortho" + el]
                - f["u34_" + el + "800"])
        odd = (f[prefix + "plus"] - f[prefix + "minus"]) / 2
        labels = ([c + str(i) for c in "ps" for i in O] if el == "Mo"
                  else ["W_" + tag for tag in plan["labels"]])
        ref = f["u34_Mo800" if el == "Mo" else "W_base"]
        fields = np.stack([f[k] - ref for k in labels], axis=-1)
        for group, sites, remove in GROUPS:
            ids = np.array(sites) - 1
            r = axis[ids].ravel()
            p = np.eye(r.size)
            if remove:
                p -= np.outer(r, r) / (r @ r)
            values = scores(p @ odd[ids].ravel(), p @ fields[ids].reshape(-1, 12),
                            np.array(plan[el]["weights"]))
            print(el, group, remove, *(f"{v:.8f}" for v in values))


if __name__ == "__main__":
    main()
