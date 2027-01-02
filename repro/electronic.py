"""Derive all 36 coefficients without opening any force or weight table."""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm

ROOT = Path(__file__).resolve().parent
BLOCK = ROOT / "blocks"
RY = 13.605693122994
SITES = (9, 22, 29, 35, 42, 68)
FIRST = (57, 133, 185, 209, 261, 413)
IMAGES = [(0, 0, 0), (0, 0, -1), (0, 0, 0),
          (0, 0, 0), (0, 0, -1), (-1, 0, -1)]
D = list(range(5, 10))
IDS = D + [i + j for i in FIRST for j in range(4)]
STEP = 0.10
A = np.ndarray


def load(name: str, n: int, m: int) -> A:
    """Read 27 column-major blocks of complex doubles."""
    raw = np.fromfile(BLOCK / name, dtype="<c16")
    return raw.reshape(27, m, n).transpose(0, 2, 1)


def check_input(folder: Path, columns: list[int], mesh: A, c: A) -> None:
    binary = (folder / "level_matrix.bin").read_bytes()
    n = len(columns)
    head = np.frombuffer(binary, "<i4", count=n + 3)
    np.testing.assert_array_equal(head, [20261207, n, 27] + columns)
    dtype = np.dtype([("k", "<f8", 3), ("field", "<c16", (n, n))])
    rec = np.frombuffer(binary, dtype, offset=head.nbytes)
    np.testing.assert_allclose(rec["k"], mesh[:, 1:4], atol=1e-12, rtol=0)
    np.testing.assert_allclose(rec["field"].transpose(0, 2, 1), c,
                               atol=1e-10, rtol=0)


def levels() -> dict[str, list[float]]:
    """Mean shell energies in Ry and band edges in Ha, returned in eV."""
    result = {}
    for folder in sorted((ROOT / "levels").iterdir()):
        if not folder.is_dir():
            continue
        np.testing.assert_array_equal(np.loadtxt(folder / "select.txt").ravel(),
                                      D + [58, 59, 60, 262, 263, 264])
        h = np.fromfile(folder / "Hsel.bin", "<c16").reshape(27, 11, 11)
        w = np.loadtxt(folder / "mesh.tsv")[:, 4]
        e = np.average(h.diagonal(axis1=1, axis2=2).real, axis=0, weights=w)
        edges = np.loadtxt(folder / "edges.csv", delimiter=",", skiprows=1)
        np.testing.assert_array_equal(edges[:, 0], np.arange(1, 28))
        result[folder.name] = (RY * np.array([
            e[:5].mean(), e[5:8].mean(), e[8:].mean(), 2 * edges[:, 1].max()
        ])).tolist()
    return result


def derive() -> dict:
    mesh = np.loadtxt(BLOCK / "mesh.tsv")
    w = mesh[:, 4] / mesh[:, 4].sum()
    k = np.array(list(itertools.product((0, 1/3, -1/3), repeat=3)))
    lattice = np.array([[11.486, 0, 0], [0, 9.034, 0],
                        [-5.791785939, 0, 9.056363268]])
    np.testing.assert_allclose(mesh[:, 1:4] @ lattice.T / 11.486, k,
                               atol=1e-9, rtol=0)
    h = {el: load(f"{el}800.bin", 5, 24) * RY for el in ("Mo", "W")}
    plan = {"labels": [f"O{i}{s}" for s in ("", "S") for i in SITES]}
    delta = {}
    mismatch = {}
    norms = {str(i): [] for i in SITES}
    for el, folder in (("Mo", ROOT / "inputs"), ("W", ROOT / "W")):
        alpha = float((ROOT / "inputs" / f"atomic{el}" /
                       "level_strength_eV.dat").read_text())
        p = load(f"P-{el}.bin", 29, 5)
        plus = alpha * (p @ p.conj().transpose(0, 2, 1))
        sign = np.r_[np.ones(5), -np.ones(24)]
        minus = sign[:, None] * plus * sign
        check_input(folder / "plus", IDS, mesh, plus)
        check_input(folder / "minus", IDS, mesh, minus)
        b = plus[:, :5, 5:]
        shift = w @ plus[:, :5, :5].trace(axis1=1, axis2=2).real / 5
        odd_sq = 2 * (w @ np.sum(abs(b)**2, axis=(1, 2)))
        coeff = []
        for index, label in enumerate(plan["labels"]):
            j = index % 6
            sub = [1, 2, 3] if index < 6 else [0]
            short = ("p" if index < 6 else "s") + str(SITES[j])
            sel = [4*j + a for a in sub]
            phase = np.exp(2j * np.pi * (k @ IMAGES[j]))
            # Inverse Bloch transform to the image of the nearest oxygen.
            factors = (w * phase.conj())[:, None, None]
            t, field = [np.sum(factors * m[:, :, sel], axis=0)
                        for m in (h[el], b)]
            norms[str(SITES[j])].append(float(norm(t)))
            direction = t / (np.sqrt(2) * norm(t))
            path = folder / (short if el == "Mo" else label)
            if el == "W" and label in ("O9", "O42"):
                # These runs used real-space tensors. Keep the exact inputs.
                x, y = np.loadtxt(path / "direction.dat").T
                used = (x + 1j * y).reshape(5, 3)
                err = norm(used - direction) / norm(used)
                if not err < 1e-4:
                    raise ValueError(f"{label} tensor mismatch {err}")
                mismatch[label] = float(err)
                direction = used
            else:
                ids = D + [FIRST[j] + a for a in sub]
                c = np.zeros((27, len(ids), len(ids)), complex)
                amp = STEP * phase[:, None, None] * direction
                c[:, :5, 5:] = amp
                c[:, 5:, :5] = amp.conj().transpose(0, 2, 1)
                check_input(path, ids, mesh, c)
            np.testing.assert_allclose(2 * norm(direction)**2, 1, atol=1e-10, rtol=0)
            # The adjoint doubles the real Frobenius product.
            coeff.append(float(2 * np.vdot(direction, field).real / STEP))
            if el == "Mo":
                tw = np.sum(factors * h["W"][:, :, sel], axis=0)
                delta[short] = float(2 * np.vdot(direction, tw - t).real / STEP)
        plan[el] = dict(weights=coeff, dbar=float(shift),
                        coverage=float(STEP**2 * np.dot(coeff, coeff) / odd_sq))
    return dict(plan=plan, W_minus_Mo=delta, levels=levels(), S3_norms=norms,
                W_tensor_relative_errors=mismatch)


if __name__ == "__main__":
    print(json.dumps(derive(), indent=2, allow_nan=False))
