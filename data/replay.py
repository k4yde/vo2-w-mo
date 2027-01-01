"""Read S4-replay.md only. Print and test the main-text numerical results."""
from __future__ import annotations

import csv
import itertools
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm

A = np.ndarray
O = np.array([9, 22, 29, 35, 42, 68]) - 1
# All ten V sharing one or more of the six O neighbours, including the dimer partner (V88).
V = np.array([2, 3, 14, 26, 27, 38, 40, 63, 87, 88]) - 1
CONV = 13.605693122994 / 0.529177210903


def rows(text: str, name: str) -> list[list[str]]:
    fence = chr(96) * 3
    start = "\n" + fence + "csv " + name + "\n"
    if text.count(start) != 1:
        raise ValueError(f"Missing or duplicate table {name}")
    table = text.split(start)[1].split("\n" + fence, 1)[0]
    return list(csv.reader(table.splitlines()))[1:]


def check(value: A | float, target: list[float] | float, digits: int = 3) -> None:
    """Tolerance is half of one unit in the final printed decimal."""
    np.testing.assert_allclose(value, target, atol=0.5 * 10**-digits, rtol=0)


def directions() -> tuple[A, A]:
    # S1 fractional coordinates for the four independent metal and eight O sites.
    cell = np.array([[11.486, 0, 0], [0, 9.034, 0],
                     [-5.791785939, 0, 9.056363268]])
    sites = np.array([
        [1210, 4875, 125], [1210, 2625, 2625],
        [3790, 2375, 2375], [3790, 125, 4875],
        [500, 1050, 1000], [500, 1450, 3500],
        [4500, 3550, 1500], [4500, 3950, 4000],
        [1950, 3450, 1450], [1950, 4050, 3950],
        [3050, 950, 1050], [3050, 1550, 3550],
    ]) / 10000
    f = np.vstack([sites + np.array(t) / 2
                   for t in itertools.product(range(2), repeat=3)])
    rad = np.zeros_like(f)
    shifts = np.array(list(itertools.product([-1, 0, 1], repeat=3)))
    modes = np.zeros((3, 96, 3))
    for i in [*O, 87]:
        images = (f[i] - f[0] + shifts) @ cell
        r = images[norm(images, axis=1).argmin()]
        rad[i] = r / norm(r)
        if i == 87:
            modes[2, [0, i]] = [-rad[i], rad[i]]
        else:
            modes[0, i] = rad[i]
            modes[1, i] = rad[i] if norm(r) < 1.94 else -rad[i]
    cage = np.r_[0, O]
    for mode in modes[:2]:
        mode[cage] -= mode[cage].mean(axis=0)
    modes[0] /= norm(modes[0])
    modes[1] -= np.vdot(modes[0], modes[1]) * modes[0]
    modes[1] /= norm(modes[1])
    modes[2] /= norm(modes[2])
    return modes.reshape(3, -1), rad


def metrics(y: A, p: A) -> A:
    """Cosine, fitted scale (diagnostic), norm ratio, unscaled agreement."""
    y, p = y.ravel(), p.ravel()
    if min(norm(y), norm(p)) == 0:
        raise ValueError("Undefined score for a zero vector")
    return np.array([y @ p / norm(y) / norm(p), (y @ p) / (p @ p),
                     norm(p) / norm(y), 1 - norm(y - p)**2 / (y @ y)])


def remove(x: A, r: A) -> A:
    return x - r * (np.vdot(x, r) / np.vdot(r, r))


def main(path: Path) -> None:
    text = path.read_text(encoding="utf-8")
    data: dict[str, A] = {}
    for label, idx, *values in rows(text, "forces"):
        i = int(idx) - 1
        if label not in data:
            data[label] = np.full((96, 9), np.nan)
        if not 0 <= i < 96 or not np.isnan(data[label][i]).all():
            raise ValueError((label, idx))
        data[label][i] = np.array(values, float) * CONV
    if len(data) != 32 or any(not np.isfinite(x).all() for x in data.values()):
        raise ValueError("Incomplete force table")
    total = {k: x[:, :3] for k, x in data.items()}
    native = {k: x[:, :3] - x[:, 6:] for k, x in data.items()}
    residual = {k: native[k] - x[:, 3:6] for k, x in data.items()}
    modes, rad = directions()
    print("3.1   U_N   W-Mo force components (breathing, equalization, pair stretching)   |KW| |KMo| cosine")
    reference = [
        [-1.0165, .5838, 1.0519, 5.532, 4.737, .930],
        [-1.0200, .5846, 1.0112, 5.535, 4.765, .932],
        [-.5037, .6155, .6797, 5.769, 4.517, .970],
        [-.9945, .5275, .7549, 5.777, 4.600, .955],
    ]
    conditions = itertools.product(("u0_", "u34_"), ("800", "801"))
    for (u, n), ref in zip(conditions, reference):
        p, w, m = [total[u + elem + n] for elem in ("P", "W", "Mo")]
        projected = modes @ (w - m).ravel()
        stats = np.array([norm(w - p), norm(m - p), metrics(w - p, m - p)[0]])
        print(u + n, projected, stats)
        check(projected, ref[:3], 4)
        check(stats, ref[3:])
    delta = total["u34_W800"] - total["u34_Mo800"]
    denom = modes @ delta.ravel()
    check(denom, [-0.504, 0.616, 0.680])
    levels = {}
    for name, *vals in rows(text, "levels"):
        d, p9, p42, vbm = map(float, vals)
        levels[name] = d - np.array([vbm, (p9 + p42) / 2])
    print("3.2-3.3  rho(VBM, O), mean, force changes along the three coordinates, tau, margin")
    for elem, other, sign in (("Mo", "W", 1), ("W", "Mo", -1)):
        base = "u34_" + elem + "800"
        diff = levels["u34_" + other + "800"] - levels[base]
        for method in ("trial", "ortho", "atomic"):
            name = method + elem
            rho = (levels[name] - levels[base]) / diff
            change = modes @ (total[name] - total[base]).ravel()
            tau = sign * change / denom
            print(name, rho, rho.mean(), change, tau, 0.04 / np.abs(denom))
            if method == "ortho":
                check(change, [-.406, .025, .379] if elem == "Mo"
                      else [.359, -.034, -.393])
                check(0.04 / np.abs(denom), [.079, .065, .059])
                check(rho, [1.066, .997] if elem == "Mo" else [1.034, .956])
            if method == "trial":
                shift = sign * min(2.0, round(10 / rho.mean()) * 0.05)
                print("second ALPHA", shift)
                check(shift, 1.90 if elem == "Mo" else -1.65, 2)
            else:
                expected = {"orthoMo": [1.032, 0.806, 0.040, 0.557],
                            "atomicMo": [1.054, -3.258, 0.526, 0.693],
                            "orthoW": [0.995, 0.712, 0.055, 0.579],
                            "atomicW": [1.011, -2.864, 0.480, 0.653]}
                check(np.r_[rho.mean(), tau], expected[name])

    def response(name: str) -> A:
        return residual[name] - residual["u34_Mo800"]

    for name in ("orthoMo", "atomicMo", "plus"):
        tr = modes[0] @ (total[name] - total["u34_Mo800"]).ravel()
        rr = modes[0] @ response(name).ravel()
        print("3.3 breathing", name, "total, residual, removed", tr, rr, tr - rr)
        values = {"orthoMo": [-.406, 1.520], "atomicMo": [1.641, 1.684],
                  "plus": [.439, 1.771]}
        check(np.array([tr, rr]), values[name])
    frac = (1.7370629078531465 - 0.50) / (1.90 - 0.50)
    onsite = (1 - frac) * response("trialMo") + frac * response("orthoMo")
    odd = (response("plus") - response("minus")) / 2
    even = (response("plus") + response("minus")) / 2
    weights = rows(text, "weights")
    names = [row[0] for row in weights]
    if names != [f"{ch}{i+1}" for ch in "ps" for i in O]:
        raise ValueError("Unexpected response order")
    a, b = np.array([row[1:] for row in weights], float).T
    columns = np.array([response(name) for name in names])
    keep_hub = np.array([native[name] - native["u34_Mo800"] for name in names])
    rng = np.random.Generator(np.random.PCG64(20261210))
    signs = np.array(list(itertools.product((-1, 1), repeat=12)))
    for g, idx in enumerate((O, V)):
        r = onsite[idx].ravel()
        y = remove(odd[idx].ravel(), r)
        half_sum = remove(even[idx].ravel(), r)
        at = remove(response("atomicMo")[idx].ravel(), r)
        cp = remove(response("plus")[idx].ravel(), r)
        print("3.3", idx + 1, metrics(at, cp)[[0, 2]], norm(y), norm(half_sum))
        check(metrics(at, cp)[[0, 2]], [[.970, 1.099], [.735, .981]][g])
        check(norm(y), [.402, .155][g])
        check(norm(half_sum), [.0484, .0143][g], 4)
        x = columns[:, idx].reshape(12, -1)
        avg = np.repeat(a.reshape(2, 6).mean(axis=1), 6)
        raw = a @ x
        p = remove(raw, r)
        p2 = remove(a[:6] @ x[:6], r)
        score = metrics(y, p)
        print("3.4 |r|, removed target/prediction coefficients, |y|, |p|",
              norm(r), odd[idx].ravel() @ r / (r @ r), raw @ r / (r @ r),
              norm(y), norm(p))
        print("2p, both, mean [cos, scale, norm ratio, agreement]",
              metrics(y, p2), score, metrics(y, remove(avg @ x, r)))
        bound = 1 - metrics(y, p2)[0]**2
        print("4.3 best 2p relative squared error", bound)
        check([bound, 1 - score[3], norm(y), norm(p)],
              [[.094126, .052751, .401897, .320432],
               [.103382, .025567, .154796, .141437]][g], 6)
        check(metrics(y, p2), [[.952, .821, 1.159, .863],
                               [.947, .957, .989, .895]][g])
        check(score, [[.993, 1.245, .797, .947], [.990, 1.084, .914, .974]][g])
        check(metrics(y, remove(avg @ x, r))[[0, 3]],
              [[.959, .905], [.910, .827]][g])
        # Hold the magnitudes fixed while changing the signs of the weights.
        p_signs = np.array(list(itertools.product((-1, 1), repeat=6)))
        p_trials = (p_signs * np.abs(a[:6])) @ x[:6]
        p_trials -= np.outer(p_trials @ r / (r @ r), r)
        p_cos = (p_trials @ y) / (norm(p_trials, axis=1) * norm(y))
        p_hits = np.count_nonzero(p_cos >= metrics(y, p2)[0] - 1e-12)
        print("2p hits among 64 signs", p_hits)
        trials = (signs * np.abs(a)) @ x
        trials -= np.outer(trials @ r / (r @ r), r)
        cosines = (trials @ y) / (norm(trials, axis=1) * norm(y))
        hits = np.count_nonzero(cosines >= score[0] - 1e-12)
        if hits != 1 or not np.all(signs[cosines.argmax()] == -1):
            raise ValueError("Sign control failed")
        tied = (np.tile(p_signs, (1, 2)) * np.abs(a)) @ x
        tied -= np.outer(tied @ r / (r @ r), r)
        tied_cos = (tied @ y) / (norm(tied, axis=1) * norm(y))
        paired_hits = np.count_nonzero(tied_cos >= score[0] - 1e-12)
        if p_hits != 1 or paired_hits != 1:
            raise ValueError("Check 2p and paired sign controls")
        # Shuffle whole triples before removing the parallel component.
        for block, count in (("independent", hits), ("tied", paired_hits)):
            lower = 0
            for _ in range(2000):
                shuffled = raw.reshape(-1, 3)[rng.permutation(len(idx))]
                lower += int(metrics(y, remove(shuffled.ravel(), r))[0] < score[0])
            print("sign hits", count, block, "shuffle count below", lower)
            if block == "independent" and lower != [1997, 2000][g]:
                raise ValueError("Check seed, atom order and draw sequence")

        # Here the Hubbard term stays in both groups. Do not apply remove().
        group_cols = keep_hub[:, idx].reshape(12, -1)
        q = (b @ group_cols).reshape(-1, 3)
        mean = np.repeat(b.reshape(2, 6).mean(axis=1), 6)
        qm = (mean @ group_cols).reshape(-1, 3)
        for k, pred in enumerate((q, qm)):
            out = metrics(delta[idx], pred)
            print("S6.4", ("bond", "mean")[k], out)
            check(out[[0, 2, 3]], [[.767, .669, .578], [.848, .737, .706],
                                   [.981, .503, .734], [.989, .511, .750]][2*g+k])
        if g == 0:
            radial = [field[8] @ rad[8] for field in
                      (total["u34_W800"], total["u34_Mo800"], delta)]
            radial.extend([q[0] @ rad[8], qm[0] @ rad[8]])
            gain = ((q - delta[O])**2 - (qm - delta[O])**2).sum(axis=1)
            print("O9 W, Mo, difference, bond, mean", radial, "gain", gain)
            check(np.array(radial), [2.130, 1.694, .436, -.150, -.003])
            check(np.array([gain[0], gain[1:].sum()]), [.1505, -.0028], 4)
    print("PASS: selected main-text values and controls at printed precision")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else
         Path(__file__).with_name("S4-replay.md"))
