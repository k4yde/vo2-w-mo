"""Check Tables S6.1–S6.5 from S4 and the matched W800 records."""
from __future__ import annotations

import csv
import json
from itertools import permutations, product
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from replay import CONV, O, V, metrics, remove, rows

Vector = NDArray[np.float64]
Forces = dict[tuple[str, int], Vector]
ROOT = Path(__file__).resolve().parent

# S1 puts the four metal positions first in each twelve-site block.
# Remove Mo at site 1. All array indices below start at zero.
ALL_V = np.flatnonzero(np.arange(96) % 12 < 4)[1:]
GROUPS = (
    ("Six O", O),
    ("Nine V", V[V != 87]),
    ("Ten V", V),
    ("All 31 V", ALL_V),
)


def read_forces(text: str) -> Forces:
    """Keep the printed total, Hubbard and explicit forces in separate rows."""
    result: Forces = {}
    for run, site, *values in rows(text, "forces"):
        key = (run, int(site))
        if key in result:
            raise ValueError(f"Duplicate force entry {key}")
        result[key] = np.array(values, float).reshape(3, 3) * CONV
    return result


def assignment_scores(
    y: Vector, probes: Vector, onsite: Vector, weights: Vector
) -> tuple[Vector, int]:
    """Reassign complete 2p and 2s pairs, keeping the force columns fixed."""
    scores = []
    for order in permutations(range(6)):
        trial = weights[:, order].ravel() @ probes
        scores.append(metrics(y, remove(trial, onsite))[3])
    values = np.array(scores)
    original = values[0]  # The first assignment is the identity.
    rank = 1 + int(np.count_nonzero(values > original + 1e-12))
    ties = np.count_nonzero(np.abs(values - original) <= 1e-12)
    if values.size != 720 or ties != 1:
        raise ValueError("Unexpected assignment count or tie count")
    return np.array([original, np.median(values), values.max()]), rank


def control_scores(
    y: Vector, probes: Vector, onsite: Vector, weights: Vector, is_oxygen: bool
) -> tuple[Vector, int, int, int]:
    """Repeat the mean, sign and atom-shuffle controls for a given group."""
    mean = np.repeat(weights.mean(axis=1), 6) @ probes
    cosine, _, _, score = metrics(y, remove(mean, onsite))
    raw = weights.ravel() @ probes
    observed = metrics(y, remove(raw, onsite))[0]

    def hits(signs: Vector) -> int:
        trials = (signs * np.abs(weights.ravel())) @ probes
        trials -= np.outer(trials @ onsite / (onsite @ onsite), onsite)
        lengths = np.linalg.norm(trials, axis=1) * np.linalg.norm(y)
        return int(np.count_nonzero(trials @ y / lengths >= observed - 1e-12))

    independent = hits(np.array(list(product((-1, 1), repeat=12)), float))
    paired = hits(np.tile(list(product((-1, 1), repeat=6)), (1, 2)))
    rng = np.random.Generator(np.random.PCG64(20261210))
    if not is_oxygen:
        # Start each alternative V list after the same two oxygen blocks.
        for _ in range(4000):
            rng.permutation(len(O))
    atoms = raw.reshape(-1, 3)
    below = 0
    for _ in range(2000):
        trial = atoms[rng.permutation(len(atoms))].ravel()
        below += int(metrics(y, remove(trial, onsite))[0] < observed)
    return np.array([cosine, 1 - score]), independent, paired, below


def w_comparison(sites: NDArray[np.integer], forces: Forces) -> tuple[float, float]:
    """Compare projected W C+ and atomic responses on the same sites."""
    def residual(name: str) -> Vector:
        total, hub, direct = np.stack(
            [forces[name, int(i) + 1] for i in sites], axis=1
        )
        return (total - hub - direct).ravel()

    # The local operator used its own independently converged W reference.
    local = residual("W800_Cplus") - residual("W800_reference")
    base = residual("u34_W800")
    atomic = residual("atomicW") - base
    dbar = json.loads((ROOT / "weights.json").read_text())["W"]["dbar"]
    fraction = (dbar - (-0.50)) / (-1.65 - (-0.50))
    axis = ((1 - fraction) * (residual("trialW") - base)
            + fraction * (residual("orthoW") - base))
    cosine, _, ratio, _ = metrics(remove(atomic, axis), remove(local, axis))
    return float(cosine), float(ratio)


def group_rows(
    label: str,
    sites: NDArray[np.integer],
    forces: Forces,
    names: list[str],
    weights: Vector,
    substitution: Vector,
) -> list[tuple[int, str]]:
    """Construct a new on-site vector and projection for each atom list."""
    def vector(name: str) -> Vector:
        # Concatenate x, y, z in site order separately for T, H and D.
        return np.concatenate([forces[name, int(i) + 1] for i in sites], axis=1)

    base = vector("u34_Mo800")

    def response(name: str, *, keep_hubbard: bool = False) -> Vector:
        total, hubbard, explicit = vector(name) - base
        if keep_hubbard:
            return total - explicit
        return total - hubbard - explicit

    def row(*fields: str) -> str:
        return "| " + " | ".join((label, *fields)) + " |"

    def numbers(values: Vector) -> str:
        return " | ".join(f"{v:.6f}" for v in values)

    records: list[tuple[int, str]] = []
    frac = (1.7370629078531465 - 0.50) / (1.90 - 0.50)
    onsite = (1 - frac) * response("trialMo") + frac * response("orthoMo")
    plus, minus = response("plus"), response("minus")
    odd = (plus - minus) / 2
    y = remove(odd, onsite)
    probes = np.stack([response(name) for name in names])
    for channel, count in (("2p", 6), ("2p + 2s", 12)):
        raw = weights.ravel()[:count] @ probes[:count]
        for mode, target, pred in (
            ("Retained", odd, raw),
            ("Removed", y, remove(raw, onsite)),
        ):
            cosine, scale, ratio, score = metrics(target, pred)
            stats = np.array([cosine, scale, ratio, 1 - score])
            records.append((1, row(channel, mode, numbers(stats))))

    scores, rank = assignment_scores(y, probes, onsite, weights)
    records.append((2, row(numbers(scores), f"{rank} / 720")))

    # Section 3.3 compares C+ with the atomic shift after the same removal.
    atomic = remove(response("atomicMo"), onsite)
    even = remove((plus + minus) / 2, onsite)
    cosine, _, ratio, _ = metrics(atomic, remove(plus, onsite))
    stats = np.array([
        cosine, ratio, *w_comparison(sites, forces), np.linalg.norm(y), np.linalg.norm(even)
    ])
    records.append((3, row(numbers(stats))))

    # The total-force comparison in Table S6.4 retains the Hubbard term and the on-site component.
    delta = vector("u34_W800")[0] - base[0]
    native = np.stack([response(n, keep_hubbard=True) for n in names])
    mean = np.repeat(substitution.mean(axis=1), 6)
    for kind, w in (("Bond-specific", substitution.ravel()), ("Mean", mean)):
        stats = metrics(delta, w @ native)[[0, 2, 3]]
        records.append((4, row(kind, numbers(stats))))

    avg, single, paired, below = control_scores(
        y, probes, onsite, weights, np.array_equal(sites, O)
    )
    records.append((5, row(numbers(avg), str(single), str(paired), str(below))))
    return records


def main() -> None:
    text = (ROOT / "S4-replay.md").read_text(encoding="utf-8")
    records = rows(text, "weights")
    names = [row[0] for row in records]
    if names != [f"{ch}{i + 1}" for ch in "ps" for i in O]:
        raise ValueError("Unexpected bond labels or order")
    a, b = np.array([row[1:] for row in records], float).T
    forces = read_forces(text)
    with (ROOT / "W800-local.csv").open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream)
        next(reader)
        for name, site, *values in reader:
            key = (name, int(site))
            if key in forces:
                raise ValueError(f"Duplicate force entry {key}")
            forces[key] = np.array(values, float).reshape(3, 3) * CONV
    tables = (ROOT / "S6-reconstruction.md").read_text(encoding="utf-8")
    output = []
    for label, sites in GROUPS:
        output.extend(group_rows(label, sites, forces, names,
                                 a.reshape(2, 6), b.reshape(2, 6)))
    for n in range(1, 6):
        section = tables.split(f"**Table S6.{n}.**", 1)[1].split("\n\n")[1]
        actual = section.splitlines()[2:]
        expected = [line for number, line in output if number == n]
        if actual != expected:
            raise ValueError(f"Check Table S6.{n} against {expected}")
        print(f"Table S6.{n}", *expected, sep="\n")
    print("PASS: Tables S6.1 to S6.5, including all 720 paired assignments")


if __name__ == "__main__":
    main()
