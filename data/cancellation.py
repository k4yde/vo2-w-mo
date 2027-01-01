"""Reproduce the W800 cancellation analysis (SI S6.7). Use --plot for Fig. S6.1."""
from __future__ import annotations

import json
import sys

import numpy as np
from numpy.linalg import norm

from subspace import ALL_V, O, ROOT, V, Array, forces

# Table S4, in the response order used in weights.json.
PAIRS = [(2, 3), (14, 40), (88, 26), (27, 40), (87, 38), (88, 63)]
CASES = ["W", "Mo norms", "Mo directions", "Mo"]


def compare(sites: list[int], fields: dict[str, Array]) -> Array:
    """Return signed terms, norm ratio, cosine and errors for a V group."""
    plan = json.loads((ROOT / "weights.json").read_text(encoding="utf8"))
    if plan["labels"] != [f"O{i}{s}" for s in ("", "S") for i in O]:
        raise ValueError("Unexpected order of W probes")
    ids = np.array(sites) - 1
    w = np.array(plan["W"]["weights"])
    # Reference-specific residual responses, before uniform-shift removal.
    mo = np.stack([(fields[k + str(i)] - fields["u34_Mo800"])[ids].ravel()
                   for k in "ps" for i in O])
    tungsten = np.stack([(fields["W_" + k] - fields["W_base"])[ids].ravel()
                         for k in plan["labels"]])
    q = (norm(mo, axis=1) / norm(tungsten, axis=1))[:, None]
    part = np.repeat([[v in pair for v in sites] for pair in PAIRS * 2], 3, axis=1)
    frac = (plan["W"]["dbar"] + 0.50) / (-1.65 + 0.50)
    axis = ((1 - frac) * fields["trialW"] + frac * fields["orthoW"]
            - fields["u34_W800"])[ids].ravel()
    proj = np.eye(axis.size) - np.outer(axis, axis) / (axis @ axis)
    raw = (fields["W_plus"] - fields["W_minus"])[ids].ravel() / 2
    y = proj @ raw

    def measure(x: Array) -> list[float]:
        # The nearest pair depends on the perturbed O. Split before projection.
        pred = w @ x
        p = proj @ pred
        near = proj @ (w @ (x * part))
        other = proj @ (w @ (x * ~part))
        np.testing.assert_allclose(near + other, p, atol=1e-12)
        a = (p @ y) / (y @ y)
        error = 100 * norm(p - y)**2 / (y @ y)
        par = 100 * (a - 1)**2
        perp = 100 * norm(p - a * y)**2 / (y @ y)
        np.testing.assert_allclose(error, par + perp, atol=1e-12)
        return [near @ y / (y @ y), other @ y / (y @ y), a,
                norm(p) / norm(y), p @ y / (norm(p) * norm(y)),
                100 * norm(pred - raw)**2 / (raw @ raw), error, par, perp]

    variants = [tungsten, tungsten * q, mo / q, mo]
    if sites == V:
        # Separate control: replace only the nearest-pair 2p entries.
        mask = part & (np.arange(12)[:, None] < 6)
        variants.append(np.where(mask, mo, tungsten))
    return np.array([measure(x) for x in variants])


def plot(rows: Array) -> None:
    """Display signed additions along the projected W target, in target units."""
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt

    mpl.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
    navy, orange, black = "#246583", "#b65325", "#17222a"
    fig, ax = plt.subplots(figsize=(7, 2.34))
    fig.subplots_adjust(left=.19, right=.90, bottom=.15, top=.85)
    ax.set(xlim=(-.04, 2.28), ylim=(-.45, 3.50))
    ax.set_yticks(range(3, -1, -1), ["W responses", "Mo norms only",
                                     "Mo directions only", "Mo responses"])
    ax.set_xticks([0, .5, 1, 1.5, 2])
    ax.tick_params(length=0, labelcolor=black)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color="#dbe2e4", lw=.6)
    ax.axvline(1, color=black, linestyle="--", lw=.8)
    ax.text(1, 3.57, "Target", ha="center", color=black)
    for j, (near, other, total) in enumerate(rows[:4, :3]):
        h = 3 - j
        ax.plot([near, near], [h - .15, h + .15], color="#97a8b1", lw=1)
        for start, stop, dy, val, color in [(0, near, .15, near, navy),
                                            (near, total, -.15, other, orange)]:
            ax.annotate("", xy=(stop, h + dy), xytext=(start, h + dy),
                        arrowprops=dict(arrowstyle="-|>", lw=1.7, color=color,
                                        shrinkA=0, shrinkB=0, mutation_scale=10))
            ax.text((start + stop) / 2, h + dy, f"{val:+.3f}".replace("-", "−"),
                    ha="center", va="center", color=color, fontsize=8,
                    bbox=dict(facecolor="white", edgecolor="none", pad=.7))
        ax.plot(total, h - .15, "o", color=black, markersize=3)
        ax.text(total - .045, h - .15, f"{total:.3f}", ha="right", va="center",
                color=black, weight="bold", fontsize=8)
    fig.savefig(ROOT / "cancellation.pdf")
    plt.close(fig)


def main() -> None:
    fields = forces()
    print("sites case near other sum norm_ratio cosine raw_pct projected_pct "
          "parallel_pct perpendicular_pct")
    for ids in (V, V[:-1], ALL_V):
        rows = compare(ids, fields)
        for name, row in zip(CASES + ["nearest_2p"], rows):
            print(len(ids), name.replace(" ", "_"), *(f"{v:.7f}" for v in row))
        if ids == V and "--plot" in sys.argv:
            plot(rows)


if __name__ == "__main__":
    main()
