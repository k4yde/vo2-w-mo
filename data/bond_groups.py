"""Recompute the distance-group controls in Section S6.8 from stored forces."""
from __future__ import annotations

import argparse
import json
from itertools import permutations
from pathlib import Path

import numpy as np

from subspace import ALL_V, O, ROOT, V, Array, forces

# Table S4 in order of increasing distance from the substituted site.
SITES = (9, 68, 29, 22, 35, 42)
GROUPS = {"6 O": O, "9 V": V[:-1], "10 V": V, "31 V": ALL_V}
ORDERS = np.array(list(permutations(range(6))))
# The shortest bond stays fixed. The next two and last three permute separately.
KEEP = (ORDERS[:, 0] == 0) & (ORDERS[:, 1:3] < 3).all(axis=1)
FIXED = ORDERS[:, 0] == 0
BINS = ((6,), (3, 3), (1, 5), (1, 2, 3), (1, 1, 1, 1, 1, 1))
Results = dict[tuple[str, str], tuple[Array, Array]]


def average(weights: Array, sizes: tuple[int, ...]) -> Array:
    """Average within distance groups, independently for 2p and 2s."""
    blocks = np.split(weights, np.cumsum(sizes)[:-1])
    return np.vstack([np.tile(block.mean(axis=0), (len(block), 1))
                      for block in blocks])


def evaluate() -> Results:
    """Return 720 permutation errors and five averaging controls as fractions."""
    data = forces()
    plan = json.loads((ROOT / "weights.json").read_text(encoding="utf8"))
    if plan["labels"] != [f"O{i}{s}" for s in ("", "S") for i in O]:
        raise ValueError("Unexpected order in weights.json")
    if KEEP.sum() != 12 or FIXED.sum() != 120 or len(ORDERS) != 720:
        raise ValueError("Unexpected assignment counts")
    result = {}
    for cell, lo, hi in (("Mo", 0.50, 1.90), ("W", -0.50, -1.65)):
        # Each row is one bond. Its two orbital weights always travel together.
        w = np.array(plan[cell]["weights"]).reshape(2, 6).T
        w = w[[O.index(i) for i in SITES]]
        candidates = np.vstack([w[ORDERS], [average(w, b) for b in BINS]])
        ref = data["u34_" + cell + "800"]
        frac = (plan[cell]["dbar"] - lo) / (hi - lo)
        axis = (1 - frac) * (data["trial" + cell] - ref)
        axis += frac * (data["ortho" + cell] - ref)
        prefix = "W_" if cell == "W" else ""
        odd = (data[prefix + "plus"] - data[prefix + "minus"]) / 2
        # W probes have a separate matched reference in W-residual.csv.
        if cell == "W":
            names = [f"W_O{i}{s}" for i in SITES for s in ("", "S")]
            ref = data["W_base"]
        else:
            names = [f"{s}{i}" for i in SITES for s in ("p", "s")]
        probes = np.stack([data[name] - ref for name in names])
        for group, atoms in GROUPS.items():
            ids = np.array(atoms) - 1
            u = axis[ids].ravel()
            proj = np.eye(u.size) - np.outer(u, u) / (u @ u)
            target = proj @ odd[ids].ravel()
            # Project the same twelve force responses for every assignment.
            x = probes[:, ids].reshape(12, -1) @ proj
            pred = candidates.reshape(-1, 12) @ x
            err = np.sum((pred - target) ** 2, axis=1) / (target @ target)
            np.testing.assert_allclose(err[0], err[-1], atol=1e-12, rtol=0)
            if not np.isfinite(err).all():
                raise ValueError("Undefined score")
            result[cell, group] = err[:720], err[720:]
    return result


def plot(results: Results, path: Path) -> None:
    """Show the two rank boundaries on the ten V sites in Fig. S6.2."""
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt

    ink, blue, orange, grey = "#17222a", "#196082", "#ae461a", "#526673"
    mpl.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "text.color": ink})
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.55))
    fig.subplots_adjust(left=.083, bottom=.185, right=.977, top=.755, wspace=.22)
    for ax, cell, letter in zip(axes, ("Mo", "W"), "ab"):
        e = results[cell, "10 V"][0]
        idx = np.argsort(e)[:150]
        x = np.arange(1, 151)
        y = 100 * e[idx]
        ax.set_title(f"({letter})  {cell}800", loc="left", fontsize=10, weight="bold")
        ax.set_xlim(-2, 153)
        ax.set_xticks([1, 30, 60, 90, 120, 150])
        ax.set_xlabel("Rank by increasing error", labelpad=2)
        ax.grid(axis="y", color="#dbe2e4", lw=.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#adbbc1")
        ax.tick_params(labelsize=8, length=2, colors=grey)
        for mask, color, marker, label in [
            (~FIXED, grey, "x", "Shortest reassigned"),
            (FIXED & ~KEEP, orange, "^", "Shortest fixed, other groups mixed"),
            (KEEP, blue, "o", "All three groups preserved"),
        ]:
            sel = mask[idx]
            ax.plot(x[sel], y[sel], marker, ms=3.2, mew=.73, color=color,
                    linestyle="none", label=label)
        if cell == "Mo":
            ax.set_ylabel("Relative squared error (%)")
            ax.set_ylim(1.2, 19.4)
            ax.set_yticks([2, 6, 10, 14, 18])
            labels = [(12, 31, 3.2), (13, 9, 13.0)]
        else:
            ax.set_ylim(12.4, 24.6)
            ax.set_yticks([13, 15, 17, 19, 21, 23])
            labels = [(120, 83, 16.1), (121, 51, 22.8)]
        for rank, tx, ty in labels:
            ax.annotate(f"{rank}   {y[rank-1]:.2f}%", (rank, y[rank-1]),
                        xytext=(tx, ty), fontsize=8, va="center",
                        arrowprops={"arrowstyle": "-", "color": grey,
                                    "lw": .7, "shrinkB": 3})
    handles, names = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], names[::-1], loc="upper center", frameon=False,
               fontsize=8, markerscale=1.45, ncol=3, handlelength=1,
               handletextpad=.35, columnspacing=1.2)
    fig.savefig(path)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, help="Optional path to Fig. S6.2 (PDF)")
    args = parser.parse_args()
    results = evaluate()
    print("Relative squared errors (%)")
    print("Cell Sites All 3+3 1+5 1+2+3 Individual Rank Kept/12 Fixed/120")
    table = []
    for (cell, group), (e, means) in results.items():
        rank = 1 + np.count_nonzero(e < e[0] - 1e-12)
        idx = np.argsort(e)
        for n in (12, 120):
            if e[idx[n]] - e[idx[n - 1]] <= 1e-12:
                raise ValueError("Ambiguous assignment rank at boundary")
        counts = [rank, KEEP[idx[:12]].sum(), FIXED[idx[:120]].sum()]
        print(cell, group, *(f"{v * 100:.5f}" for v in means), *counts)
        row = [cell + "800", group, *(f"{v * 100:.2f}" for v in means),
               *map(str, counts)]
        table.append("| " + " | ".join(row) + " |")
        if group == "10 V":
            print("  Errors at ranks 12, 13, 120 and 121 (%):",
                  *(f"{v * 100:.5f}" for v in e[idx[[11, 12, 119, 120]]]))
    text = (ROOT / "S6-reconstruction.md").read_text(encoding="utf8")
    stored = text.split("**Table S6.8.**", 1)[1].split("\n\n")[1]
    if table != stored.splitlines()[2:]:
        raise ValueError("Table S6.8 differs from the stored forces")
    print("PASS: Table S6.8")
    if args.plot:
        plot(results, args.plot)


if __name__ == "__main__":
    main()
