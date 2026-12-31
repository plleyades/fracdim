"""Box-counting dimension of the percolation cluster at criticality.

Question: does the largest cluster on a square lattice have dimension 91/48
near p_c = 0.5927, and settle at 2 above it?

Box counting covers the lattice with boxes of side s and counts the boxes that
contain at least one site of the cluster. If N(s) ~ s**-D then D is the
dimension: 2 means the cluster fills area, less than 2 means it is sparse at
every scale.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage

P_C = 0.5927
D_THEORY = 91 / 48
FIG = Path(__file__).parent / "figures"


def largest_cluster(grid):
    labels, n = ndimage.label(grid)
    if n == 0:
        return None
    sizes = ndimage.sum(grid, labels, range(1, n + 1))
    return labels == (np.argmax(sizes) + 1)


def box_counts(cluster, sizes):
    L = cluster.shape[0]
    counts = []
    for s in sizes:
        nb = L // s
        blocks = cluster[:nb * s, :nb * s].reshape(nb, s, nb, s)
        counts.append(blocks.any(axis=(1, 3)).sum())
    return np.array(counts, dtype=float)


def dimension(cluster, sizes):
    counts = box_counts(cluster, sizes)
    s = np.asarray(sizes, dtype=float)
    ok = counts > 0
    return float(-np.polyfit(np.log(s[ok]), np.log(counts[ok]), 1)[0])


def local_slopes(cluster, sizes):
    """Slope between neighbouring box sizes. The plateau is where D lives."""
    counts = box_counts(cluster, sizes)
    s = np.asarray(sizes, dtype=float)
    ok = counts > 0
    return -np.diff(np.log(counts[ok])) / np.diff(np.log(s[ok]))


def dimension_trials(p, L, sizes, trials, rng):
    """Mean and standard deviation of D over independent lattices."""
    vals = []
    for _ in range(trials):
        cluster = largest_cluster(rng.random((L, L)) < p)
        if cluster is None:
            continue
        vals.append(dimension(cluster, sizes))
    if not vals:
        return float("nan"), float("nan"), 0
    return float(np.mean(vals)), float(np.std(vals)), len(vals)


def scaling(trials, rng):
    """Does D at p_c converge to 91/48 as the lattice grows?

    Each lattice size uses a plateau scaled with it: a box has to be small
    against the lattice and large against the site spacing, so the window
    moves with L rather than staying fixed.
    """
    plan = [
        (256, [8, 16, 32]),
        (512, [8, 16, 32, 64]),
        (1024, [16, 32, 64, 128]),
    ]
    rows = []
    for L, plateau in plan:
        mean, std, n = dimension_trials(P_C, L, plateau, trials, rng)
        se = std / np.sqrt(n) if n else float("nan")
        rows.append((L, plateau, mean, se))
        print(f"L = {L:5d}   plateau {plateau}   D = {mean:.4f}   se = {se:.4f}   (n = {n})")
    return rows


def plot_plateau(sizes, slopes, path):
    """Local slope against box size, with the theoretical value as a guide."""
    mid = (np.asarray(sizes[:-1]) + np.asarray(sizes[1:])) / 2
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.semilogx(mid, slopes, "o-")
    ax.axhline(D_THEORY, color="k", ls="--", lw=1, label=f"theory 91/48 = {D_THEORY:.3f}")
    ax.set_xlabel("box size s")
    ax.set_ylabel("local slope")
    ax.set_title("where the estimate is flat")
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_scaling(rows, path):
    """D at p_c against lattice size, with standard errors."""
    Ls = [r[0] for r in rows]
    Ds = [r[2] for r in rows]
    es = [r[3] for r in rows]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar(Ls, Ds, yerr=es, fmt="o-", capsize=4)
    ax.axhline(D_THEORY, color="k", ls="--", lw=1, label=f"theory 91/48 = {D_THEORY:.3f}")
    ax.set_xscale("log", base=2)
    ax.set_xticks(Ls)
    ax.set_xticklabels([str(L) for L in Ls])
    ax.set_xlabel("lattice size L")
    ax.set_ylabel("D at p_c")
    ax.set_title("still climbing at L = 1024")
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    L = 512
    plateau = [8, 16, 32, 64]
    trials = 5
    rng = np.random.default_rng(0)

    # 1. Where is the plateau? Local slope on one lattice at p_c.
    cluster = largest_cluster(rng.random((L, L)) < P_C)
    sizes = [2, 4, 8, 16, 32, 64, 128]
    slopes = local_slopes(cluster, sizes)
    print("local slope at p_c, by box size:")
    for lo, hi, d in zip(sizes[:-1], sizes[1:], slopes):
        print(f"  {lo:3d} -> {hi:3d}   D = {d:.3f}")

    # 2. D(p) with error bars, finer near the threshold.
    ps = [0.50, 0.55, 0.56, 0.57, 0.58, 0.59, P_C, 0.60, 0.61, 0.62, 0.68, 0.75]
    print(f"\ntheory at p_c: {D_THEORY:.3f}   ({trials} lattices per point)")
    for p in ps:
        mean, std, n = dimension_trials(p, L, plateau, trials, rng)
        print(f"p = {p:.4f}   D = {mean:.3f} +- {std:.3f}   (n = {n})")

    # 3. Does D at p_c converge to the theoretical value as L grows?
    print(f"\nfinite-size scaling at p_c, theory {D_THEORY:.3f}:")
    rows = scaling(25, rng)

    # 4. Figures for the README.
    FIG.mkdir(exist_ok=True)
    plot_plateau(sizes, slopes, FIG / "plateau.png")
    plot_scaling(rows, FIG / "scaling.png")
    print(f"\nwrote {FIG / 'plateau.png'} and {FIG / 'scaling.png'}")


if __name__ == "__main__":
    main()
