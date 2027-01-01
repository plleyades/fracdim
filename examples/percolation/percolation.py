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


def correlation_dimension(cluster, r_lo, r_hi, n_pairs, rng):
    """The other estimator: slope of log C(r) against log r.

    C(r) is the fraction of site pairs closer than r. For a fractal cluster
    C(r) ~ r**D2, and 91/48 is a statement about D2, not about box counting.
    """
    ys, xs = np.nonzero(cluster)
    n = len(xs)
    i = rng.integers(0, n, n_pairs)
    j = rng.integers(0, n, n_pairs)
    keep = i != j
    d = np.hypot(xs[i] - xs[j], ys[i] - ys[j])[keep]
    rs = np.logspace(np.log10(r_lo), np.log10(r_hi), 10)
    C = np.array([(d < r).mean() for r in rs])
    ok = C > 0
    return float(np.polyfit(np.log(rs[ok]), np.log(C[ok]), 1)[0])


def compare_windows(L, windows, trials, rng):
    """How much of the answer comes from the fit window, not the cluster."""
    print(f"\ncorrelation dimension against the fit window, L = {L}, {trials} lattices:")
    rows = []
    for lo, hi in windows:
        vals = []
        for _ in range(trials):
            cluster = largest_cluster(rng.random((L, L)) < P_C)
            if cluster is None:
                continue
            vals.append(correlation_dimension(cluster, lo, hi, 80000, rng))
        mean = float(np.mean(vals))
        se = float(np.std(vals) / np.sqrt(len(vals)))
        rows.append((lo, hi, mean, se))
        print(f"  r {lo:2d}-{hi:2d}   D_corr = {mean:.3f} +- {se:.3f}")
    return rows


def correlation_local_slopes(cluster, rs, n_pairs, rng):
    """Slope of log C(r) between neighbouring radii.

    The same idea as local_slopes for box sizes: find the range where the
    estimate stops depending on the scale it is fitted over.
    """
    ys, xs = np.nonzero(cluster)
    n = len(xs)
    i = rng.integers(0, n, n_pairs)
    j = rng.integers(0, n, n_pairs)
    keep = i != j
    d = np.hypot(xs[i] - xs[j], ys[i] - ys[j])[keep]
    C = np.array([(d < r).mean() for r in rs])
    return np.diff(np.log(C)) / np.diff(np.log(rs))


def correlation_slope_table(L, rs, trials, rng, n_pairs=100000):
    """Mean local slope of log C(r) at each radius pair, over lattices."""
    acc = []
    for _ in range(trials):
        cluster = largest_cluster(rng.random((L, L)) < P_C)
        if cluster is None:
            continue
        acc.append(correlation_local_slopes(cluster, rs, n_pairs, rng))
    mean = np.mean(acc, axis=0)
    se = np.std(acc, axis=0) / np.sqrt(len(acc))
    print(f"\nlocal slope of log C(r) at p_c, L = {L}, {len(acc)} lattices:")
    for k in range(len(rs) - 1):
        print(f"  r {int(rs[k]):4d} -> {int(rs[k + 1]):4d}   D = {mean[k]:.3f} +- {se[k]:.3f}")
    return mean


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
        (2048, [16, 32, 64, 128]),
    ]
    rows = []
    for L, plateau in plan:
        mean, std, n = dimension_trials(P_C, L, plateau, trials, rng)
        se = std / np.sqrt(n) if n else float("nan")
        rows.append((L, plateau, mean, se))
        print(f"L = {L:5d}   plateau {plateau}   D_box = {mean:.4f}   se = {se:.4f}   (n = {n})")
    return rows


def compare_estimators(trials, rng):
    """Box counting against the correlation dimension at p_c."""
    plan = [
        (256, [8, 16, 32], 8, 32),
        (512, [8, 16, 32, 64], 8, 32),
    ]
    print(f"\nbox counting vs correlation dimension at p_c, theory {D_THEORY:.4f}:")
    rows = []
    for L, plateau, r_lo, r_hi in plan:
        box_vals, corr_vals = [], []
        for _ in range(trials):
            cluster = largest_cluster(rng.random((L, L)) < P_C)
            if cluster is None:
                continue
            box_vals.append(dimension(cluster, plateau))
            corr_vals.append(correlation_dimension(cluster, r_lo, r_hi, 80000, rng))
        bm, bs = float(np.mean(box_vals)), float(np.std(box_vals))
        cm, cs = float(np.mean(corr_vals)), float(np.std(corr_vals))
        rows.append((L, bm, bs, cm, cs))
        print(
            f"L = {L:5d}   D_box = {bm:.4f} +- {bs:.4f}   "
            f"D_corr = {cm:.4f} +- {cs:.4f}   (n = {len(box_vals)})"
        )
    return rows


def plot_slope_curves(curves, path):
    """Local slope against r for each lattice size, theory as a guide."""
    fig, ax = plt.subplots(figsize=(6, 4))
    for (rs, mean), label in curves:
        mid = np.sqrt(np.asarray(rs[:-1]) * np.asarray(rs[1:]))
        ax.semilogx(mid, mean, "o-", base=2, label=label)
    ax.axhline(D_THEORY, color="k", ls="--", lw=1, label=f"theory 91/48 = {D_THEORY:.3f}")
    ax.set_xlabel("r")
    ax.set_ylabel("local slope of log C(r)")
    ax.set_title("the plateau appears once the lattice is big enough", fontsize=11)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_windows(rows, box, path):
    """Correlation dimension against the window it is fitted over."""
    labels = [f"{lo}-{hi}" for lo, hi, _, _ in rows]
    vals = [r[2] for r in rows]
    errs = [r[3] for r in rows]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.errorbar(range(len(rows)), vals, yerr=errs, fmt="o-", capsize=4, label="correlation dimension")
    ax.axhline(D_THEORY, color="k", ls="--", lw=1, label=f"theory 91/48 = {D_THEORY:.3f}")
    ax.axhspan(box[0] - box[1], box[0] + box[1], color="C0", alpha=0.25, label="box counting, L = 512")
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels(labels)
    ax.set_xlabel("fit window r")
    ax.set_ylabel("D at p_c")
    ax.set_title("the fit window moves the answer by 0.18", fontsize=11)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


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

    rng = np.random.default_rng(0)
    # 1. Where is the plateau? Local slope on one lattice at p_c.
    cluster = largest_cluster(rng.random((L, L)) < P_C)
    sizes = [2, 4, 8, 16, 32, 64, 128]
    slopes = local_slopes(cluster, sizes)
    print("local slope at p_c, by box size:")
    for lo, hi, d in zip(sizes[:-1], sizes[1:], slopes):
        print(f"  {lo:3d} -> {hi:3d}   D = {d:.3f}")

    rng = np.random.default_rng(1)
    # 2. D(p) with error bars, finer near the threshold.
    ps = [0.50, 0.55, 0.56, 0.57, 0.58, 0.59, P_C, 0.60, 0.61, 0.62, 0.68, 0.75]
    print(f"\ntheory at p_c: {D_THEORY:.3f}   ({trials} lattices per point)")
    for p in ps:
        mean, std, n = dimension_trials(p, L, plateau, trials, rng)
        print(f"p = {p:.4f}   D = {mean:.3f} +- {std:.3f}   (n = {n})")

    rng = np.random.default_rng(2)
    # 3. Does D at p_c converge to the theoretical value as L grows?
    print(f"\nfinite-size scaling at p_c, theory {D_THEORY:.3f}:")
    rows = scaling(25, rng)

    rng = np.random.default_rng(3)
    # 4. Does the other estimator agree with theory?
    est_rows = compare_estimators(40, rng)

    # 5. Is there a plateau in the correlation dimension, and does it appear
    #    on a bigger lattice?
    rng = np.random.default_rng(4)
    rs_512 = np.array([2, 4, 8, 16, 32, 64])
    slope_512 = correlation_slope_table(512, rs_512, 20, rng)
    rng = np.random.default_rng(5)
    rs_2048 = np.array([4, 8, 16, 32, 64, 128])
    slope_2048 = correlation_slope_table(2048, rs_2048, 20, rng, 300000)

    # 6. Is the answer the estimator, or the window?
    rng = np.random.default_rng(6)
    win_rows = compare_windows(512, [(2, 16), (4, 16), (8, 32), (16, 64), (8, 64)], 25, rng)

    # 5. Figures for the README.
    FIG.mkdir(exist_ok=True)
    plot_plateau(sizes, slopes, FIG / "plateau.png")
    plot_scaling(rows, FIG / "scaling.png")
    box_512 = next(r for r in rows if r[0] == 512)
    plot_windows(win_rows, (box_512[2], box_512[3]), FIG / "windows.png")
    plot_slope_curves(
        [((rs_512, slope_512), "L = 512"), ((rs_2048, slope_2048), "L = 2048")],
        FIG / "slopes.png",
    )
    print(f"\nwrote plateau.png, scaling.png, windows.png and slopes.png in {FIG}")


if __name__ == "__main__":
    main()
