"""Box-counting dimension of the percolation cluster at criticality.

Question: does the largest cluster on a square lattice have dimension 91/48
near p_c = 0.5927, and settle at 2 above it?
"""
import numpy as np
from scipy import ndimage

P_C = 0.5927
D_THEORY = 91 / 48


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


def main():
    L = 512
    plateau = [8, 16, 32, 64]
    rng = np.random.default_rng(0)

    print(f"theory at p_c: {D_THEORY:.3f}")
    for p in [0.50, 0.55, P_C, 0.62, 0.68, 0.75]:
        grid = rng.random((L, L)) < p
        cluster = largest_cluster(grid)
        d = dimension(cluster, plateau)
        print(f"p = {p:.4f}   mass = {int(cluster.sum()):7d}   D = {d:.3f}")


if __name__ == "__main__":
    main()