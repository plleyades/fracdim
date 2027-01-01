# Box-counting dimension of the percolation cluster

## Question

On a square lattice, each site is occupied with probability p. Take the largest
connected cluster and measure its box-counting dimension D. At the percolation
threshold p_c = 0.5927 the cluster is a fractal and theory gives
D = 91/48 = 1.896. Does a box-counting estimate actually recover that number,
and does it settle at D = 2 above the threshold?

The same lattices are then measured with a second estimator, the correlation
dimension D2, which is what 91/48 actually refers to.

## Answer

Not on the lattice sizes tried here, and the shortfall is systematic.

| Lattice | Box sizes used | D | std. error | realisations |
|---|---|---|---|---|
| 256 | 8, 16, 32 | 1.812 | 0.010 | 25 |
| 512 | 8, 16, 32, 64 | 1.824 | 0.013 | 25 |
| 1024 | 16, 32, 64, 128 | 1.830 | 0.008 | 25 |
| 2048 | 16, 32, 64, 128 | 1.852 | 0.006 | 25 |

D rises with the lattice and moves towards 1.896: the gap goes
0.084 -> 0.072 -> 0.066 -> 0.044. It has not converged at L = 2048, and no
extrapolation is attempted here, so the honest statement is "finite-size
limited, still 2% short at 2048", not "box counting is wrong".

![finite-size scaling](figures/scaling.png)

The correlation dimension is the same story, and it shows what the shortfall
actually is. Fitted on L = 512 the answer depends on the window far more than on
the cluster, 25 lattices per window:

| window r | D_corr | std. error |
|---|---|---|
| 2-16 | 1.998 | 0.029 |
| 4-16 | 1.926 | 0.024 |
| 8-32 | 1.888 | 0.009 |
| 16-64 | 1.844 | 0.008 |
| 8-64 | 1.841 | 0.010 |

Statistical error is a few thousandths and the answer moves by 0.15, because at
that size there is no plateau to fit over. Go to L = 2048 and the plateau
appears: the local slope is 1.924, 1.915 and 1.885 over r = 8-16, 16-32 and
32-64, flat within its errors and sitting on 1.896.

![local slope against r, two lattice sizes](figures/slopes.png)

So the shortfall is a finite-size effect, not a broken estimator, and it is slow
enough that L = 512 cannot see it. An earlier version of this example read the
correlation dimension at L = 512 as agreeing with theory while box counting fell
short; that was an artefact of fitting over r = 8..32, the one window that
happens to land on 1.89.

![correlation dimension against the fit window](figures/windows.png)

Above the threshold the estimate does what it should: it reaches 2.000 by
p = 0.68 and is already at 1.988 +- 0.005 at p = 0.62, because the cluster
becomes compact.

## Method

1. Site percolation on an L x L lattice at probability p.
2. Keep the largest connected component.
3. Cover it with boxes of side s, count boxes containing at least one site.
4. Fit log N(s) against log s; the negative slope is D.
5. Correlation dimension: draw random site pairs, let C(r) be the fraction
   closer than r, and fit log C(r) against log r over a window where the local
   slope is flat.

The fit window matters more than anything else. Slopes between neighbouring box
sizes on one 512^2 lattice at p_c:

2 -> 4 D = 1.743
4 -> 8 D = 1.838
8 -> 16 D = 1.837
16 -> 32 D = 1.849
32 -> 64 D = 1.826
64 -> 128 D = 1.759

The plateau is roughly 1.83-1.85 between 4 and 64, and it collapses at both ends:
small boxes see individual sites, boxes comparable to the cluster see one box.
The window 8-64 was chosen from this curve, not guessed.

![local slope against box size](figures/plateau.png)

The correlation dimension needs the same treatment, and at L = 512 it has no
plateau at all. Local slopes of log C(r), 20 lattices:

| r | L = 512 | L = 2048 |
|---|---|---|
| 2-4 | 2.435 +/- 0.120 | |
| 4-8 | 2.028 +/- 0.041 | 2.014 +/- 0.102 |
| 8-16 | 1.916 +/- 0.019 | 1.924 +/- 0.038 |
| 16-32 | 1.863 +/- 0.012 | 1.915 +/- 0.023 |
| 32-64 | 1.802 +/- 0.010 | 1.885 +/- 0.012 |
| 64-128 | | 1.855 +/- 0.008 |

At L = 512 the curve falls from 2.4 to 1.80 and never flattens: at small r the
lattice is discrete, at large r the pair count heads for saturation. At L = 2048
the middle of the curve stops moving and settles near 1.90.

## Known limits

- **Few realisations in the sweep.** The D(p) sweep uses 5 lattices per point.
At that count the noise is larger than the effect being looked for: an earlier
run of the same code produced 1.80, 1.81, 1.87, 1.83 across lattice sizes and
read as "no trend". Only at 25 realisations does the trend appear. 5 is a demo,
not a measurement.
- **The fit window sets the correlation dimension at small L.** At L = 512 the
same lattices give anything from 2.00 to 1.84 depending on the window. A single
quoted number at that size would be meaningless, and any claim based on one
window has to be checked against the local-slope curve first.
- **No extrapolation.** Four lattice sizes show a trend towards 1.896; they do
not give the limit. A real analysis would fit D(L) = D_inf + a * L^-omega and
report D_inf, which is not done here.
- **Single run per configuration.** Standard errors are within-run only; they do
not include variation between random seeds. Each section uses its own fixed seed
so the printed numbers are reproducible.
- **2D site percolation on a square lattice only.** Nothing here transfers to
bond percolation, other lattices or 3D without redoing it.

## Reproduce

python examples/percolation/percolation.py

Requires numpy, scipy and matplotlib. Runs in about 10 seconds and writes four
figures into examples/percolation/figures/: the local-slope plateau, the
finite-size scaling, the slope curves for two lattice sizes, and the window
sweep.

## Reference

Stauffer & Aharony, *Introduction to Percolation Theory*, for p_c = 0.5927 on
the square lattice and D = 91/48 at criticality.
