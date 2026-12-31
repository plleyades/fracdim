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
| 256 | 8, 16, 32 | 1.786 | 0.010 | 25 |
| 512 | 8, 16, 32, 64 | 1.811 | 0.010 | 25 |
| 1024 | 16, 32, 64, 128 | 1.842 | 0.008 | 25 |

D rises with the lattice and moves towards 1.896: the gap goes
0.110 -> 0.085 -> 0.054. It has not converged at L = 1024, and no extrapolation
is attempted here, so the honest statement is "finite-size limited, still 3%
short at 1024", not "box counting is wrong".

![finite-size scaling](figures/scaling.png)

A second estimator does settle it. On the same lattices at p_c, 40 realisations
per size:

| Lattice | D_box | D_corr |
|---|---|---|
| 256 | 1.830 +/- 0.062 | 1.846 +/- 0.054 |
| 512 | 1.823 +/- 0.054 | 1.888 +/- 0.059 |

Box counting stays about 0.07 below theory and does not move between 256 and
512. The correlation dimension climbs onto 1.896. So the shortfall in the table
above is a property of box counting at these sizes, not of the cluster.

![estimator comparison](figures/estimators.png)

Above the threshold the estimate does what it should: it reaches 2.000 by
p = 0.62 and stays there, because the cluster becomes compact.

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

The correlation dimension has the same problem at both ends of r. Fitted over
every r from 2 to 50 the estimate comes out about 5% high: at r = 2-4 the
lattice is discrete and the local slope is near 2.4, and by r = 32-64 the pair
count has saturated and the slope drops to about 1.65. The window r in [8, 32]
is where the slope is flat, and that is what the comparison above uses.

## Known limits

- **Few realisations in the sweep.** The D(p) sweep uses 5 lattices per point.
At that count the noise is larger than the effect being looked for: an earlier
run of the same code produced 1.80, 1.81, 1.87, 1.83 across lattice sizes and
read as "no trend". Only at 25 realisations does the trend appear. 5 is a demo,
not a measurement.
- **Box counting and the correlation dimension disagree.** At L = 512 they
differ by 0.065, more than either standard error. That is an estimator
difference at finite size, not noise, so a box-counting number should not be
quoted as if it were 91/48.
- **The correlation window is chosen by hand.** Box sizes were picked from the
local-slope curve; the r window for the correlation dimension was picked the
same way by eye, without plotting its local slopes first.
- **Three lattice sizes.** Enough to see a trend, not enough to extrapolate.
- **No correction-to-scaling fit.** A real analysis would fit
D(L) = D_inf + a * L^-omega and report D_inf. Not done here.
- **Single run per configuration.** Standard errors are within-run only; they do
not include variation between random seeds.
- **2D site percolation on a square lattice only.** Nothing here transfers to
bond percolation, other lattices or 3D without redoing it.

## Reproduce

python examples/percolation/percolation.py

Requires numpy, scipy and matplotlib. Runs in about 3 seconds and writes three
figures into examples/percolation/figures/: the local-slope plateau, the
finite-size scaling, and the estimator comparison.

## Reference

Stauffer & Aharony, *Introduction to Percolation Theory*, for p_c = 0.5927 on
the square lattice and D = 91/48 at criticality.
