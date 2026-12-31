# Box-counting dimension of the percolation cluster

## Question

On a square lattice, each site is occupied with probability `p`. Take the largest
connected cluster and measure its box-counting dimension `D`. At the percolation
threshold `p_c = 0.5927` the cluster is a fractal and theory gives
`D = 91/48 = 1.896`. Does a box-counting estimate actually recover that number,
and does it settle at `D = 2` above the threshold?

## Answer

Not on the lattice sizes tried here, and the shortfall is systematic.

| Lattice | Box sizes used | D | std. error | realisations |
|---|---|---|---|---|
| 256 | 8, 16, 32 | 1.786 | 0.010 | 25 |
| 512 | 8, 16, 32, 64 | 1.811 | 0.010 | 25 |
| 1024 | 16, 32, 64, 128 | 1.842 | 0.008 | 25 |

`D` rises with the lattice and moves towards `1.896`: the gap goes
0.110 -> 0.085 -> 0.054. It has not converged at `L = 1024`, and no extrapolation
is attempted here, so the honest statement is "finite-size limited, still 3%
short at 1024", not "box counting is wrong".

Above the threshold the estimate does what it should: it reaches `2.000` by
`p = 0.62` and stays there, because the cluster becomes compact.

## Method

1. Site percolation on an `L x L` lattice at probability `p`.
2. Keep the largest connected component.
3. Cover it with boxes of side `s`, count boxes containing at least one site.
4. Fit `log N(s)` against `log s`; the negative slope is `D`.

The fit window matters more than anything else. Slopes between neighbouring box
sizes on one `512^2` lattice at `p_c`:

```
 2 ->   4   D = 1.743
 4 ->   8   D = 1.838
 8 ->  16   D = 1.837
16 ->  32   D = 1.849
32 ->  64   D = 1.826
64 -> 128   D = 1.759
```

The plateau is roughly 1.83-1.85 between 4 and 64, and it collapses at both ends:
small boxes see individual sites, boxes comparable to the cluster see one box.
The window `8-64` was chosen from this curve, not guessed.

## Known limits

- **Few realisations in the sweep.** The `D(p)` sweep uses 5 lattices per point.
  At that count the noise is larger than the effect being looked for: an earlier
  run of the same code produced 1.80, 1.81, 1.87, 1.83 across lattice sizes and
  read as "no trend". Only at 25 realisations does the trend appear. 5 is a demo,
  not a measurement.
- **Box counting is not the correlation dimension.** `91/48` is the fractal
  dimension of the critical cluster in the sense of the correlation dimension.
  Box counting is a different estimator and is not required to agree with it at
  finite size.
- **Three lattice sizes.** Enough to see a trend, not enough to extrapolate.
- **No correction-to-scaling fit.** A real analysis would fit
  `D(L) = D_inf + a * L^-omega` and report `D_inf`. Not done here.
- **Single run per configuration.** Standard errors are within-run only; they do
  not include variation between random seeds.
- **2D site percolation on a square lattice only.** Nothing here transfers to
  bond percolation, other lattices or 3D without redoing it.

## Reproduce

```
python examples/percolation.py
```

Requires `numpy` and `scipy`. Runs in about 1.5 seconds.

## Reference

Stauffer & Aharony, *Introduction to Percolation Theory*, for `p_c = 0.5927` on
the square lattice and `D = 91/48` at criticality.