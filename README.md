# champCoeffsTable

Optimal interface coefficients for the CHAMP conjugate heat transfer scheme
(Meng et al. 2017), looked up from a precomputed table. Currently: the
second-order (BDF2) scheme.

## Usage (MATLAB)

```matlab
[rL,rR] = get_r_opt( theta,beta,lambda );          % r in [0,1]
[pL,pR] = get_p_opt( theta,beta,lambda );          % Robin weights p = r/(1-r)

[rL,rR,kappa,A,info] = get_r_opt( theta,beta,lambda,method );
```

* `theta = K_L/K_R`, `beta = D_L/D_R`, `lambda = dt*D_L/h^2` (scalars or arrays of equal size)
* interface condition on each side: `(1-r)*N[T] + r*D[T]`; `r = 0` Neumann, `r = 1`
  Dirichlet; `p = r/(1-r)` (`p = Inf` is the Dirichlet limit)
* `method`: `'linear'` (default) or `'nearest'`
* optional outputs:
  * `kappa`, `A`: wavenumbers and complex amplification factors of the (up to 4) tracked
    peaks of |A(kappa)| of the chosen solution, largest |A| first (estimates from the
    nearest table node)
  * `info.Amax`: verified max|A| over all roots and wavenumbers; `info.Astar`: the minimax
    value; `info.family`, `info.families`: which family of optima was chosen;
    `info.active`: peaks in the minimax active set; `info.method`: per query

The table covers `theta, beta` in `[1e-6, 1e6]`, `lambda` in `[1, 1e8]`. Outside that
range the values of the nearest table node (on the boundary of the table) are returned,
with `info.method = 'nearestExtrap'` and a warning. `NaN` is returned where no stable
coefficients exist at the table node (max|A| > 1 for every family; `info.method = 'none'`)
and for non-positive or non-finite input.

## Usage (C)

`c/champ_table.h`, `c/champ_table.c`: the same lookup in C (needs the HDF5 C library, 1.8 or
later). Build the example with `cd c; make HDF5=<hdf5 prefix>` (e.g. `/opt/homebrew/opt/hdf5`).

```c
#include "champ_table.h"

champ_table *T = champ_table_open( "champ_order2.h5" );
champ_result r;
double pL, pR;
champ_get_r_opt( T,theta,beta,lambda,CHAMP_LINEAR,&r );        /* r.rL, r.rR */
champ_get_p_opt( T,theta,beta,lambda,CHAMP_LINEAR,&pL,&pR,&r ); /* Robin weights */
/* r.kappa[], r.A_re[], r.A_im[], r.active[]: tracked peaks; r.Amax, r.Astar,
   r.familyName, champ_method_name(r.method) */
champ_table_close( T );
```

`c/champ_example theta beta lambda [linear|nearest]` prints the result for one query. The C
and MATLAB routines give the same values (to rounding).

## How the lookup works

The table holds nine families of coefficients (region types), each defined by its pattern
of r: free in (0,1), 0 (Neumann) or 1 (Dirichlet) on each side. Each family is interpolated
on its own (trilinear in log10 of theta, beta, lambda; r in the measure log(r+0.01)); a
family is used only where it is stable at all surrounding table nodes. Among those, the
family labelled at the nearest node is used; otherwise the stability-first rule: the
smallest verified max|A|, with families within 1% (or 0.005) of it tied and decided by the
smaller minimax value. Interpolated coefficients are not themselves verified; with
`'nearest'` every returned value has been verified at the table node.

Where no family is stable at all surrounding table nodes, `NaN` is returned
(`info.method = 'none'`): no stable coefficients are available there. This happens next to
the stability limit, which lies at large lambda (above about 1e6) and moves to smaller
lambda as beta decreases.

Check at 2000 random query points (true max|A| over all roots and wavenumbers at the
returned r): coefficients returned at 1969, of which 1967 (99.9%) are stable; `NaN` at 31,
all next to the stability limit (lambda > 1e6, beta < 1, apart from one point).

## How the table was built

* Families: `A` (interior minimax, three active peaks; theta >= 1) and its mirror `Ap`
  (theta <= 1); `NI` (r_L = 0, r_R free) and `IN` (r_L free, r_R = 0); `ID` (r_R = 1) and
  `DI` (r_L = 1); and the fixed corners `ND` (0,1), `DN` (1,0), `DD` (1,1). Neumann is
  never used on the side with the larger conductivity (no `NI`, `ND` for theta < 1; no
  `IN`, `DN` for theta > 1).
* Each free-r family is one continuation of the minimax conditions by pure Newton (exact
  Jacobian) over the 3-D grid, from a single seed. Changes of the active set inside a
  family (a peak joining or leaving, reaching kappa = 0) are made in place from the KKT
  conditions; a family ends where Newton fails or r reaches a bound.
* max|A| at every node: the peaks of |A(kappa)| are carried by Newton from node to node,
  with a full root search on every second node in each direction (and around any node
  where it found a peak that had been missed).
* `best`: the family chosen per node by continuity of r among the families within 10% of
  the smallest max|A|.

## Table

`champ_order2.h5`: 0.25-decade grid in theta, beta, lambda. Per family (`/A`, `/Ap`, `/NI`,
`/IN`, `/ND`, `/DN`, `/ID`, `/DI`, `/DD`): `rL`, `rR`, `Atracked` (minimax value), `Amax`
(verified), `kappaMax`, `status` (1 stable, -1 unstable or invalid, 0 not available),
`peakKappa`, `peakAreal`, `peakAimag`, `peakActive`. Global: `best` (chosen family per
node), `lambdaStar` (largest lambda below which every node has a stable family) and
`lambdaStarNext` (largest lambda with a stable family), per theta, beta.
