# champCoeffsTable

Optimal interface coefficients for the CHAMP conjugate heat transfer scheme
(Meng et al. 2017), looked up from precomputed tables for the second-order (BDF2)
scheme (`champ_order2.h5`, the default) and the fourth-order (BDF4) scheme
(`champ_order4.h5`).

## Usage (MATLAB)

```matlab
[rL,rR] = get_r_opt( theta,beta,lambda );          % r in [0,1]
[pL,pR] = get_p_opt( theta,beta,lambda );          % Robin weights p = r/(1-r)

[rL,rR,kappa,A,info] = get_r_opt( theta,beta,lambda,method );
[rL,rR] = get_r_opt( theta,beta,lambda,'linear','champ_order4.h5' );   % fourth order
```

* `theta = K_L/K_R`, `beta = D_L/D_R`, `lambda = dt*D_L/h^2` (scalars or arrays of equal size)
* interface condition on each side: `(1-r)*N[T] + r*D[T]`; `r = 0` Neumann, `r = 1`
  Dirichlet; `p = r/(1-r)` (`p = Inf` is the Dirichlet limit)
* `method`: `'linear'` (default) or `'nearest'`
* optional outputs:
  * `kappa`, `A`: wavenumbers and complex amplification factors of the (up to 4) tracked
    peaks of |A(kappa)| of the chosen solution, largest |A| first (estimates from the
    nearest table node)
  * `info.Amax`: max|A| over all roots and wavenumbers (interpolated from the table nodes);
    `info.Astar`: the minimax value; `info.family`, `info.families`: which family of optima
    was chosen; `info.active`: peaks in the minimax active set; `info.method`: per query

Coefficients are always returned. Where a stable family exists they are stable
(`info.method` `'linear'` or `'nearest'`); where none does, the least-unstable coefficients
are returned (`'linearAny'` or `'nearestAny'`), and `info.Amax` > 1 indicates the expected
instability, so that the user can decide whether to run with them.

The table covers `theta, beta` in `[1e-6, 1e6]`, `lambda` in `[1, 1e8]`. Outside that
range the values of the nearest table node (on the boundary of the table) are returned,
with `info.method = 'nearestExtrap'` and a warning. `NaN` is returned only for
non-positive or non-finite input (`info.method = 'invalid'`).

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

Where no family is stable at all surrounding table nodes (next to and beyond the stability
limit), the family present at all of them with the smallest interpolated max|A| is used
(`'linearAny'`); if there is none, the least-unstable family at the nearest node
(`'nearestAny'`, from the `bestAny` table). These coefficients may be unstable; `info.Amax`
says by how much. At the nodes with no stable family the max|A| of the least-unstable
family and of every family within 10% of it comes from the full root search, so the
indicator is a verified value at the nodes; between nodes it is interpolated.

Check at 2000 random query points (true max|A| over all roots and wavenumbers at the
returned r), order 2: coefficients at all 2000; the 1945 from a stable family are all
stable; for the 55 least-unstable results the true max|A| is within 5% of `info.Amax` at
82% of them (median ratio 1.006), more than 20% above it at 1, and at 2 the indicator is
below 1 while the true value is just above (cells at the edge of the stable region).
Order 4: coefficients at all 2000; of the 1650 stable-family results 1639 are stable (9 of
the other 11 lie in the overflow corner below, 2 are marginal at max|A| 1.007 and 1.009);
for the 350 least-unstable results the true max|A| is within 5% of `info.Amax` at 93%
(median ratio 1.004). At 15 of them, deep in the unstable region (large lambda, small
beta), the true value is more than 1.2 times the indicator (indicator 1.07 to 1.61, true
1.6 to 2.4): the indicator flags the instability but underestimates its size there.

## Known limitations

* Overflow corner, beta/lambda above about 10^4.8 (about 1.3% of the grid): the stability
  function overflows in double precision for the roots that matter, so max|A| there is not
  reliable in either direction (spurious unstable roots can appear and real ones could be
  missed). A scaled form of the stability function is needed to verify this corner.
* Between table nodes the interpolated `info.Amax` can be lower than the true value; a
  cell is reported stable only if a family is stable at all its corners, but next to the
  stability limit a `'linearAny'` result can have `info.Amax` slightly below 1 while the
  true max|A| is slightly above.

## How the table was built

* Families: `A` (interior minimax, three active peaks; theta >= 1) and its mirror `Ap`
  (theta <= 1); at theta = beta = 1 they are the two mirror-image solutions, and `A` is
  the one with r_L < r_R there (it gives the lower max|A| for theta > 1 at both orders); `NI` (r_L = 0, r_R free) and `IN` (r_L free, r_R = 0); `ID` (r_R = 1) and
  `DI` (r_L = 1); and the fixed corners `ND` (0,1), `DN` (1,0), `DD` (1,1). Neumann is
  never used on the side with the larger conductivity (no `NI`, `ND` for theta < 1; no
  `IN`, `DN` for theta > 1).
* Each free-r family is one continuation of the minimax conditions by pure Newton (exact
  Jacobian) over the 3-D grid, from a single seed. Changes of the active set inside a
  family (a peak joining or leaving, reaching kappa = 0) are made in place from the KKT
  conditions; a family ends where Newton fails or r reaches a bound.
* max|A| at every node: the peaks of |A(kappa)| are carried by Newton from node to node,
  with a full root search on every second node in each direction; in addition the full
  root search is done at every node where a family could be chosen (stable and within 10%
  of the best there), repeated until the choice no longer changes.
* Seeds: order 2 from the beta-slice tables; order 4 from a single base state per family
  (A/Ap: the minimax state at theta = beta = 1, lambda = 1e3 with three peaks at
  |A| = 0.9333; the others from a search over r at one node each). The fixed-r corner
  families at order 4 are computed over the whole grid the same way.
* `best`: the family chosen per node by continuity of r among the families within 10% of
  the smallest max|A|.

## Table

`champ_order2.h5`, `champ_order4.h5` (same layout): 0.25-decade grid in theta, beta, lambda. Per family (`/A`, `/Ap`, `/NI`,
`/IN`, `/ND`, `/DN`, `/ID`, `/DI`, `/DD`): `rL`, `rR`, `Atracked` (minimax value), `Amax`
(verified), `kappaMax`, `status` (1 stable, -1 unstable or invalid, 0 not available),
`peakKappa`, `peakAreal`, `peakAimag`, `peakActive`. Global: `best` (chosen family per
node, 0 where none is stable), `bestAny` (as `best`, but the least-unstable family where
none is stable), `lambdaStar` (largest lambda below which every node has a stable family) and
`lambdaStarNext` (largest lambda with a stable family), per theta, beta.
