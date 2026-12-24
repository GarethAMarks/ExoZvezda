# BHBSRotating

Solves the constraints for a black hole and a rotating boson star, for use as initial
data in [BHBSBinary](../BHBSBinary). It takes the place of
[BHBSBowenYork](../BHBSBowenYork) and of the solver of
[BHBSRestFrame](../BHBSRestFrame), which rely on the star being conformally flat (at
least at rest) and on a spherical source of the momentum constraint. A rotating star
is neither.

## Method

The free data are those of the boosted star itself, in the frame of the binary. With
D_i and R those of the conformal metric h_ij,

    h_ij    = delta_ij + w (h^star_ij - delta_ij), rescaled to unit determinant
    K       = w K^star
    psi     = psi_star + m_bare / (2 |x - x_BH|) + u
    Abar_ij = Abar^star_ij + Abar^BowenYork_ij + (L W)_ij

    D^2 psi     = R psi / 8 + K^2 psi^5 / 12 - Abar^2 psi^-7 / 8 - 2 pi psi^5 rho
    D^j Abar_ij = (2/3) psi^6 d_i K + 8 pi Sbar_i

w falls from 1 to 0 between `window_inner_radius` and `window_outer_radius` around the
star, so that the data are conformally flat near the puncture. The isolated star solves
these equations with u = W^i = 0. For the binary, u and W^i contain only the effects of
the companion and of the window.

The boosted star is exact, so there is no need to solve in its rest frame and boost the
solution afterwards. That is still possible: set `star_momentum = 0` and the black hole's
offset and momentum as in BHBSRestFrame, and use its `Boost` afterwards.

| Parameter | |
|---|---|
| `conformal_metric` | 1 = the star's h_ij and K; 0 = conformally flat, K = 0 |
| `star_prescription` | 1 = Lorentz boost; 0 = star at rest with a plane-wave phase, as in arXiv:2607.09494 |
| `star_rescale` | 0, 1 or 2, as in BHBSBowenYork. 2 (default) keeps the volume element at the centre of the star |
| `pin_star` | 1 = psi is prescribed around the star, as in BHBSRestFrame |

`conformal_metric = 0, star_prescription = 0, star_rescale = 0` is the recipe of
arXiv:2607.09494 with a rotating star.

## Building and running

GRTresna needs the patch of BHBSBowenYork (see there). Then

    cd Solver
    make all -j 4 CHOMBO_HOME=<Chombo>/lib GRTRESNA_SOURCE=<GRTresna>/Source

1. Make `star.dat` with `make_star_table.py`, see [BHBSBinary](../BHBSBinary).
2. Run BHBSBinary with `params_rotating.txt`, `max_steps = 0`, `checkpoint_interval = 1`
   and `chk_prefix = BHBSGrid_`. Only the grids of this checkpoint are used.
3. Run `Solver`. `N`, `L`, `max_level` and the boundaries must match step 2.
4. Run BHBSBinary with `restart_file` the output of step 3 and
   `initial_data_correction = 0`.

## Tests

`params.txt` (head-on, d = 30, |v| = 0.1) at a finest spacing of 1/16. H and M are the
rms violations within r = 3 of the centre of the star. The last two columns compare the
star with an isolated one at the same rescaled coordinates, weighted with |phi|^2: the
mean change of the volume element, and the rms change of h_xx and h_xy.

| Data | H | M | sqrt(gamma) | h_ij |
|---|---|---|---|---|
| BHBSBinary, superposition | 8.6e-03 | 8.5e-04 | +4.05% | 0.03% |
| BHBSBinary, conformal factor | 5.8e-04 | 1.5e-04 | +0.01% | 0.03% |
| BHBSBinary, metric shift | 5.6e-04 | 1.5e-04 | +0.01% | < 0.01% |
| recipe of arXiv:2607.09494 | 2.5e-06 | 1.7e-06 | +5.40% | 1.34% |
| `conformal_metric = 0` | 2.8e-06 | 2.1e-06 | -0.99% | 1.29% |
| default | 2.8e-06 | 1.9e-06 | +0.01% | < 0.01% |
| rest frame, `conformal_metric = 0` | 2.8e-06 | 2.0e-06 | -0.94% | 0.57% |
| rest frame, default | 2.8e-06 | 1.9e-06 | +0.01% | < 0.01% |
| rest frame, `pin_star = 1` | 2.5e-06 | 1.6e-06 | +4.34% | < 0.01% |

The rest-frame rows are before the boost. Within r = 6, cells at refinement boundaries
dominate and H is about 3e-4 for all solved data.

Boosting the isolated star from rest to v = 0.1 with `Boost`, at a finest spacing of 1/8,
reproduces the exact boosted star: the rms difference is 1e-6 in h_ij, whose deviation
from flatness is 1.5e-2. For the binary at 1/8, the rest-frame route ends with the same
violation in the star as the default (4e-5), but the star's h_xx is off by 0.3% (partly
perhaps by coordinates), and M around the black hole is 40 times larger (1.2e-4).

The test star has not been evolved, so its stability is not known, and no binaries have
been evolved. The solve takes about 5 minutes on 4 cores and 9 GB.
