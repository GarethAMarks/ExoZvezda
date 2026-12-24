# BHBSRestFrame

Solves the constraints for a black hole-boson star binary in the rest frame of the
star, and boosts the solution to the frame of the binary, for use as initial data
in [BHBSBinary](../BHBSBinary). In its rest frame the star is conformally flat, so
a Bowen-York black hole can be added to it and the usual methods of
[GRTresna](https://github.com/GRTLCollaboration/GRTresna) apply, while the
result contains a boosted star that is not conformally flat.

## Rest frame (`Solver`)

With psi = psi_star + delta + u and K_ij = psi^-2 Abar_ij + psi^4 delta_ij K / 3,

    K^2 = 12 psi^-5 Lap delta
    Lap u = - Abar_ij Abar_ij psi^-7 / 8 - 2 pi psi^5 rho - Lap psi_star
    d_j Abar_ij = (2/3) psi^6 d_i K

- `pin_star = 1`: psi keeps the value of the isolated star around it, as in CTTK.
  K^2 must not become negative, which rules out multiplying the potential of the
  black hole by a window function. delta is instead the potential of a charge
  outside a grounded conducting sphere, averaged over radii between
  `pin_inner_radius` and `pin_outer_radius` (see `Solver/ScreenedPuncture.hpp`).
  Its Laplacian is never negative. The black hole then acts on the star through K
  in the region between the two radii, which is of order 0.1 for d = 20.
  Only u, which contains the Abar^2 term, still changes psi at the star. Moving
  that term into K too, as CTTK does, makes the momentum constraint degenerate in
  vacuum, where K^2 = (3/2) A_ij A^ij.
- `pin_star = 0`: delta = m / 2r is the bare puncture, so K = 0. Use it with
  `star_rescale = 1`, which evaluates the star at coordinates rescaled to the
  potential of the black hole, as in [BHBSBowenYork](../BHBSBowenYork).

## Boost (`Boost`)

A Lorentz transformation of the solution needs it away from the slice on which the
constraints were solved. The boost is therefore an evolution, in the rapidity eta,
with the lapse and shift of a boost about the star,

    lapse = - (x - x_star) alpha ,   shift = - (x - x_star) beta ,

where alpha and beta are those of a static star and a boosted black hole. Such an
evolution preserves the constraints up to discretisation error. The lapse grows
like the grid spacing, so all levels take the same steps in eta. `pout` has the
largest Theta after each step, and the Courant-like number |x - x_star| deta / dx,
which should be below about 0.7. The star keeps its coordinates.

`Solver` is for spherical stars. A rotating star is not conformally flat in its rest
frame either: use [BHBSRotating](../BHBSRotating), whose rest-frame data `Boost` accepts
with the same `rotating_star_file` and `star_spin_sign`.

## Parameters

For velocities v_star and v_bh along x and a position (X, Y, Z) of the black hole
relative to the star, all in the final frame, the black hole in the rest frame has

    w  = (v_bh - v_star) / (1 - v_star v_bh)          velocity
    P  = M w / sqrt(1 - w^2)                          bh1_momentum
    X' = X sqrt(1 - v_star^2) / (1 - v_star v_bh)     bh1_offset - star_offset

and Y, Z unchanged. `params.txt` in both directories is for the head-on collision
of `../BHBSBinary/params.txt`. X = 0 is the easiest case for the boost, as its
lapse is then small at the black hole.

## Building

GRTresna (tested with commit 2e671e1) needs the patch of BHBSBowenYork:

    cd GRTresna && git apply <ExoZvezda>/Examples/BHBSBowenYork/grtresna.patch
    cd <this directory>/Solver
    make all -j 4 CHOMBO_HOME=<Chombo>/lib GRTRESNA_SOURCE=<GRTresna>/Source
    cd ../Boost
    make all -j 4 CHOMBO_HOME=<Chombo>/lib GRCHOMBO_SOURCE=<GRChombo>/Source

## Running

1. Run BHBSBinary with `max_steps = 0`, `checkpoint_interval = 1` and
   `chk_prefix = BHBSGrid_`. Only the grids of this checkpoint are used.
2. Run `Solver`. `N`, `L`, `max_level` and the boundaries must match step 1.
3. Run `Boost`, with `restart_file` the output of step 2 and the same
   `star_rescale`.
4. Run BHBSBinary with `restart_file` the output of step 3.

## Tests

Head-on parameters, finest spacing 1/16. An isolated static star, boosted to
v = 0.1, agrees with the exact boosted star of BHBSBinary to 4e-6 in the conformal
metric, whose deviation from flatness is 6.5e-3 there. For the binary, the rms
constraint violations within r = 2.4 of the centre of the star, and the volume
element at the centre relative to an isolated star, are

| Data                                        |       H |       M | sqrt(gamma) |
| ------------------------------------------- | ------- | ------- | ----------- |
| BHBSBinary, superposition                   | 1.5e-02 | 2.2e-04 |      + 3.4% |
| BHBSBinary, conformal factor / metric shift | 1.0e-03 | 1.2e-04 |        0.0% |
| BHBSBowenYork                               | 1.6e-06 | 1.8e-07 |      +10.6% |
| BHBSRestFrame, `pin_star = 0`               | 1.7e-06 | 5.0e-07 |      +10.9% |
| BHBSRestFrame, `pin_star = 1`               | 1.5e-06 | 4.4e-07 |      + 2.5% |

The +11% of the K = 0 data is the rescaling to the potential of the black hole. The
+2.5% of the pinned data is u.

The violations within r = 2 of the centre of the star fall by 16 from spacing 1/16
to 1/32. Elsewhere those of the boosted data fall by about 1.6, limited by the
refinement boundaries and, around the black hole, by the boost. At 1/32 the rms
values (H, M) are

| Data           |   within r = 6 of star | r = 1.5 to 6 of black hole |
| -------------- | ---------------------- | -------------------------- |
| metric shift   |       4.1e-04, 4.8e-05 |           6.8e-04, 4.9e-05 |
| `pin_star = 1` |       5.2e-05, 2.4e-05 |           1.3e-04, 8.5e-05 |
| `pin_star = 0` |       5.0e-05, 2.3e-05 |           1.3e-04, 8.4e-05 |

The largest violations, at the edge of the finest box, do not converge. No inspirals
have been done.
