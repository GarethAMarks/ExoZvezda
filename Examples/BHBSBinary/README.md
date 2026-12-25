# BHBSBinary

A boson star and a nonspinning black hole, both boosted along x, with
superposed initial data. `initial_data_correction` selects how the spatial
metric is corrected; no constraint equation is solved.

| Value | Correction | Reference |
|---|---|---|
| 0 | none (plain superposition) | |
| 1 | one-body conformal factor, with weight radius `correction_radius` | [arXiv:2604.15240](https://arxiv.org/abs/2604.15240) |
| 2 | constant metric shift | [arXiv:2604.06312](https://arxiv.org/abs/2604.06312) (without its TwoPunctures step) |

Both corrections restore the volume element of the isolated star at its centre.
The lapse starts as sqrt(chi) and the shift as zero.

- `params.txt`: head-on collision BSBH-q1-H with d = 20 of arXiv:2604.15240.
  Use `max_steps=0 plot_interval=1` to write the initial data and constraints only.
- `params_inspiral.txt`: A17-d14 of [arXiv:2604.25582](https://arxiv.org/abs/2604.25582)
  with one star replaced by a black hole of equal mass.

**Correction 1 changes the mass in the wave zone.** Its 1/r tail shifts the ADM
mass by `correction_radius * delta_lambda / 2`, where `delta_lambda` is printed
to `pout` at start-up. For the head-on example (`correction_radius = 50`,
`delta_lambda = -0.0734`) the mass at infinity falls from 1.43 to -0.40.

**Correction 2 is not asymptotically 1.** The metric tends to
about `(1 + delta) delta_ij` with `delta` about -0.07 in the same example. With
correction 2, the code therefore overrides the metric and lapse values of
`vars_asymptotic_values`, which Sommerfeld boundaries use, and prints them to
`pout`. Otherwise constraint violations enter from the outer boundary. This also
happens on a restart, so restart data that tend to 1, such as those of
[BHBSBowenYork](../BHBSBowenYork), with another value of `initial_data_correction`.

The black hole is followed by the puncture tracker (`data/puncture.dat`) and the
star by the |phi|^4-weighted centroid on the plane of the orbit
(`data/star_centroid.dat`). Both set the refinement boxes, whose finest full
widths are `object_box_widths` in the order black hole, star.

## Rotating stars

With `rotating_star_file` set, the star is a stationary rotating one with its spin
along z, from the output of
[Rotating_BS_solver](https://github.com/GarethAMarks/Rotating_BS_solver):

    python3 <ExoZvezda>/Source/InitialConditions/BosonStars/RotatingBosonStar/make_star_table.py \
        bs2d.dat families2d.dat star.dat

`params_rotating.txt` is a head-on example with an m = 1 solitonic star. The scalar
field here is sqrt(2) times that of the solver, so `sigma_solitonic` is sqrt(2) times
the solver's sigma. All three corrections work as for a spherical star.

- The phase omega t + m varphi of the solver gives a spin along -z. The star is
  reflected, such that the spin is along +z, unless `star_spin_sign = -1`.
- A spin along z breaks the reflection symmetry in y, so only `lo_boundary = . . 2`
  can be used, at twice the cost.
- |phi| vanishes at the centre of the star.
