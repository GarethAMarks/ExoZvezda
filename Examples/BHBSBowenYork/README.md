# BHBSBowenYork

Solves the constraints for a black hole-boson star binary, for use as initial
data in [BHBSBinary](../BHBSBinary). The data are conformally flat and maximally
sliced, and the momentum constraint is solved in closed form, as proposed for
boson stars in [arXiv:2607.09494](https://arxiv.org/abs/2607.09494). The
Hamiltonian constraint is solved for the conformal factor with the multigrid
solver of [GRTresna](https://github.com/GRTLCollaboration/GRTresna).

`star_prescription = 0`, `star_rescale = 0` is the method of that paper. The
defaults differ from it in two ways:

- `star_prescription = 1` takes the star's fields from a boost of the static star
  to first order in the velocity, seen on a maximal slice, instead of giving a
  star at rest a plane-wave phase. For A(0) = 0.17, sigma = 0.2 the phase of the
  plane wave is steeper by 18% on average over the star (weighted with the charge
  density), as the plane wave leaves out the momentum of the moving scalar
  profile, 15% of the total. The momentum densities are similar.
- `star_rescale = 1` evaluates the star at rescaled coordinates, such that it is
  in equilibrium in the potential of the black hole. Otherwise the black hole
  raises the volume element at the star, as in a plain superposition, and solving
  the constraints does not undo this.

`star_rescale = 2` takes the scale c from the solution, such that psi at the centre
of the star is exactly c times that of the isolated star, instead of from the bare
mass, c = 1 + m_bare / (2 d). The proper volume element at the centre is then that
of the isolated star. The mismatch that this removes, +0.18% for `params.txt` and
+0.45% for `params_inspiral.txt`, scales as the velocity squared. The solve needs
about 18 iterations instead of 12.

See `BowenYorkStar.hpp` for the equations.

## Building

GRTresna (tested with commit 2e671e1) needs a patch to read its grids from a file,
to write no solver output (a very large file) if `write_diagnostics = 0`, and to
choose the number of ghost cells in its output (`num_output_ghosts`):

    cd GRTresna && git apply <this directory>/grtresna.patch
    cd <this directory>
    make all -j 4 CHOMBO_HOME=<Chombo>/lib GRTRESNA_SOURCE=<GRTresna>/Source

This also needs Chombo's AMRElliptic library.

## Running

1. Run BHBSBinary with `max_steps = 0`, `checkpoint_interval = 1` and
   `chk_prefix = BHBSGrid_`. Only the grids of this checkpoint are used, so any
   `initial_data_correction` will do.
2. Run this solver with `params.txt` (head-on) or `params_inspiral.txt`. `N`, `L`,
   `max_level` and the boundaries must match the first step, and the offsets are
   from the star or black hole to the grid centre.
3. Run BHBSBinary with `restart_file` set to the output of the second step.
   Do not use `initial_data_correction = 2` here, as its outer boundary values are
   not those of the solved data.

To evolve with sixth-order derivatives, set `max_spatial_derivative_order = 6` in
both BHBSBinary runs, which then use 4 ghost cells, and `num_output_ghosts = 4` here.
With 3 the outer boundary cells of the restart are not all filled, and the
evolution fails with NaNs.

The Hamiltonian residual and the mass at the puncture are written to `pout` in
every iteration. A continued fall by a factor of about 3 per iteration is normal.
