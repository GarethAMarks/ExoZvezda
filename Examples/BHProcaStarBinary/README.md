# BHProcaStarBinary and BHDiracStarBinary

Head-on collisions of a black hole and a spherical Proca or Dirac star, with
either superposed or constraint-solved initial data. The solver is the Proca and
Dirac version of [BHBSBowenYork](../BHBSBowenYork) with `star_prescription = 1`
and `star_rescale = 2`. The two examples share their code, in
`Source/BlackHoleFieldStar` (evolution) and `Source/InitialConditions/BowenYork`
(solver); `StarModel.hpp` selects the field. Only free fields and boosts along x.

## Method

As for scalar stars, the metric is conformally flat with K = 0, and the star is
the static one seen on the maximal slice t = T(x), to first order in the velocity.
T and K_ij depend only on the metric of the static star, so they are unchanged.
What changes is the matter, which has to be rescaled such that the momentum
constraint does not contain psi:

| | Conformal fields | Energy density rho |
|---|---|---|
| Scalar | phi, psi^6 Pi | \|Pibar\|^2 psi^-12, \|d phi\|^2 psi^-4, V |
| Proca | X_i, psi^6 E^i, psi^6 X_phi | mu^2 \|Xbar_phi\|^2 psi^-12, (E^2 + B^2) psi^-8, mu^2 \|X\|^2 psi^-4 |
| Dirac | psi^3 psi_D | kinetic psi^-8, mass psi^-6 |

- **Proca.** This rescaling also removes psi from the Gauss constraint. On the
  tilted slice, to first order in T,

      X_i   = (f d_i T + i g n_i) e^{-i omega T}
      E_i   = (E / alpha) n_i e^{-i omega T}
      X_phi = -(f / alpha + i alpha g D^i T n_i) e^{-i omega T}

  which solves the Gauss and momentum constraints exactly for any psi.
- **Dirac.** The spinor gets the local boost between the normals of the two
  slices, to first order and normalised to keep the number density,

      psi_D = (1 - eta_a alpha^a / 2) / sqrt(1 + eta^2 / 4) e^{-i omega T} psi_static ,
      eta_a = alpha psi^-2 d_a T .

  This leaves an O(v^3) residual in the momentum constraint, 4e-5 of S_x for
  v = 0.1 and A(0) = 0.2. It is not solved for.

The Hamiltonian constraint is then solved for psi with the multigrid solver of
[GRTresna](https://github.com/GRTLCollaboration/GRTresna).

## Building and running

The evolution needs `CHOMBO_HOME` and `GRCHOMBO_SOURCE`, the solver (in `Solver/`)
`CHOMBO_HOME` and `GRTRESNA_SOURCE`, with GRTresna patched as described in
[BHBSBowenYork](../BHBSBowenYork/README.md).

1. Run the evolution example with `max_steps = 0`, `checkpoint_interval = 1` and
   `chk_prefix = BHStarGrid_`. Without a restart file it superposes the two objects.
2. Run the solver with `Solver/params.txt`. It takes the grids from step 1.
3. Run the evolution example with `restart_file` set to the solver's output.

`data/star.dat` has the position of the star and a slicing-independent amplitude at
its centre, sqrt(-A_a Abar^a) or the square root of 2 pi times the Dirac scalar
density. Both are `A_central` for an isolated star. `data/diagnostics.dat` has the
particle number and the constraint norms. `BH_mass = 0` evolves the isolated star.

## Tests

Equal masses, each object at speed 0.1, dx = 1/4 at the star and 1/8 at the black
hole, evolved to t = 60. Proca: A(0) = 0.03, M = 1.054, separation 40. Dirac:
A(0) = 0.2, M = 0.706, and A(0) = 0.1, M = 0.622, separation 30.

RMS constraint violations at t = 0 within r < 4 of the star, computed by the
evolution code:

| | Superposed | Solved |
|---|---|---|
| Proca, H | 2.2e-3 | 2.6e-7 |
| Proca, M | 5.8e-6 | 3.7e-8 |
| Proca, Gauss | 3.0e-5 | 2.4e-7 |
| Dirac A(0) = 0.2, H | 4.6e-3 | 3.0e-6 |
| Dirac A(0) = 0.2, M | 3.3e-5 | 6.4e-7 |

The solved Proca values fall by a factor of 16 for half the grid spacing (4th
order). Violations at refinement boundaries are larger and do not: over r < 12,
which includes one, H is 6.4e-5 for the solved Proca data (6.7e-4 superposed).

Change of the central amplitude relative to the isolated star's:

| | Superposed | Solved | Isolated moving star |
|---|---|---|---|
| Proca, A(0) = 0.03 | -4.5% to +34% | -0.34% to -0.13% | -0.01% to +0.08% |
| Dirac, A(0) = 0.2 | -1.0% to +155% | -0.09% to +0.42% | -0.02% to +0.18% |
| Dirac, A(0) = 0.1 | -0.5% to +19% | -0.15% to +0.63% | -0.01% to +0.01% |

All superposed stars are still contracting at t = 60. Both solved Dirac stars stay
within 0.15% until t = 45 to 50, and then rise. Whether that is the tide of the
black hole or a grid effect as the refined regions approach each other is not
known. The offset of the solved stars at t = 0 is the O(v^2) error of the
first-order boost.

Superposition raises the particle number of the star by about 5%, above the
maximum for stable stars for Proca at A(0) = 0.03 (1.147 against 1.088) and Dirac
at A(0) = 0.2 (0.767 against 0.737), so those two stars probably collapse. No
horizon finder was run. The star with A(0) = 0.1 stays below the maximum (0.671).

Not tested: other resolutions in the evolutions, larger velocities, inspirals.
