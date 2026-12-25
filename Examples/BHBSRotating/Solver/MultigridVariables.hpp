/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef MULTIGRIDVARIABLES_HPP
#define MULTIGRIDVARIABLES_HPP

#include "MetricVariables.hpp"
#include "ParityDefinitions.hpp"
#include <array>
#include <string>

// Free data, and quantities computed from them alone. The solver never changes
// them, except when the bare mass of the black hole or the scale of the star is
// adjusted.
enum
{
    c_phi_Re_0 = NUM_METRIC_VARS,
    c_phi_Im_0,
    c_Pi_Re_0, // conformally rescaled, psi^6 Pi
    c_Pi_Im_0,

    c_h11_0, // conformal metric, with unit determinant
    c_h12_0,
    c_h13_0,
    c_h22_0,
    c_h23_0,
    c_h33_0,

    c_A_star11_0, // Abar_ij of the star
    c_A_star12_0,
    c_A_star13_0,
    c_A_star22_0,
    c_A_star23_0,
    c_A_star33_0,

    c_psi_fixed_0, // conformal factor of the star minus its value at infinity,
                   // minus the screening term
    c_K_star_0,    // K of the star, times the window
    c_shell_0,     // sqrt(12 x flat Laplacian of the screening term)

    c_ricci_0,     // of the conformal metric
    c_lap_fixed_0, // Laplacian of psi_fixed and of the puncture
    c_dphi2_0,     // |d_i phi|^2 with the conformal metric
    c_source1_0, // divergence of the fixed parts of Abar_ij, minus 8 pi Sbar_i
    c_source2_0,
    c_source3_0,
    c_Gamma1_0, // contracted Christoffel symbols of the conformal metric
    c_Gamma2_0,
    c_Gamma3_0,

    c_BH_bare_mass_0, // uniform over the grid
    NUM_MULTIGRID_VARS
};

namespace MatterVariables
{
static const std::array<std::string, NUM_MULTIGRID_VARS - NUM_METRIC_VARS>
    variable_names = {"phi_Re_0",      "phi_Im_0",   "Pi_Re_0",    "Pi_Im_0",
                      "h11_0",         "h12_0",      "h13_0",      "h22_0",
                      "h23_0",         "h33_0",      "A_star11_0", "A_star12_0",
                      "A_star13_0",    "A_star22_0", "A_star23_0", "A_star33_0",
                      "psi_fixed_0",   "K_star_0",   "shell_0",    "ricci_0",
                      "lap_fixed_0",   "dphi2_0",    "source1_0",  "source2_0",
                      "source3_0",     "Gamma1_0",   "Gamma2_0",   "Gamma3_0",
                      "BH_bare_mass_0"};

// The scalar field is even in z. Nothing is symmetric in x or y.
static constexpr std::array<int, NUM_MULTIGRID_VARS - NUM_METRIC_VARS> const
    vars_parity = {EVEN,  EVEN,   EVEN,   EVEN,               // phi and Pi
                   EVEN,  ODD_XY, ODD_XZ, EVEN, ODD_YZ, EVEN, // h
                   EVEN,  ODD_XY, ODD_XZ, EVEN, ODD_YZ, EVEN, // A_star
                   EVEN,  EVEN,   EVEN,   EVEN, EVEN,   EVEN, // scalars
                   ODD_X, ODD_Y,  ODD_Z,                      // source
                   ODD_X, ODD_Y,  ODD_Z,                      // Gamma
                   EVEN};
} // namespace MatterVariables

namespace MultigridVariables
{
static const std::array<std::string, NUM_METRIC_VARS> metric_variable_names =
    MetricVariables::variable_names;
static const std::array<std::string, NUM_MULTIGRID_VARS - NUM_METRIC_VARS>
    matter_variable_names = MatterVariables::variable_names;
} // namespace MultigridVariables

#endif /* MULTIGRIDVARIABLES_HPP */
