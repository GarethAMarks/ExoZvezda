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

// Fixed fields. The solver never changes them, except when the bare mass of the
// black hole is adjusted.
enum
{
    c_phi_Re_0 = NUM_METRIC_VARS,
    c_phi_Im_0,
    c_Pi_Re_0, // conformally rescaled, psi^6 Pi
    c_Pi_Im_0,
    c_dphi2_0,     // flat |d_i phi|^2
    c_psi_fixed_0, // star minus its value at infinity, minus the screening term
    c_lap_psi_star_0, // flat Laplacian of the star's conformal factor
    c_shell_0, // sqrt(12 x flat Laplacian of the screening term), so that
               // |K| = shell psi^(-5/2)
    c_BH_bare_mass_0, // uniform over the grid
    NUM_MULTIGRID_VARS
};

namespace MatterVariables
{
static const std::array<std::string, NUM_MULTIGRID_VARS - NUM_METRIC_VARS>
    variable_names = {"phi_Re_0",       "phi_Im_0", "Pi_Re_0",
                      "Pi_Im_0",        "dphi2_0",  "psi_fixed_0",
                      "lap_psi_star_0", "shell_0",  "BH_bare_mass_0"};

// Even in y and z. These data are not symmetric under reflections in x.
static constexpr std::array<int, NUM_MULTIGRID_VARS - NUM_METRIC_VARS> const
    vars_parity = {EVEN, EVEN, EVEN, EVEN, EVEN, EVEN, EVEN, EVEN, EVEN};
} // namespace MatterVariables

namespace MultigridVariables
{
static const std::array<std::string, NUM_METRIC_VARS> metric_variable_names =
    MetricVariables::variable_names;
static const std::array<std::string, NUM_MULTIGRID_VARS - NUM_METRIC_VARS>
    matter_variable_names = MatterVariables::variable_names;
} // namespace MultigridVariables

#endif /* MULTIGRIDVARIABLES_HPP */
