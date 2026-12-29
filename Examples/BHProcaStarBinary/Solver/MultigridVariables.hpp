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

// Fixed fields of the Proca star, see FieldStarMatter.hpp
enum
{
    c_field_0 =
        NUM_METRIC_VARS, // 16 conformal fields, as in ../UserVariables.hpp
    c_rho_12_0 = c_field_0 + 16, // rho = sum_n rho_n psi^-n
    c_rho_8_0,
    c_rho_6_0,
    c_rho_4_0,
    c_psi_star_0, // conformal factor of the isolated star, minus its value at
                  // infinity
    c_lap_psi_star_0, // and its flat Laplacian
    c_BH_bare_mass_0, // uniform over the grid
    NUM_MULTIGRID_VARS
};

namespace MatterVariables
{
static const std::array<std::string, NUM_MULTIGRID_VARS - NUM_METRIC_VARS>
    variable_names = {
        "Xx_Re_0",    "Xy_Re_0",        "Xz_Re_0",       "Xx_Im_0",   "Xy_Im_0",
        "Xz_Im_0",    "Ex_Re_0",        "Ey_Re_0",       "Ez_Re_0",   "Ex_Im_0",
        "Ey_Im_0",    "Ez_Im_0",        "Xphi_Re_0",     "Xphi_Im_0", "Z_Re_0",
        "Z_Im_0",     "rho_12_0",       "rho_8_0",       "rho_6_0",   "rho_4_0",
        "psi_star_0", "lap_psi_star_0", "BH_bare_mass_0"};

static constexpr std::array<int, NUM_MULTIGRID_VARS - NUM_METRIC_VARS> const
    vars_parity = {ODD_X, ODD_Y, ODD_Z, ODD_X, ODD_Y, ODD_Z, ODD_X, ODD_Y,
                   ODD_Z, ODD_X, ODD_Y, ODD_Z, EVEN,  EVEN,  EVEN,  EVEN,
                   EVEN,  EVEN,  EVEN,  EVEN,  EVEN,  EVEN,  EVEN};
} // namespace MatterVariables

namespace MultigridVariables
{
static const std::array<std::string, NUM_METRIC_VARS> metric_variable_names =
    MetricVariables::variable_names;
static const std::array<std::string, NUM_MULTIGRID_VARS - NUM_METRIC_VARS>
    matter_variable_names = MatterVariables::variable_names;
} // namespace MultigridVariables

#endif /* MULTIGRIDVARIABLES_HPP */
