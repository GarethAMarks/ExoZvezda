/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// Replaces the file of the same name in GRTresna. The variables written to the
// checkpoint must be those of ../UserVariables.hpp, in order.

#ifndef GRCHOMBOVARIABLES_HPP
#define GRCHOMBOVARIABLES_HPP

#include "ArrayTools.hpp"
#include "ParityDefinitions.hpp"

enum
{
    c_chi,

    c_h11,
    c_h12,
    c_h13,
    c_h22,
    c_h23,
    c_h33,

    c_K,

    c_A11,
    c_A12,
    c_A13,
    c_A22,
    c_A23,
    c_A33,

    c_Theta,

    c_Gamma1,
    c_Gamma2,
    c_Gamma3,

    c_lapse,

    c_shift1,
    c_shift2,
    c_shift3,

    c_B1,
    c_B2,
    c_B3,

    c_D_e_Re,
    c_D_e_Im,
    c_D_x_Re,
    c_D_x_Im,
    c_D_y_Re,
    c_D_y_Im,
    c_D_z_Re,
    c_D_z_Im,
    c_D_xy_Re,
    c_D_xy_Im,
    c_D_yz_Re,
    c_D_yz_Im,
    c_D_xz_Re,
    c_D_xz_Im,
    c_D_xyz_Re,
    c_D_xyz_Im,

    NUM_GRCHOMBO_VARS
};

// Names that GRTresna's generic (and here unused) set_output_data refers to
enum
{
    c_phi = c_D_e_Re,
    c_Pi = c_D_e_Re,
    c_phi_0 = 0,
    c_Pi_0 = 0
};

//! For FieldStarMatter
static constexpr int c_first_field = c_D_e_Re;

namespace GRChomboVariables
{
static constexpr char const *variable_names[NUM_GRCHOMBO_VARS] = {
    "chi",

    "h11",     "h12",     "h13",      "h22",     "h23",     "h33",

    "K",

    "A11",     "A12",     "A13",      "A22",     "A23",     "A33",

    "Theta",

    "Gamma1",  "Gamma2",  "Gamma3",

    "lapse",

    "shift1",  "shift2",  "shift3",

    "B1",      "B2",      "B3",

    "D_e_Re",  "D_e_Im",  "D_x_Re",   "D_x_Im",  "D_y_Re",  "D_y_Im",
    "D_z_Re",  "D_z_Im",  "D_xy_Re",  "D_xy_Im", "D_yz_Re", "D_yz_Im",
    "D_xz_Re", "D_xz_Im", "D_xyz_Re", "D_xyz_Im"};

static constexpr std::array<int, NUM_GRCHOMBO_VARS> const vars_parity = {
    EVEN,   EVEN,   ODD_XY, ODD_XZ,  EVEN,   ODD_YZ, EVEN,   EVEN,   EVEN,
    ODD_XY, ODD_XZ, EVEN,   ODD_YZ,  EVEN,   EVEN,   ODD_X,  ODD_Y,  ODD_Z,
    EVEN,   ODD_X,  ODD_Y,  ODD_Z,   ODD_X,  ODD_Y,  ODD_Z,  EVEN,   EVEN,
    ODD_X,  ODD_X,  ODD_Y,  ODD_Y,   ODD_Z,  ODD_Z,  ODD_XY, ODD_XY, ODD_YZ,
    ODD_YZ, ODD_XZ, ODD_XZ, ODD_XYZ, ODD_XYZ};
} // namespace GRChomboVariables

#endif /* GRCHOMBOVARIABLES_HPP */
