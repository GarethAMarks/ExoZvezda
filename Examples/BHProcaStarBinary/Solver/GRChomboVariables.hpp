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

    c_Xx_Re,
    c_Xy_Re,
    c_Xz_Re,
    c_Xx_Im,
    c_Xy_Im,
    c_Xz_Im,
    c_Ex_Re,
    c_Ey_Re,
    c_Ez_Re,
    c_Ex_Im,
    c_Ey_Im,
    c_Ez_Im,
    c_Xphi_Re,
    c_Xphi_Im,
    c_Z_Re,
    c_Z_Im,

    NUM_GRCHOMBO_VARS
};

// Names that GRTresna's generic (and here unused) set_output_data refers to
enum
{
    c_phi = c_Xx_Re,
    c_Pi = c_Xx_Re,
    c_phi_0 = 0,
    c_Pi_0 = 0
};

//! For FieldStarMatter
static constexpr int c_first_field = c_Xx_Re;

namespace GRChomboVariables
{
static constexpr char const *variable_names[NUM_GRCHOMBO_VARS] = {
    "chi",

    "h11",     "h12",     "h13",    "h22",   "h23",   "h33",

    "K",

    "A11",     "A12",     "A13",    "A22",   "A23",   "A33",

    "Theta",

    "Gamma1",  "Gamma2",  "Gamma3",

    "lapse",

    "shift1",  "shift2",  "shift3",

    "B1",      "B2",      "B3",

    "Xx_Re",   "Xy_Re",   "Xz_Re",  "Xx_Im", "Xy_Im", "Xz_Im",
    "Ex_Re",   "Ey_Re",   "Ez_Re",  "Ex_Im", "Ey_Im", "Ez_Im",
    "Xphi_Re", "Xphi_Im", "Z_Re",   "Z_Im"};

static constexpr std::array<int, NUM_GRCHOMBO_VARS> const vars_parity = {
    EVEN,   EVEN,   ODD_XY, ODD_XZ, EVEN,  ODD_YZ, EVEN,  EVEN,  EVEN,
    ODD_XY, ODD_XZ, EVEN,   ODD_YZ, EVEN,  EVEN,   ODD_X, ODD_Y, ODD_Z,
    EVEN,   ODD_X,  ODD_Y,  ODD_Z,  ODD_X, ODD_Y,  ODD_Z, ODD_X, ODD_Y,
    ODD_Z,  ODD_X,  ODD_Y,  ODD_Z,  ODD_X, ODD_Y,  ODD_Z, ODD_X, ODD_Y,
    ODD_Z,  EVEN,   EVEN,   EVEN,   EVEN};
} // namespace GRChomboVariables

#endif /* GRCHOMBOVARIABLES_HPP */
