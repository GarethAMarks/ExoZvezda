/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef DIAGNOSTICVARIABLES_HPP
#define DIAGNOSTICVARIABLES_HPP

// assign an enum to each variable
enum
{
    c_mod, // sqrt(2 pi n)
    c_N,   // particle-number integrand
    c_rho, // energy density
    c_Ham,
    c_Mom1,
    c_Mom2,
    c_Mom3,

    NUM_DIAGNOSTIC_VARS
};

enum
{
    c_Gauss = -1 // no such constraint
};

namespace DiagnosticVariables
{
static const std::array<std::string, NUM_DIAGNOSTIC_VARS> variable_names = {
    "mod", "N", "rho", "Ham", "Mom1", "Mom2", "Mom3"};
}

#endif /* DIAGNOSTICVARIABLES_HPP */
