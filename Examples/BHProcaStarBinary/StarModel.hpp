/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef STARMODEL_HPP_
#define STARMODEL_HPP_

// Selects the Proca field in Source/BlackHoleFieldStar

#include "MatterCCZ4RHS.hpp"
#include "ProcaConstraints.hpp"
#include "ProcaField.hpp"
#include "ProcaStarModel.hpp"
#include "ProcaStarParams.hpp"
#include "TensorAlgebra.hpp"
#include "UserVariables.hpp"
#include <array>
#include <cmath>

using StarModel = ProcaStarModel;
using StarField = ProcaField;
using StarRHS = MatterCCZ4RHS<ProcaField>;

//! The fields of StarModel are stored in this order from here
static constexpr int c_first_field = c_Xx_Re;

template <class parm_parse_t>
void read_field_params(parm_parse_t &pp, ProcaField::params_t &a_params)
{
    pp.load("proca_mass", a_params.mass, 1.0);
    pp.load("proca_damping", a_params.damping, 1.0);
}

inline ProcaConstraints make_star_constraints(const ProcaField &a_field,
                                              const double a_dx,
                                              const double a_G_Newton)
{
    return ProcaConstraints(a_field, a_dx, a_G_Newton, c_Ham,
                            Interval(c_Mom1, c_Mom3), c_N, c_mod, c_rho, -1,
                            c_Gauss);
}

//! Slicing-independent amplitude, A^2 = -A_a Abar^a = |X_phi|^2 - |X|^2, which
//! is A_central at the centre of an isolated star
struct StarAmplitude
{
    static constexpr int num_comps = 15;

    static std::array<int, num_comps> comps()
    {
        return {c_Xphi_Re, c_Xphi_Im, c_Xx_Re, c_Xy_Re, c_Xz_Re,
                c_Xx_Im,   c_Xy_Im,   c_Xz_Im, c_chi,   c_h11,
                c_h12,     c_h13,     c_h22,   c_h23,   c_h33};
    }

    static double compute_squared(const std::array<double, num_comps> &a_vars)
    {
        const auto &u = a_vars;
        Tensor<2, double> h;
        h[0][0] = u[9];
        h[0][1] = h[1][0] = u[10];
        h[0][2] = h[2][0] = u[11];
        h[1][1] = u[12];
        h[1][2] = h[2][1] = u[13];
        h[2][2] = u[14];
        const auto h_UU = TensorAlgebra::compute_inverse_sym(h);
        double out = u[0] * u[0] + u[1] * u[1];
        FOR(i, j)
        {
            out -=
                u[8] * h_UU[i][j] * (u[2 + i] * u[2 + j] + u[5 + i] * u[5 + j]);
        }
        return out;
    }
};

#endif /* STARMODEL_HPP_ */
