/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef STARMODEL_HPP_
#define STARMODEL_HPP_

// Selects the Dirac field in Source/BlackHoleFieldStar

#include "DiracCCZ4RHS.hpp"
#include "DiracConstraints.hpp"
#include "DiracField.hpp"
#include "DiracStarModel.hpp"
#include "DiracStarParams.hpp"
#include "TensorAlgebra.hpp"
#include "UserVariables.hpp"
#include <array>
#include <cmath>

using StarModel = DiracStarModel;
using StarField = DiracField;
using StarRHS = DiracCCZ4RHS<>;

//! The fields of StarModel are stored in this order from here
static constexpr int c_first_field = c_D_e_Re;

template <class parm_parse_t>
void read_field_params(parm_parse_t &pp, DiracField::params_t &a_params)
{
    pp.load("dirac_mass", a_params.mass, 1.0);
}

inline DiracConstraints make_star_constraints(const DiracField &a_field,
                                              const double a_dx,
                                              const double a_G_Newton)
{
    return DiracConstraints(a_field, a_dx, a_G_Newton, c_Ham,
                            Interval(c_Mom1, c_Mom3), c_N, c_mod, c_rho);
}

//! Slicing-independent amplitude, 2 pi times the scalar density
//! psi^dag gamma_D^0 psi of both spinors, whose square root is A_central at the
//! centre of an isolated star
struct StarAmplitude
{
    static constexpr int num_comps = 16;

    static std::array<int, num_comps> comps()
    {
        std::array<int, num_comps> out;
        for (int i = 0; i < num_comps; ++i)
            out[i] = c_first_field + i;
        return out;
    }

    static double compute_squared(const std::array<double, num_comps> &a_vars)
    {
        // D_e, D_xy, D_yz and D_xz contain the upper components
        const double sign[8] = {1., -1., -1., -1., 1., 1., 1., -1.};
        double out = 0.;
        for (int i = 0; i < num_comps; ++i)
            out += 2. * M_PI * sign[i / 2] * a_vars[i] * a_vars[i];
        return out;
    }
};

#endif /* STARMODEL_HPP_ */
