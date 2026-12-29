/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BLACKHOLEFIELDSTARBINARY_HPP_
#define BLACKHOLEFIELDSTARBINARY_HPP_

#include "BoostedIsotropicObject.hpp"
#include "Cell.hpp"
#include "Coordinates.hpp"
#include "MatterCCZ4RHS.hpp"
#include "StarModel.hpp" // from the example
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"
#include "UserVariables.hpp"
#include "VarsTools.hpp"
#include <array>

/*
 * Plain superposition of a Proca or Dirac star and a nonspinning black hole,
 * both boosted along the x axis, as PLAIN of BlackHoleBosonStarBinary:
 * gamma_ij = gamma^star_ij + gamma^BH_ij - delta_ij and K^i_j is the sum of the
 * two. The fields are those of the isolated boosted star. For bh_mass = 0 this
 * is the isolated star.
 */
class BlackHoleFieldStarBinary
{
  public:
    struct params_t
    {
        double bh_mass;       //!< bare mass of the black hole
        double bh_velocity;   //!< velocity of the black hole along x
        double star_velocity; //!< velocity of the star along x
        std::array<double, CH_SPACEDIM> bh_position;
        std::array<double, CH_SPACEDIM> star_position;
    };

    //! a_star must hold a computed solution and outlive this object
    BlackHoleFieldStarBinary(const params_t &a_params,
                             const StarModel::solution_t &a_star,
                             const double a_dx)
        : m_params(a_params), m_star(a_star), m_dx(a_dx),
          m_boosted_bh(a_params.bh_position, a_params.bh_velocity)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        using namespace TensorAlgebra;
        typename MatterCCZ4RHS<StarField>::template Vars<data_t> vars;
        VarsTools::assign(vars, 0.);

        const std::array<double, CH_SPACEDIM> origin = {0., 0., 0.};
        const Coordinates<data_t> coords(current_cell, m_dx, origin);
        const std::array<double, CH_SPACEDIM> x = {coords.x, coords.y,
                                                   coords.z};

        const double r_bh = m_boosted_bh.get_rest_radius(x);
        const auto bh = m_boosted_bh.compute(x, 0., get_bh_profile(r_bh));
        const double x_star[3] = {x[0] - m_params.star_position[0],
                                  x[1] - m_params.star_position[1],
                                  x[2] - m_params.star_position[2]};
        const auto star =
            StarModel::boost(m_star, x_star, m_params.star_velocity);

        Tensor<2, double> gamma_star, gamma_LL, K_UL, K_LL = 0.;
        FOR(i, j)
        {
            gamma_star[i][j] = star.gamma[i][j];
            gamma_LL[i][j] = gamma_star[i][j] + bh.gamma_LL[i][j] - delta(i, j);
        }
        const auto gamma_star_UU = compute_inverse_sym(gamma_star);
        FOR(i, j)
        {
            K_UL[i][j] = bh.K_UL[i][j];
            FOR(k) { K_UL[i][j] += gamma_star_UU[i][k] * star.K[k][j]; }
        }
        FOR(i, j, m)
        {
            K_LL[i][j] += 0.5 * (gamma_LL[m][i] * K_UL[m][j] +
                                 gamma_LL[m][j] * K_UL[m][i]);
        }

        vars.chi = 1. / cbrt(compute_determinant(gamma_LL));
        vars.K = compute_trace(K_LL, compute_inverse_sym(gamma_LL));
        FOR(i, j)
        {
            vars.h[i][j] = vars.chi * gamma_LL[i][j];
            vars.A[i][j] =
                vars.chi * (K_LL[i][j] - vars.K * gamma_LL[i][j] / GR_SPACEDIM);
        }
        // Pre-collapsed lapse and zero shift
        vars.lapse = sqrt(vars.chi);
        current_cell.store_vars(vars);

        for (int i = 0; i < StarModel::num_fields; ++i)
            current_cell.store_vars(data_t(star.fields[i]), c_first_field + i);
    }

  private:
    const params_t m_params;
    const StarModel::solution_t &m_star;
    const double m_dx;
    const BoostedIsotropicObject m_boosted_bh;

    //! Schwarzschild in isotropic coordinates
    IsotropicProfile get_bh_profile(const double a_r) const
    {
        const double half_mass = 0.5 * m_params.bh_mass;
        const double psi = 1. + half_mass / a_r;
        IsotropicProfile out;
        out.lapse = (a_r - half_mass) / (a_r + half_mass);
        out.dlapse = 2. * half_mass / ((a_r + half_mass) * (a_r + half_mass));
        out.psi4 = pow(psi, 4);
        out.dlog_psi = -half_mass / (a_r * a_r * psi);
        out.A = out.dA = out.omega = 0.;
        return out;
    }
};

#endif /* BLACKHOLEFIELDSTARBINARY_HPP_ */
