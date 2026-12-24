/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOOSTGAUGE_HPP_
#define BOOSTGAUGE_HPP_

#include "BoostParams.hpp"
#include "MayDay.H"
#include "parstream.H"
#include <algorithm>
#include <array>
#include <cmath>

#include "UsingNamespace.H"

using std::endl; // BosonStarSolver.hpp relies on it

#include "BosonStarParams.hpp"
#include "ComplexPotential.hpp"

#include "BosonStarSolver.hpp"
#include "RotatingBosonStar.hpp"

/*
 * Lapse and shift that turn data on a slice of the star's rest frame into data
 * on a slice of the frame in which the star moves with velocity v_star along x.
 *
 * Let (T, X) be the coordinates of the frame that has been reached at rapidity
 * eta, with the star at X = 0, T = 0. At fixed X^i, the slice T = 0 changes
 * with eta along the generator of boosts,
 *
 *     d / d eta = - X d / dT ,
 *
 * so if the metric has lapse alpha and shift beta^i in the frame eta, the
 * change of the data is an evolution by a "time" d eta with the lapse and shift
 *
 *     - X alpha ,   - X beta^i .
 *
 * The evolution equations hold for any lapse and shift, so this solves the
 * constraints as well as any other evolution does, whether or not alpha and
 * beta^i are those of the actual spacetime. Good choices only keep the
 * coordinates adapted to the binary. We take those of the static star and of a
 * boosted Schwarzschild black hole in isotropic coordinates, both seen from the
 * frame eta, and combine them as
 *
 *     alpha = alpha_star alpha_BH ,   beta^i = beta^i_star + beta^i_BH .
 *
 * The rest-frame lapse of the black hole is psi^-2 instead of the static
 * (1 - m / 2r) / (1 + m / 2r). The two agree up to O(m^2 / r^2), but the latter
 * is -1 at the puncture, where the evolution is then unstable.
 *
 * For a star alone this reproduces the boosted star exactly. A rotating star
 * works in the same way, with the lapse and shift of its stationary frame
 * instead of those of the static star.
 *
 * NB BosonStarSolver can only be included in one translation unit.
 */
class BoostGauge
{
  public:
    BoostGauge(const BoostParams &a_params, const BosonStarSolver &a_star,
               const RotatingBosonStar &a_rotating_star, const double a_eta)
        : m_params(a_params), m_star(a_star), m_rotating_star(a_rotating_star),
          m_star_velocity(tanh(a_eta)),
          m_bh_velocity(a_params.get_bh_velocity(a_eta)),
          m_bh_position(a_params.get_bh_position(a_eta))
    {
    }

    struct Vars
    {
        double lapse;
        std::array<double, CH_SPACEDIM> shift;
    };

    Vars compute(const std::array<double, CH_SPACEDIM> &a_x) const
    {
        const Vars star = compute_star(a_x);

        const double r_bh =
            std::max(get_rest_radius(a_x, m_bh_position, m_bh_velocity), 1e-6);
        const double half_mass = 0.5 * m_params.bh_mass;
        const double psi_bh = 1. + half_mass / r_bh;
        const Vars bh = boost(pow(psi_bh, -2), pow(psi_bh, 4), m_bh_velocity);

        const double X = a_x[0] - m_params.star_position[0];
        Vars out;
        out.lapse = -X * star.lapse * bh.lapse;
        for (int i = 0; i < CH_SPACEDIM; ++i)
            out.shift[i] = -X * (star.shift[i] + bh.shift[i]);
        return out;
    }

  private:
    const BoostParams m_params;
    const BosonStarSolver &m_star;
    const RotatingBosonStar &m_rotating_star; //!< used if it is defined
    const double m_star_velocity, m_bh_velocity;
    const std::array<double, CH_SPACEDIM> m_bh_position;

    Vars compute_star(const std::array<double, CH_SPACEDIM> &a_x) const
    {
        if (m_rotating_star.is_defined())
        {
            const auto star = m_rotating_star.compute(
                a_x, m_params.star_position, m_star_velocity, 0.,
                m_params.star_scale);
            return {star.lapse, star.shift};
        }
        const double scale2 = m_params.star_scale * m_params.star_scale;
        const double r_star = std::max(
            get_rest_radius(a_x, m_params.star_position, m_star_velocity),
            1e-6);
        // NB BosonStarSolver's psi is the square of the conformal factor
        const double psi2_star = m_star.get_psi_interp(scale2 * r_star);
        return boost(m_star.get_lapse_interp(scale2 * r_star),
                     psi2_star * psi2_star, m_star_velocity);
    }

    static double
    get_rest_radius(const std::array<double, CH_SPACEDIM> &a_x,
                    const std::array<double, CH_SPACEDIM> &a_position,
                    const double a_velocity)
    {
        double out =
            pow(a_x[0] - a_position[0], 2) / (1. - a_velocity * a_velocity);
        for (int i = 1; i < CH_SPACEDIM; ++i)
            out += pow(a_x[i] - a_position[i], 2);
        return sqrt(out);
    }

    //! Lapse and shift of a static isotropic metric, boosted along x
    static Vars boost(const double a_lapse, const double a_psi4,
                      const double a_velocity)
    {
        const double cosh2 = 1. / (1. - a_velocity * a_velocity);
        const double lapse2 = a_lapse * a_lapse;
        const double gamma_xx =
            cosh2 * (a_psi4 - a_velocity * a_velocity * lapse2);
        return {a_lapse * sqrt(a_psi4 / gamma_xx),
                {cosh2 * a_velocity * (lapse2 - a_psi4) / gamma_xx, 0., 0.}};
    }
};

#endif /* BOOSTGAUGE_HPP_ */
