/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOOSTEDISOTROPICOBJECT_HPP_
#define BOOSTEDISOTROPICOBJECT_HPP_

#include "DimensionDefinitions.hpp"
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"
#include <array>
#include <cmath>

/*
 * 3+1 variables on the slice t = 0 of a static, spherically symmetric object
 *
 *     ds^2 = -alpha(r)^2 dt^2 + psi(r)^4 dx^i dx^i ,
 *     phi  = A(r) exp(i omega t) ,
 *
 * boosted along the x axis with velocity v; v > 0 moves the object towards
 * larger x. See Sec. III B of https://arxiv.org/abs/2604.15240.
 *
 * The expressions only contain alpha' (never alpha'/alpha), so they stay
 * regular on the horizon of an isotropic Schwarzschild black hole, where the
 * lapse vanishes.
 */

//! Rest-frame radial functions of the object at one isotropic radius
struct IsotropicProfile
{
    double lapse;    //!< alpha
    double dlapse;   //!< d(alpha)/dr
    double psi4;     //!< psi^4
    double dlog_psi; //!< psi'/psi
    double A;        //!< scalar field amplitude
    double dA;       //!< d(A)/dr
    double omega;    //!< scalar field frequency
};

class BoostedIsotropicObject
{
  public:
    struct Vars
    {
        Tensor<2, double> gamma_LL; //!< spatial metric
        Tensor<2, double> K_UL;     //!< mixed extrinsic curvature K^i_j
        double phi_Re, phi_Im;
        double Pi_Re, Pi_Im;
    };

    BoostedIsotropicObject(const std::array<double, CH_SPACEDIM> &a_position,
                           const double a_velocity)
        : m_position(a_position), m_v(a_velocity),
          m_cosh(1. / sqrt(1. - a_velocity * a_velocity)),
          m_sinh(a_velocity * m_cosh)
    {
    }

    //! Rest-frame radius of a point given in grid (lab-frame) coordinates
    double get_rest_radius(const std::array<double, CH_SPACEDIM> &a_x) const
    {
        const auto x = rest_coords(a_x);
        return get_norm(x);
    }

    //! The volume element factor det(gamma)^(1/3)
    double get_lambda(const IsotropicProfile &a_prof) const
    {
        return cbrt(gamma_xx(a_prof) * a_prof.psi4 * a_prof.psi4);
    }

    //! Boosted spatial metric (diagonal for a boost along x)
    Tensor<2, double> get_metric(const IsotropicProfile &a_prof) const
    {
        Tensor<2, double> gamma_LL = 0.;
        gamma_LL[0][0] = gamma_xx(a_prof);
        gamma_LL[1][1] = a_prof.psi4;
        gamma_LL[2][2] = a_prof.psi4;
        return gamma_LL;
    }

    //! All 3+1 variables, for the profile evaluated at get_rest_radius(a_x)
    Vars compute(const std::array<double, CH_SPACEDIM> &a_x,
                 const double a_phase, const IsotropicProfile &a_prof) const
    {
        Vars out;
        const auto x = rest_coords(a_x);
        const double r = get_norm(x);
        const double nx = x[0] / r, ny = x[1] / r, nz = x[2] / r;

        out.gamma_LL = get_metric(a_prof);
        const double gxx = out.gamma_LL[0][0];

        // boosted lapse = lapse * lapse_ratio
        const double lapse_ratio = sqrt(a_prof.psi4 / gxx);
        const double lapse = a_prof.lapse * lapse_ratio;
        const double shift_x =
            m_sinh * m_cosh * (a_prof.lapse * a_prof.lapse - a_prof.psi4) / gxx;

        Tensor<2, double> K_LL = 0.;
        K_LL[0][0] = lapse_ratio * m_sinh * m_cosh * m_cosh * nx *
                     (2. * a_prof.dlapse - 2. * a_prof.lapse * a_prof.dlog_psi -
                      m_v * m_v * a_prof.lapse * a_prof.lapse * a_prof.dlapse /
                          a_prof.psi4);
        const double K_xt =
            lapse_ratio * m_sinh * m_cosh *
            (a_prof.dlapse - 2. * a_prof.lapse * a_prof.dlog_psi);
        K_LL[0][1] = K_LL[1][0] = K_xt * ny;
        K_LL[0][2] = K_LL[2][0] = K_xt * nz;
        K_LL[1][1] = K_LL[2][2] = 2. * lapse * m_sinh * nx * a_prof.dlog_psi;

        FOR(i, j) { out.K_UL[i][j] = K_LL[i][j] / out.gamma_LL[i][i]; }

        if (a_prof.A == 0. && a_prof.dA == 0.)
        {
            out.phi_Re = out.phi_Im = out.Pi_Re = out.Pi_Im = 0.;
        }
        else
        {
            const double x_lab = a_x[0] - m_position[0];
            const double phase = a_phase - a_prof.omega * x_lab * m_sinh;
            const double c = cos(phase), s = sin(phase);
            // Pi = -(1 / lapse) (time_part * i - grad_part) exp(i phase)
            const double time_part =
                a_prof.omega * a_prof.A * (m_cosh + shift_x * m_sinh);
            const double grad_part =
                nx * a_prof.dA * (m_sinh + shift_x * m_cosh);
            out.phi_Re = a_prof.A * c;
            out.phi_Im = a_prof.A * s;
            out.Pi_Re = (time_part * s + grad_part * c) / lapse;
            out.Pi_Im = (-time_part * c + grad_part * s) / lapse;
        }
        return out;
    }

  private:
    const std::array<double, CH_SPACEDIM> m_position;
    const double m_v, m_cosh, m_sinh;

    double gamma_xx(const IsotropicProfile &a_prof) const
    {
        return m_cosh * m_cosh * a_prof.psi4 -
               m_sinh * m_sinh * a_prof.lapse * a_prof.lapse;
    }

    std::array<double, CH_SPACEDIM>
    rest_coords(const std::array<double, CH_SPACEDIM> &a_x) const
    {
        return {m_cosh * (a_x[0] - m_position[0]), a_x[1] - m_position[1],
                a_x[2] - m_position[2]};
    }

    static double get_norm(const std::array<double, CH_SPACEDIM> &a_x)
    {
        // the floor only matters for a cell centred exactly on the object
        return std::max(
            sqrt(a_x[0] * a_x[0] + a_x[1] * a_x[1] + a_x[2] * a_x[2]), 1e-6);
    }
};

#endif /* BOOSTEDISOTROPICOBJECT_HPP_ */
