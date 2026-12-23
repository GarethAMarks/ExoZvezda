/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SCREENEDPUNCTURE_HPP_
#define SCREENEDPUNCTURE_HPP_

#include "REAL.H"
#include "RealVect.H"
#include <algorithm>
#include <array>
#include <cmath>

#include "UsingNamespace.H"

/*
 * Conformal factor of a puncture that vanishes identically around a star.
 *
 * For the CTTK method the conformal factor psi is prescribed and the
 * Hamiltonian constraint is solved for K,
 *
 *     K^2 psi^5 / 12 = Lap psi + 2 pi rho psi^5 + Abar^2 psi^-7 / 8 ,
 *
 * so any psi that is to work without help from the other terms has to be the
 * isolated star plus a function delta with Lap delta >= 0. For delta = 0
 * within a distance R of the star and a puncture of mass m at a distance D > R,
 * such a function is the potential of a point charge outside a grounded
 * conducting sphere,
 *
 *     delta_R = m/2 [ 1 / |x - x_BH| - (R / D) / |x - x_image| ] ,  r > R ,
 *
 * with x_image at a distance R^2 / D from the star. Its Laplacian is a positive
 * surface layer on r = R. Averaging delta_R over R1 < R < R2 with a smooth
 * weight w(R) gives a smooth function with
 *
 *     Lap delta = w(r) (m / 2) (D^2 - r^2) / (r |x - x_BH|^3) >= 0 ,
 *
 * for R2 < D, which vanishes for r < R1 and is harmonic for r > R2.
 *
 * Here delta = m / (2 |x - x_BH|) - screening(x).
 */
class ScreenedPuncture
{
  public:
    ScreenedPuncture() = default;
    ScreenedPuncture(const RealVect &a_star, const RealVect &a_bh,
                     const Real a_inner_radius, const Real a_outer_radius)
        : m_star(a_star), m_offset(a_bh - a_star),
          m_distance(m_offset.vectorLength()), m_inner(a_inner_radius),
          m_outer(a_outer_radius)
    {
    }

    //! Screening function divided by the mass of the puncture
    Real screening(const RealVect &a_loc) const
    {
        const RealVect x = a_loc - m_star;
        const Real r = x.vectorLength();
        Real enclosed = 0., image = 0.;
        const Real top = std::min(r, m_outer);
        if (r > m_inner)
        {
            // 16-point Gauss-Legendre rule in the radius of the sphere, exact
            // for the weight itself
            static const std::array<Real, 8> node = {
                0.0950125098376374, 0.2816035507792589, 0.4580167776572274,
                0.6178762444026438, 0.7554044083550030, 0.8656312023878318,
                0.9445750230732326, 0.9894009349916499};
            static const std::array<Real, 8> node_weight = {
                0.1894506104550685, 0.1826034150449236, 0.1691565193950025,
                0.1495959888165767, 0.1246289712555339, 0.0951585116824928,
                0.0622535239386479, 0.0271524594117541};
            const Real half = 0.5 * (top - m_inner);
            for (int i = 0; i < 16; ++i)
            {
                const Real R =
                    m_inner + half * (1. + (i < 8 ? -1. : 1.) * node[i % 8]);
                const Real dw = half * node_weight[i % 8] * weight(R);
                const Real image_position = R * R / (m_distance * m_distance);
                RealVect y = m_offset;
                y *= -image_position;
                y += x;
                enclosed += dw;
                image += dw * R / m_distance / y.vectorLength();
            }
        }
        Real out = 0.5 * image;
        if (r < m_outer)
            out += 0.5 * (1. - enclosed) / (x - m_offset).vectorLength();
        return out;
    }

    //! sqrt(12 Lap delta) for a puncture of unit mass
    Real shell(const RealVect &a_loc) const
    {
        const RealVect x = a_loc - m_star;
        const Real r = x.vectorLength();
        if (r <= m_inner || r >= m_outer)
            return 0.;
        const Real s = (x - m_offset).vectorLength();
        return sqrt(12. * weight(r) * 0.5 * (m_distance * m_distance - r * r) /
                    (r * s * s * s));
    }

  private:
    RealVect m_star, m_offset;
    Real m_distance, m_inner, m_outer;

    //! Unit integral, and a square root that is three times differentiable
    Real weight(const Real a_R) const
    {
        const Real s = (a_R - m_inner) / (m_outer - m_inner);
        return 12012. * pow(s * (1. - s), 6) / (m_outer - m_inner);
    }
};

#endif /* SCREENEDPUNCTURE_HPP_ */
