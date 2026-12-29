/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOWENYORKFIELDSTAR_HPP_
#define BOWENYORKFIELDSTAR_HPP_

#include "FieldStarModel.hpp"
#include <algorithm>
#include <cmath>
#include <vector>

/*
 * Free data for a Proca or Dirac star with linear momentum P along x, for
 * conformally flat and maximally sliced initial data. This is BOOSTED of
 * Examples/BHBSBowenYork/BowenYorkStar.hpp for other matter: the static star on
 * the slice t = T(x), where linearised maximal slicing requires
 *     D_i (alpha^2 D^i T) = 0 ,   T -> -v x ,
 * and
 *     K_ij = -(alpha D_i D_j T + 2 D_(i alpha D_j) T) .
 * T and K_ij only contain the metric of the star, so they are the same for any
 * matter; model_t supplies the fields on the slice. The star is evaluated at
 * rescaled coordinates, psi(x) = c psi_iso(c^2 x). Chombo-free.
 */
template <class model_t> class BowenYorkFieldStar
{
  public:
    using solution_t = typename model_t::solution_t;

    struct Data
    {
        FieldStarData matter;
        double Abar[3][3];
        double psi;           //!< c psi_iso - c
        double laplacian_psi; //!< flat Laplacian of c psi_iso
    };

    //! a_solution must be solved already
    void initialise(const solution_t &a_solution, const double a_mu,
                    const double a_momentum, const double a_max_radius)
    {
        m_sol = a_solution;
        m_mu = a_mu;
        m_momentum = a_momentum;
        tabulate(a_max_radius);
    }

    void set_scale(const double a_scale) { m_scale = a_scale; }
    double get_scale() const { return m_scale; }
    //! Conformal factor of the isolated star at its centre
    double get_central_psi() const { return m_sol.get_psi(0.); }
    const solution_t &get_solution() const { return m_sol; }
    //! P / v, which is the ADM mass up to numerical error
    double get_momentum_per_velocity() const { return m_momentum_per_velocity; }

    //! a_x is relative to the centre of the star
    Data compute(const double (&a_x)[3]) const
    {
        const double c2 = m_scale * m_scale;
        const double c6 = c2 * c2 * c2;
        const double x[3] = {c2 * a_x[0], c2 * a_x[1], c2 * a_x[2]};
        const double r = get_radius(x);
        const double v = m_momentum / (m_momentum_per_velocity * c2);

        Data out;
        const double psi = m_sol.get_psi(r);
        out.psi = m_scale * (psi - 1.);
        // Hamiltonian constraint of the static star
        out.laplacian_psi = -2. * M_PI * c6 / m_scale * pow(psi, 5) *
                            model_t::static_energy_density(m_sol, m_mu, r);
        compute_Abar(out.Abar, x, v);
        for (auto &row : out.Abar)
            for (auto &component : row)
                component *= c6;

        out.matter = model_t::compute_on_slice(m_sol, m_mu, m_scale, a_x,
                                               [&](const double(&a_y)[3])
                                               { return get_slice(a_y, v); });
        return out;
    }

  private:
    solution_t m_sol;
    double m_mu = 1., m_momentum = 0., m_scale = 1.;
    double m_momentum_per_velocity = 1.;

    static constexpr double m_dr = 0.005;
    std::vector<double> m_q, m_dq; // T = -v x q(r)

    static double get_radius(const double (&a_x)[3])
    {
        return std::max(
            sqrt(a_x[0] * a_x[0] + a_x[1] * a_x[1] + a_x[2] * a_x[2]), 1e-6);
    }

    TimeSlice get_slice(const double (&a_x)[3], const double a_v) const
    {
        const double r = get_radius(a_x);
        const double q = interpolate(m_q, r), dq = interpolate(m_dq, r);
        TimeSlice out;
        out.T = -a_v * a_x[0] * q;
        for (int i = 0; i < 3; ++i)
            out.dT[i] = -a_v * ((i == 0 ? q : 0.) + a_x[0] * dq * a_x[i] / r);
        return out;
    }

    //! psi^2 K_ij, without the rescaling
    void compute_Abar(double (&a_out)[3][3], const double (&a_x)[3],
                      const double a_v) const
    {
        const double r = get_radius(a_x);
        const double n[3] = {a_x[0] / r, a_x[1] / r, a_x[2] / r};
        const double lapse = m_sol.get_lapse(r), dlapse = m_sol.get_dlapse(r);
        const double psi = m_sol.get_psi(r);
        const double dlog_psi = m_sol.get_dpsi(r) / psi;
        const double rt = std::max(r, m_dr);
        const double q = interpolate(m_q, r), dq = interpolate(m_dq, r);
        const double L = log_derivative(r);
        const double ddq = -(4. / rt + L) * dq - L * q / rt;

        const TimeSlice slice = get_slice(a_x, a_v);
        const double n_dT =
            n[0] * slice.dT[0] + n[1] * slice.dT[1] + n[2] * slice.dT[2];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const double d_ij = i == j, d_i0 = i == 0, d_j0 = j == 0;
                const double d2T =
                    -a_v * ((d_i0 * n[j] + d_j0 * n[i]) * dq +
                            a_x[0] * (ddq * n[i] * n[j] +
                                      dq / r * (d_ij - n[i] * n[j])));
                const double n_sym = n[i] * slice.dT[j] + n[j] * slice.dT[i];
                const double DDT = d2T - 2. * dlog_psi * (n_sym - d_ij * n_dT);
                a_out[i][j] = -psi * psi * (lapse * DDT + dlapse * n_sym);
            }
    }

    //! d log(psi^2 lapse^2) / dr
    double log_derivative(const double a_r) const
    {
        return 2. * (m_sol.get_dpsi(a_r) / m_sol.get_psi(a_r) +
                     m_sol.get_dlapse(a_r) / m_sol.get_lapse(a_r));
    }

    //! Cubic Lagrange interpolation
    static double interpolate(const std::vector<double> &a_table,
                              const double a_r)
    {
        const int n = a_table.size();
        const int i = std::min(std::max(int(a_r / m_dr) - 1, 0), n - 4);
        const double s = a_r / m_dr - i;
        return -a_table[i] * (s - 1.) * (s - 2.) * (s - 3.) / 6. +
               a_table[i + 1] * s * (s - 2.) * (s - 3.) / 2. -
               a_table[i + 2] * s * (s - 1.) * (s - 3.) / 2. +
               a_table[i + 3] * s * (s - 1.) * (s - 2.) / 6.;
    }

    void tabulate(const double a_max_radius)
    {
        const int n = int(a_max_radius / m_dr);
        m_q.resize(n);
        m_dq.resize(n);

        // q'' = -(4 / r + L) q' - L q / r, regular at r = 0. RK4, with a series
        // for the first step, where 4 / r is stiff.
        const double L_slope = log_derivative(m_dr) / m_dr;
        auto ddq = [&](const double r, const double q, const double dq)
        {
            const double L = log_derivative(r);
            return -(4. / r + L) * dq - L * q / r;
        };
        m_q[0] = 1.;
        m_dq[0] = 0.;
        m_q[1] = 1. - L_slope * m_dr * m_dr / 10.;
        m_dq[1] = -L_slope * m_dr / 5.;
        for (int i = 1; i < n - 1; ++i)
        {
            const double r = i * m_dr, h = m_dr;
            const double q = m_q[i], p = m_dq[i];
            const double a1 = ddq(r, q, p);
            const double p2 = p + h / 2 * a1;
            const double a2 = ddq(r + h / 2, q + h / 2 * p, p2);
            const double p3 = p + h / 2 * a2;
            const double a3 = ddq(r + h / 2, q + h / 2 * p2, p3);
            const double p4 = p + h * a3;
            const double a4 = ddq(r + h, q + h * p3, p4);
            m_q[i + 1] = q + h / 6. * (p + 2. * p2 + 2. * p3 + p4);
            m_dq[i + 1] = p + h / 6. * (a1 + 2. * a2 + 2. * a3 + a4);
        }
        // T -> -v (x + constant n_x), so d(r q)/dr -> 1
        const double norm = m_q[n - 1] + (n - 1) * m_dr * m_dq[n - 1];
        for (int i = 0; i < n; ++i)
        {
            m_q[i] /= norm;
            m_dq[i] /= norm;
        }

        // Momentum from the surface integral of Abar_xj n_j / 8 pi, for v = 1.
        // The integrand is a quadratic in cos(theta), so Simpson is exact.
        const double r = 0.9 * a_max_radius;
        double integral = 0.;
        for (int k = 0; k < 3; ++k)
        {
            const double mu = k - 1.;
            const double x[3] = {r * mu, r * sqrt(1. - mu * mu), 0.};
            double Abar[3][3];
            compute_Abar(Abar, x, 1.);
            integral += (k == 1 ? 4. : 1.) / 3. *
                        (Abar[0][0] * x[0] + Abar[0][1] * x[1]) / r;
        }
        m_momentum_per_velocity = 2. * M_PI * r * r * integral / (8. * M_PI);
    }
};

#endif /* BOWENYORKFIELDSTAR_HPP_ */
