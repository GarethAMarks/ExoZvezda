/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOWENYORKSTAR_HPP_
#define BOWENYORKSTAR_HPP_

#include "BosonStarParams.hpp"
#include "ComplexPotential.hpp"
#include "DimensionDefinitions.hpp"
#include "REAL.H"
#include "RealVect.H"
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"
#include "parstream.H"
#include <algorithm>
#include <cmath>
#include <vector>

#include "UsingNamespace.H"

#include "BosonStarSolver.hpp"

/*
 * Free data for a boson star with linear momentum P along x, for conformally
 * flat and maximally sliced (K = 0) initial data
 *
 *     gamma_ij = psi^4 delta_ij ,   K_ij = psi^-2 Abar_ij ,
 *     phi ,   Pi = psi^-6 Pibar .
 *
 * The momentum constraint, d_j Abar_ij = 8 pi Re(Pibar^* d_i phi), then does
 * not contain psi, and both prescriptions below solve it in closed form:
 *
 *  PHASE    https://arxiv.org/abs/2607.09494. The momentum is carried by a
 * plane wave, phi = A(r) exp(-i k x) with k = P / Q and Q the Noether charge.
 *           The amplitude |phi| is initially at rest.
 *
 *  BOOSTED  the static star seen on a tilted maximal slice, i.e. a boost to
 *           first order in the velocity. If t' = T(x) is the slice in the rest
 *           frame of the star, linearised maximal slicing requires
 *               D_i (alpha^2 D^i T) = 0 ,   T -> -v x ,
 *           after which
 *               K_ij = -(alpha D_i D_j T + 2 D_(i alpha D_j) T) ,
 *               phi  = A exp(i omega T) ,
 *               Pi   = -(i omega A / alpha + alpha D^i T d_i A) exp(i omega T).
 *           The spatial metric does not change at this order.
 *
 * Both are linear in P in every product that enters the momentum constraint, so
 * neither leaves an O(P^2) residual there.
 *
 * All of this can be evaluated on a star with rescaled coordinates,
 * psi(r) = c psi_iso(c^2 r). This is isometric to the isolated star and is its
 * equilibrium when a companion adds c - 1 to psi at its position.
 */
class BowenYorkStar
{
  public:
    enum Prescription
    {
        PHASE = 0,
        BOOSTED = 1
    };

    struct Data
    {
        Tensor<2, Real> Abar;
        Real phi_Re, phi_Im;
        Real Pibar_Re, Pibar_Im;
        Real dphi2;         //!< flat |d_i phi|^2
        Real psi;           //!< c psi_iso - c
        Real laplacian_psi; //!< flat Laplacian of c psi_iso
    };

    BowenYorkStar(const BosonStar_params_t &a_star_params,
                  const ComplexPotential::params_t &a_potential_params,
                  const int a_prescription, const Real a_momentum,
                  const RealVect &a_position, const Real a_max_radius)
        : m_potential_params(a_potential_params),
          m_prescription(a_prescription), m_momentum(a_momentum),
          m_position(a_position)
    {
        m_solver.set_initialcondition_params(a_star_params, a_potential_params,
                                             a_max_radius);
        m_solver.main();
        m_mass = m_solver.boson_mass[a_star_params.gridpoints - 1];
        tabulate(a_max_radius);
        pout() << "Star: mass = " << m_mass << ", Noether charge = " << m_charge
               << ", frequency = " << m_solver.get_BSfrequency()
               << ", momentum / velocity = " << m_momentum_per_velocity << endl;
    }

    void set_scale(const Real a_scale) { m_scale = a_scale; }
    Real get_scale() const { return m_scale; }
    //! Conformal factor of the isolated star at its centre
    Real get_central_psi() const { return get_profile(0.).psi; }
    Real get_mass() const { return m_mass; }
    const RealVect &get_position() const { return m_position; }

    Real potential(const Real a_mod_phi) const
    {
        Vars<Real> vars{a_mod_phi, 0.};
        Real V, dV;
        ComplexPotential(m_potential_params).compute_potential(V, dV, vars);
        return V;
    }

    Data compute(const RealVect &a_loc) const
    {
        const Real c2 = m_scale * m_scale;
        const Real c6 = c2 * c2 * c2;
        RealVect x = a_loc - m_position;
        x *= c2;
        const Real r = std::max(Real(x.vectorLength()), 1e-6);
        const Tensor<1, Real> n = {x[0] / r, x[1] / r, x[2] / r};

        const Profile s = get_profile(r);
        const Real omega = m_solver.get_BSfrequency();
        const Real psi6 = pow(s.psi, 6);

        Data out;
        out.psi = m_scale * (s.psi - 1.);
        // Hamiltonian constraint of the static star
        const Real rho_static =
            0.5 * (pow(omega * s.A / s.lapse, 2) + s.dA * s.dA / pow(s.psi, 4) +
                   potential(s.A));
        out.laplacian_psi =
            -2. * M_PI * c6 / m_scale * pow(s.psi, 5) * rho_static;

        Real phase;
        Tensor<1, Real> dphase; // with respect to the rescaled coordinates
        Real Pi_radial = 0.;    // part of Pi in phase with phi

        if (m_prescription == PHASE)
        {
            const Real P = m_momentum / c2;
            const Real k = P / m_charge;
            phase = -k * x[0];
            dphase = {-k, 0., 0.};

            const Real q = interpolate(m_partial_charge, r);
            const Real q2 = interpolate(m_partial_moment, r);
            const Real f1 = 1.5 * q / (r * r), f2 = 3. * q2 / pow(r, 4);
            FOR2(i, j)
            {
                using TensorAlgebra::delta;
                const Real sym = P * (delta(i, 0) * n[j] + delta(j, 0) * n[i]);
                out.Abar[i][j] =
                    c6 *
                    (f1 * (sym - (delta(i, j) - n[i] * n[j]) * P * n[0]) +
                     f2 * (sym + (delta(i, j) - 5. * n[i] * n[j]) * P * n[0]));
            }
        }
        else
        {
            const Real v = m_momentum / (m_momentum_per_velocity * c2);
            const Real rt = std::max(r, m_dr);
            const Real q = interpolate(m_q, r), dq = interpolate(m_dq, r);
            const Real L = log_derivative(s);
            const Real ddq = -(4. / rt + L) * dq - L * q / rt;

            Tensor<1, Real> dT;
            Real n_dT = 0.;
            FOR1(i)
            {
                dT[i] =
                    -v * (TensorAlgebra::delta(i, 0) * q + x[0] * dq * n[i]);
                n_dT += n[i] * dT[i];
                dphase[i] = omega * dT[i];
            }
            phase = -omega * v * x[0] * q;
            Pi_radial = -s.lapse / pow(s.psi, 4) * n_dT * s.dA;

            FOR2(i, j)
            {
                using TensorAlgebra::delta;
                const Real d2T =
                    -v * ((delta(i, 0) * n[j] + delta(j, 0) * n[i]) * dq +
                          x[0] * (ddq * n[i] * n[j] +
                                  dq / r * (delta(i, j) - n[i] * n[j])));
                const Real n_sym = n[i] * dT[j] + n[j] * dT[i];
                const Real DDT =
                    d2T - 2. * s.dlog_psi * (n_sym - delta(i, j) * n_dT);
                out.Abar[i][j] =
                    -c6 * s.psi * s.psi * (s.lapse * DDT + s.dlapse * n_sym);
            }
        }

        const Real cp = cos(phase), sp = sin(phase);
        const Real Pi_time = -omega * s.A / s.lapse;
        out.phi_Re = s.A * cp;
        out.phi_Im = s.A * sp;
        out.Pibar_Re = c6 * psi6 * (Pi_radial * cp - Pi_time * sp);
        out.Pibar_Im = c6 * psi6 * (Pi_radial * sp + Pi_time * cp);
        Real dphase2 = 0.;
        FOR1(i) { dphase2 += dphase[i] * dphase[i]; }
        out.dphi2 = c2 * c2 * (s.dA * s.dA + s.A * s.A * dphase2);
        return out;
    }

  private:
    template <class data_t> struct Vars
    {
        data_t phi_Re, phi_Im;
    };

    struct Profile
    {
        Real lapse, dlapse, psi, dlog_psi, A, dA;
    };

    const ComplexPotential::params_t m_potential_params;
    const int m_prescription;
    const Real m_momentum;
    const RealVect m_position;
    BosonStarSolver m_solver;

    Real m_scale = 1.;
    Real m_mass, m_charge, m_momentum_per_velocity;

    // Radial tables at r = i m_dr
    static constexpr Real m_dr = 0.005;
    std::vector<Real> m_q, m_dq;                          // T = -v x q(r)
    std::vector<Real> m_partial_charge, m_partial_moment; // Eqs. (14) and (15)
                                                          // of 2607.09494

    // NB BosonStarSolver's psi is the square of the conformal factor
    Profile get_profile(const Real a_r) const
    {
        const Real psi2 = m_solver.get_psi_interp(a_r);
        return {m_solver.get_lapse_interp(a_r),
                m_solver.get_dlapse_interp(a_r),
                sqrt(psi2),
                0.5 * m_solver.get_dpsi_interp(a_r) / psi2,
                m_solver.get_A_interp(a_r),
                m_solver.get_dA_interp(a_r)};
    }

    //! d log(psi^2 lapse^2) / dr
    static Real log_derivative(const Profile &s)
    {
        return 2. * (s.dlog_psi + s.dlapse / s.lapse);
    }

    //! Cubic Lagrange interpolation
    static Real interpolate(const std::vector<Real> &a_table, const Real a_r)
    {
        const int n = a_table.size();
        const int i = std::min(std::max(int(a_r / m_dr) - 1, 0), n - 4);
        const Real s = a_r / m_dr - i;
        return -a_table[i] * (s - 1.) * (s - 2.) * (s - 3.) / 6. +
               a_table[i + 1] * s * (s - 2.) * (s - 3.) / 2. -
               a_table[i + 2] * s * (s - 1.) * (s - 3.) / 2. +
               a_table[i + 3] * s * (s - 1.) * (s - 2.) / 6.;
    }

    void tabulate(const Real a_max_radius)
    {
        const int n = int(a_max_radius / m_dr);
        m_q.resize(n);
        m_dq.resize(n);
        m_partial_charge.resize(n);
        m_partial_moment.resize(n);

        // q'' = -(4 / r + L) q' - L q / r, regular at r = 0. RK4.
        const Real eps = 1e-3 * m_dr;
        const Real L_slope = log_derivative(get_profile(eps)) / eps;
        auto ddq = [&](const Real r, const Real q, const Real dq)
        {
            if (r < eps)
                return -L_slope / 5.;
            const Real L = log_derivative(get_profile(r));
            return -(4. / r + L) * dq - L * q / r;
        };
        m_q[0] = 1.;
        m_dq[0] = 0.;
        // Series for the first step, where 4 / r is stiff
        m_q[1] = 1. - L_slope * m_dr * m_dr / 10.;
        m_dq[1] = -L_slope * m_dr / 5.;
        for (int i = 1; i < n - 1; ++i)
        {
            const Real r = i * m_dr, h = m_dr;
            const Real q = m_q[i], p = m_dq[i];
            const Real a1 = ddq(r, q, p);
            const Real a2 = ddq(r + h / 2, q + h / 2 * p, p + h / 2 * a1);
            const Real p2 = p + h / 2 * a1, p3 = p + h / 2 * a2;
            const Real a3 = ddq(r + h / 2, q + h / 2 * p2, p3);
            const Real p4 = p + h * a3;
            const Real a4 = ddq(r + h, q + h * p3, p4);
            m_q[i + 1] = q + h / 6. * (p + 2. * p2 + 2. * p3 + p4);
            m_dq[i + 1] = p + h / 6. * (a1 + 2. * a2 + 2. * a3 + a4);
        }
        // T -> -v (x + constant n_x), so d(r q)/dr -> 1
        const Real norm = m_q[n - 1] + (n - 1) * m_dr * m_dq[n - 1];
        for (int i = 0; i < n; ++i)
        {
            m_q[i] /= norm;
            m_dq[i] /= norm;
        }

        // Charge, its radial moments and the momentum of the boosted star
        // (trapezium rule)
        const Real omega = m_solver.get_BSfrequency();
        Real charge = 0., moment = 0., momentum = 0.;
        Real charge_old = 0., moment_old = 0., momentum_old = 0.;
        for (int i = 0; i < n; ++i)
        {
            const Real r = i * m_dr;
            const Profile s = get_profile(r);
            const Real sigma = omega * s.A * s.A * pow(s.psi, 6) / s.lapse;
            const Real charge_new = 4. * M_PI * sigma * r * r;
            const Real moment_new = 2. * M_PI / 3. * sigma * pow(r, 4);
            const Real S = omega * sigma * (m_q[i] + r * m_dq[i] / 3.) +
                           s.lapse * pow(s.psi, 2) * s.dA * s.dA *
                               (m_q[i] + r * m_dq[i]) / 3.;
            const Real momentum_new = 4. * M_PI * S * r * r;
            if (i > 0)
            {
                charge += 0.5 * m_dr * (charge_old + charge_new);
                moment += 0.5 * m_dr * (moment_old + moment_new);
                momentum += 0.5 * m_dr * (momentum_old + momentum_new);
            }
            m_partial_charge[i] = charge;
            m_partial_moment[i] = moment;
            charge_old = charge_new;
            moment_old = moment_new;
            momentum_old = momentum_new;
        }
        for (int i = 0; i < n; ++i)
        {
            m_partial_charge[i] /= charge;
            m_partial_moment[i] /= charge;
        }
        m_charge = charge;
        m_momentum_per_velocity = momentum;
    }
};

#endif /* BOWENYORKSTAR_HPP_ */
