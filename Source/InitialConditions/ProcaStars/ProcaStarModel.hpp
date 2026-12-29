/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef PROCASTARMODEL_HPP_
#define PROCASTARMODEL_HPP_

#include "FieldStarModel.hpp"
#include "ProcaStarBoost.hpp"
#include "ProcaStarSolution.hpp"
#include <cmath>
#include <complex>

/*
 * A spherical Proca star for black hole-star initial data. Chombo-free. The
 * fields are in the order of ProcaField: Re X_i, Im X_i, Re E^i, Im E^i, X_phi,
 * Z.
 *
 * On conformally flat, maximal slices, with E^i = psi^-6 Ebar^i and
 * X_phi = psi^-6 Xbar_phi at fixed X_i, neither the Gauss constraint,
 *     d_i Ebar^i + mu^2 Xbar_phi = 0 ,
 * nor the momentum density,
 *     psi^6 S_i = F_ij Ebar^j + mu^2 Xbar_phi X_i ,
 * contain psi. The energy density is
 *     2 rho = |Ebar|^2 psi^-8 + F_ij F_ij psi^-8 / 2
 *             + mu^2 (|Xbar_phi|^2 psi^-12 + |X|^2 psi^-4) .
 *
 * On the slice t = T(x) of the static star A = e^{-i omega t} (f dt + i g dr),
 * the pullback of A and F, and the normal to first order in T, give
 *     X_i   = (f d_i T + i g n_i) e^{-i omega T} ,
 *     E_i   = (E / alpha) n_i e^{-i omega T} ,
 *     X_phi = -(f / alpha + i alpha g n^i d_i T) e^{-i omega T} .
 * These satisfy the Gauss constraint exactly (at O(T) due to the radial field
 * equation mu^2 alpha^2 g = -omega E), and their S_i is exactly linear in T.
 */
class ProcaStarModel
{
  public:
    using solution_t = ProcaStarSolution;

    static constexpr int num_fields = 16;

    //! Physical field = psi^-power times the conformal one
    static int conformal_power(const int a_field)
    {
        return a_field < 6 ? 0 : 6;
    }

    static double static_energy_density(const solution_t &a_sol,
                                        const double a_mu, const double a_r)
    {
        const double alpha = a_sol.get_lapse(a_r);
        const double psi4 = pow(a_sol.get_psi(a_r), 4);
        const double f = a_sol.get_f(a_r), g = a_sol.get_g(a_r),
                     E = a_sol.get_E(a_r);
        return 0.5 * (E * E / (alpha * alpha * psi4) +
                      a_mu * a_mu * (f * f / (alpha * alpha) + g * g / psi4));
    }

    //! Conformal fields and energy density of the star with rescaled
    //! coordinates, psi(x) = c psi_iso(c^2 x), on the slice t = T
    template <class slice_t>
    static FieldStarData compute_on_slice(const solution_t &a_sol,
                                          const double a_mu, const double a_c,
                                          const double (&a_x)[3],
                                          const slice_t &a_slice)
    {
        using cplx = std::complex<double>;
        const cplx I(0., 1.);
        const double c2 = a_c * a_c;
        const double x[3] = {c2 * a_x[0], c2 * a_x[1], c2 * a_x[2]};
        const double r =
            std::max(sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]), 1e-6);
        const double n[3] = {x[0] / r, x[1] / r, x[2] / r};
        const TimeSlice slice = a_slice(x);

        const double alpha = a_sol.get_lapse(r), psi = a_sol.get_psi(r);
        const double f = a_sol.get_f(r), g = a_sol.get_g(r), E = a_sol.get_E(r);
        const double n_dT =
            n[0] * slice.dT[0] + n[1] * slice.dT[1] + n[2] * slice.dT[2];
        const cplx phase = std::exp(-I * a_sol.omega * slice.T);

        const cplx Xphi = -pow(a_c * psi, 6) *
                          (f / alpha + I * alpha * pow(psi, -4) * g * n_dT) *
                          phase;
        FieldStarData out;
        double X2 = 0., E2 = 0., dT2 = 0.;
        for (int i = 0; i < 3; ++i)
        {
            const cplx X = c2 * (f * slice.dT[i] + I * g * n[i]) * phase;
            const cplx Ebar = c2 * c2 * psi * psi * E / alpha * n[i] * phase;
            out.fields[i] = X.real();
            out.fields[3 + i] = X.imag();
            out.fields[6 + i] = Ebar.real();
            out.fields[9 + i] = Ebar.imag();
            X2 += std::norm(X);
            E2 += std::norm(Ebar);
            dT2 += slice.dT[i] * slice.dT[i];
        }
        out.fields[12] = Xphi.real();
        out.fields[13] = Xphi.imag();
        out.fields[14] = out.fields[15] = 0.;

        // F_ij = -E (n_j d_i T - n_i d_j T) e^{-i omega T}
        const double B2 = pow(c2, 4) * E * E * (dT2 - n_dT * n_dT);
        out.rho_12 = 0.5 * a_mu * a_mu * std::norm(Xphi);
        out.rho_8 = 0.5 * (E2 + B2);
        out.rho_4 = 0.5 * a_mu * a_mu * X2;
        return out;
    }

    //! Exact boost with velocity v along x. a_x is relative to the star.
    static BoostedFieldStar boost(const solution_t &a_sol,
                                  const double (&a_x)[3], const double a_v)
    {
        const auto star =
            boosted_proca_star(a_sol, a_x[0], a_x[1], a_x[2], -atanh(a_v), 0.);
        BoostedFieldStar out;
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                out.gamma[i][j] = star.gLL[i][j];
                out.K[i][j] = star.KLL[i][j];
            }
            out.fields[i] = star.X[i].real();
            out.fields[3 + i] = star.X[i].imag();
            out.fields[6 + i] = star.E[i].real();
            out.fields[9 + i] = star.E[i].imag();
        }
        out.fields[12] = star.Xphi.real();
        out.fields[13] = star.Xphi.imag();
        out.fields[14] = out.fields[15] = 0.;
        return out;
    }
};

#endif /* PROCASTARMODEL_HPP_ */
