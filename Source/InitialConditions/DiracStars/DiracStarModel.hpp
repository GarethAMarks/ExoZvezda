/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef DIRACSTARMODEL_HPP_
#define DIRACSTARMODEL_HPP_

#include "DiracStarHelperFunction.hpp"
#include "DiracStarSolution.hpp"
#include "FieldStarModel.hpp"
#include <cmath>
#include <complex>

/*
 * A spherical Dirac star (two spinors) for black hole-star initial data.
 * Chombo-free. The fields are the 8 combinations D of DiracField, (Re, Im)
 * each, in the order e, x, y, z, xy, yz, xz, xyz.
 *
 * On conformally flat, maximal slices the spinor psi_D = psi^-3 chi, with
 * components in the triad e_a = psi^-2 d_a, has
 *     psi^6 S_i = Im(chi^dag d_i chi) + curl(chi^dag Sigma chi)_i / 4 (up to
 *                 signs) ,
 *     rho = psi^-8 Re(-i chi^dag alpha^a d_a chi) + psi^-6 mu chi^dag beta chi
 * , summed over the two spinors. S_i does not contain psi, as the stress tensor
 * (up to its trace) is conformally covariant, nor do S_i and rho contain the
 * tracefree part of K_ij.
 *
 * On the slice t = T(x) of the static star the spinor gets its phase and the
 * local boost between the two normals, eta_a = alpha psi^-2 d_a T, here to
 * first order, psi_D = N (1 - eta_a alpha^a / 2) e^{-i omega T} psi_static , N
 * = (1 + eta^2 / 4)^(-1/2) . N keeps the number density that of the static
 * star. S_i then is linear in T up to a cubic term, the only part of the
 * constraints that is not solved (4e-5 of S_x for v = 0.1 and A(0) = 0.2; 1e-3
 * without N). There is no quadratic term because S_i is odd under time
 * reversal, T -> -T.
 */
class DiracStarModel
{
  public:
    using solution_t = DiracStarSolution;
    using cplx = std::complex<double>;

    static constexpr int num_fields = 16;

    static int conformal_power(const int) { return 3; }

    static double static_energy_density(const solution_t &a_sol, const double,
                                        const double a_r)
    {
        const double f = a_sol.get_f(a_r), g = a_sol.get_g(a_r);
        return a_sol.omega / a_sol.get_lapse(a_r) * (f * f + g * g) /
               (2. * M_PI);
    }

    template <class slice_t>
    static FieldStarData compute_on_slice(const solution_t &a_sol,
                                          const double a_mu, const double a_c,
                                          const double (&a_x)[3],
                                          const slice_t &a_slice)
    {
        const double c2 = a_c * a_c;
        const double x[3] = {c2 * a_x[0], c2 * a_x[1], c2 * a_x[2]};

        const Spinors chi = compute_chi(a_sol, x, a_slice);
        const double c3 = a_c * c2;
        FieldStarData out;
        to_grid_combinations(out.fields, chi);
        for (auto &field : out.fields)
            field *= c3;

        // Re(-i chi^dag alpha^a d_a chi), with fourth-order differences of the
        // analytic fields
        constexpr double h = 0.05;
        double kinetic = 0.;
        for (int dir = 0; dir < 3; ++dir)
        {
            Spinors d_chi{};
            for (const auto &stencil : {std::pair<int, double>{-2, 1. / 12.},
                                        {-1, -2. / 3.},
                                        {1, 2. / 3.},
                                        {2, -1. / 12.}})
            {
                double y[3] = {x[0], x[1], x[2]};
                y[dir] += stencil.first * h;
                const Spinors chi_y = compute_chi(a_sol, y, a_slice);
                for (int s = 0; s < 2; ++s)
                    for (int c = 0; c < 4; ++c)
                        d_chi[s][c] += stencil.second / h * chi_y[s][c];
            }
            for (int s = 0; s < 2; ++s)
            {
                const Spinor a_d_chi = apply_alpha(dir, d_chi[s]);
                for (int c = 0; c < 4; ++c)
                    kinetic += (std::conj(chi[s][c]) * a_d_chi[c]).imag();
            }
        }
        double scalar = 0.;
        for (int s = 0; s < 2; ++s)
            for (int c = 0; c < 4; ++c)
                scalar += (c < 2 ? 1. : -1.) * std::norm(chi[s][c]);

        const double c6 = c3 * c3;
        out.rho_8 = c6 * c2 * kinetic;
        out.rho_6 = c6 * a_mu * scalar;
        return out;
    }

    static BoostedFieldStar boost(const solution_t &a_sol,
                                  const double (&a_x)[3], const double a_v)
    {
        const auto star = DiracStarHelperFunction().compute_star_vars(
            a_x[0], a_x[1], a_x[2], -atanh(a_v), 0., 0., a_sol, 0.);
        BoostedFieldStar out;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                out.gamma[i][j] = star.gLL[i][j];
                out.K[i][j] = star.KLL[i][j];
            }
        for (int k = 0; k < 8; ++k)
        {
            out.fields[2 * k] = star.D_Re[k];
            out.fields[2 * k + 1] = star.D_Im[k];
        }
        return out;
    }

  private:
    using Spinor = std::array<cplx, 4>;
    using Spinors = std::array<Spinor, 2>;

    //! alpha^a = [[0, sigma_a], [sigma_a, 0]]
    static Spinor apply_alpha(const int a_dir, const Spinor &a_p)
    {
        const cplx I(0., 1.);
        Spinor out;
        for (int block = 0; block < 2; ++block)
        {
            const cplx u = a_p[2 - 2 * block], d = a_p[3 - 2 * block];
            const int b = 2 * block;
            if (a_dir == 0)
            {
                out[b] = d;
                out[b + 1] = u;
            }
            else if (a_dir == 1)
            {
                out[b] = -I * d;
                out[b + 1] = I * u;
            }
            else
            {
                out[b] = u;
                out[b + 1] = -d;
            }
        }
        return out;
    }

    //! psi^3 psi_D on the slice, for the star without rescaling
    template <class slice_t>
    static Spinors compute_chi(const solution_t &a_sol, const double (&a_x)[3],
                               const slice_t &a_slice)
    {
        const cplx I(0., 1.);
        const double r = std::max(
            sqrt(a_x[0] * a_x[0] + a_x[1] * a_x[1] + a_x[2] * a_x[2]), 1e-6);
        const double nx = a_x[0] / r, ny = a_x[1] / r, nz = a_x[2] / r;
        const TimeSlice slice = a_slice(a_x);
        const double psi = a_sol.get_psi(r);
        const double g = a_sol.get_g(r), f = a_sol.get_f(r);

        Spinors out;
        out[0] = {g, 0., -I * f * nz, -I * f * cplx(nx, ny)};
        out[1] = {0., g, -I * f * cplx(nx, -ny), I * f * nz};
        const cplx factor = pow(psi, 3) / sqrt(4. * M_PI) *
                            std::exp(-I * a_sol.omega * slice.T);
        const double half_boost = 0.5 * a_sol.get_lapse(r) / (psi * psi);
        const double dT2 = slice.dT[0] * slice.dT[0] +
                           slice.dT[1] * slice.dT[1] +
                           slice.dT[2] * slice.dT[2];
        const double norm = 1. / sqrt(1. + half_boost * half_boost * dT2);
        for (auto &p : out)
        {
            const Spinor rest = p;
            for (int dir = 0; dir < 3; ++dir)
            {
                const Spinor a_p = apply_alpha(dir, rest);
                for (int c = 0; c < 4; ++c)
                    p[c] -= half_boost * slice.dT[dir] * a_p[c];
            }
            for (auto &component : p)
                component *= norm * factor;
        }
        return out;
    }

    //! See DiracField.hpp
    static void to_grid_combinations(std::array<double, 16> &a_out,
                                     const Spinors &a_chi)
    {
        const Spinor &A = a_chi[0], &B = a_chi[1];
        const cplx D[8] = {A[0] + B[1], A[3] + B[2], A[3] - B[2], A[2] - B[3],
                           A[0] - B[1], A[1] + B[0], A[1] - B[0], A[2] + B[3]};
        for (int k = 0; k < 8; ++k)
        {
            a_out[2 * k] = D[k].real() / sqrt(2.);
            a_out[2 * k + 1] = D[k].imag() / sqrt(2.);
        }
    }
};

#endif /* DIRACSTARMODEL_HPP_ */
