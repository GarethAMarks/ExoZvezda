/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef ROTATINGSTARMATTER_HPP_
#define ROTATINGSTARMATTER_HPP_

#include "../../BHBSRestFrame/Solver/ScreenedPuncture.hpp"
#include "ComplexPotential.hpp"
#include "ConformalGeometry.hpp"
#include "EMTensor.hpp"
#include "FArrayBox.H"
#include "GRParmParse.hpp"
#include "Grids.hpp"
#include "LevelData.H"
#include "MultigridVariables.hpp"
#include "PsiAndAijFunctions.hpp"
#include "RotatingBosonStar.hpp"
#include "parstream.H"

/*
 * Matter class for GRTresna: the free data of a black hole and a rotating boson
 * star, for conformal transverse-traceless data on a conformal metric h_ij,
 *
 *     gamma_ij = psi^4 h_ij ,
 *     K_ij     = psi^-2 Abar_ij + gamma_ij K / 3 ,
 *     Pi       = psi^-6 Pibar .
 *
 * With conformal_metric = 1, h_ij, Abar_ij, K, phi and Pibar are those of the
 * star, which then solves the constraints on its own. Closer to the black
 * hole,
 *
 *     h_ij -> delta_ij + w (h_ij - delta_ij) ,   K -> w K ,
 *
 * where w falls from 1 to 0 between window_inner_radius and window_outer_radius
 * of the star's centre, so the puncture sits on a flat conformal metric.
 *
 * With conformal_metric = 0, h_ij = delta_ij and K = 0 everywhere. The star
 * keeps its scalar field, Pibar and the trace-free part of its Abar_ij, but it
 * is no longer a solution.
 */
class RotatingStarMatter
{
  public:
    enum Rescale
    {
        NONE = 0,
        BARE_MASS = 1, // c = 1 + m_bare / (2 d)
        SOLVED = 2     // psi = c psi_isolated at the centre of the star
    };

    enum Prescription
    {
        PHASE = 0,  // star at rest, times a plane wave (arXiv:2607.09494)
        BOOSTED = 1 // Lorentz boost
    };

    struct params_t
    {
        std::string filename;
        int spin_sign;
        ComplexPotential::params_t potential;
        int conformal_metric;
        int prescription;
        Real momentum; // along x
        Real window_inner_radius, window_outer_radius;
        int rescale;
        bool pin_star;
        Real pin_inner_radius, pin_outer_radius;
        RealVect position; // relative to the grid centre
    };

    static void read_params(GRParmParse &pp, params_t &a_params)
    {
        pp.load("rotating_star_file", a_params.filename);
        pp.load("star_spin_sign", a_params.spin_sign, 1);
        pp.load("scalar_mass", a_params.potential.scalar_mass, 1.0);
        pp.load("phi4_coeff", a_params.potential.phi4_coeff, 0.0);
        pp.load("solitonic", a_params.potential.solitonic, false);
        pp.load("sigma_solitonic", a_params.potential.sigma_solitonic, 0.2);

        pp.load("star_momentum", a_params.momentum, 0.);
        pp.load("star_prescription", a_params.prescription, int(BOOSTED));
        pp.load("conformal_metric", a_params.conformal_metric, 1);
        pp.load("window_inner_radius", a_params.window_inner_radius, 8.);
        pp.load("window_outer_radius", a_params.window_outer_radius, 24.);
        pp.load("pin_star", a_params.pin_star, false);
        pp.load("pin_inner_radius", a_params.pin_inner_radius, 8.);
        pp.load("pin_outer_radius", a_params.pin_outer_radius, 24.);
        pp.load("star_rescale", a_params.rescale,
                a_params.pin_star ? int(NONE) : int(SOLVED));
        std::vector<Real> offset(SpaceDim);
        pp.getarr("star_offset", offset, 0, SpaceDim);
        FOR1(i) { a_params.position[i] = offset[i]; }
    }

    RotatingStarMatter(const params_t &a_params,
                       PsiAndAijFunctions *a_psi_and_Aij_functions,
                       const std::array<double, SpaceDim> a_center,
                       const RealVect &)
        : m_params(a_params), m_psi_and_Aij_functions(a_psi_and_Aij_functions),
          m_center(a_center), m_star(a_params.filename, a_params.spin_sign)
    {
        const auto &bh = m_psi_and_Aij_functions->m_psi_and_Aij_params;
        m_distance = (bh.bh1_offset - m_params.position).vectorLength();
        if (m_center[1] == 0.)
            MayDay::Error("The spin is along z, so there is no reflection "
                          "symmetry in y");
        if (m_params.conformal_metric == 1 && bh.bh1_bare_mass > 0. &&
            !(0. < m_params.window_inner_radius &&
              m_params.window_inner_radius < m_params.window_outer_radius &&
              m_params.window_outer_radius < m_distance))
            MayDay::Error("The window radii must satisfy 0 < inner < outer < "
                          "distance to the black hole");
        if (m_params.pin_star)
        {
            if (m_params.rescale != NONE || m_params.momentum != 0.)
                MayDay::Error("pin_star keeps the isolated star at rest, so "
                              "star_rescale and star_momentum must be 0");
            if (!(0. < m_params.pin_inner_radius &&
                  m_params.pin_inner_radius < m_params.pin_outer_radius &&
                  m_params.pin_outer_radius < m_distance))
                MayDay::Error("The pinning radii must satisfy 0 < inner < "
                              "outer < distance to the black hole");
            m_puncture = ScreenedPuncture(m_params.position, bh.bh1_offset,
                                          m_params.pin_inner_radius,
                                          m_params.pin_outer_radius);
        }
        // the starting value for SOLVED too
        if (m_params.rescale != NONE)
            m_scale = 1. + compute_puncture_psi_at_star();
        pout() << "Star: mass = " << m_star.get_mass()
               << ", Noether charge = " << m_star.get_charge()
               << ", spin = " << m_star.get_spin()
               << ", frequency = " << m_star.get_frequency() << endl;
    }

    int get_rescale() const { return m_params.rescale; }
    Real get_scale() const { return m_scale; }
    void set_scale(const Real a_scale) { m_scale = a_scale; }
    const RealVect &get_position() const { return m_params.position; }

    //! To be called when the bare mass has changed
    void update_scale()
    {
        if (m_params.rescale == BARE_MASS)
            m_scale = 1. + compute_puncture_psi_at_star();
    }

    Real compute_puncture_psi_at_star() const
    {
        return m_psi_and_Aij_functions->compute_bowenyork_psi(
            m_params.position);
    }

    //! psi of the isolated star at its centre
    Real compute_central_psi() const
    {
        const FreeStar star = compute_star(m_params.position);
        return star.psi / m_scale;
    }

    //! True if h_ij = delta_ij in the cell and in all finite difference
    //! stencils around it
    bool is_flat(const RealVect &a_loc, const RealVect &a_dx) const
    {
        return m_params.conformal_metric == 0 ||
               (a_loc - m_params.position).vectorLength() >
                   m_params.window_outer_radius + 4. * a_dx[0];
    }

    void initialise_matter_vars(LevelData<FArrayBox> &a_multigrid_vars,
                                const RealVect &a_dx) const
    {
        const Real bare_mass =
            m_psi_and_Aij_functions->m_psi_and_Aij_params.bh1_bare_mass;
        DataIterator dit = a_multigrid_vars.dataIterator();
        for (dit.begin(); dit.ok(); ++dit)
        {
            FArrayBox &vars = a_multigrid_vars[dit()];
            vars.setVal(bare_mass, c_BH_bare_mass_0);
            for (BoxIterator bit(vars.box()); bit.ok(); ++bit)
                set_free_data(vars, bit(), a_dx, bare_mass);
            for (BoxIterator bit(a_multigrid_vars.disjointBoxLayout()[dit()]);
                 bit.ok(); ++bit)
                set_derived_data(vars, bit(), a_dx);
        }
    }

    //! Full conformal factor
    Real compute_psi(const IntVect &a_iv, const RealVect &a_dx,
                     const FArrayBox &a_vars) const
    {
        RealVect loc;
        Grids::get_loc(loc, a_iv, a_dx, m_center);
        return a_vars(a_iv, c_psi_reg) + a_vars(a_iv, c_psi_fixed_0) +
               m_psi_and_Aij_functions->compute_bowenyork_psi(loc);
    }

    Real compute_potential(const IntVect &a_iv, const FArrayBox &a_vars) const
    {
        Vars<Real> vars{a_vars(a_iv, c_phi_Re_0), a_vars(a_iv, c_phi_Im_0)};
        Real V, dV;
        ComplexPotential(m_params.potential).compute_potential(V, dV, vars);
        return V;
    }

    //! psi^6 S_i, by finite differences
    static Real compute_momentum_density(const IntVect &a_iv,
                                         const RealVect &a_dx,
                                         const FArrayBox &a_vars,
                                         const int a_dir)
    {
        auto Re = [&](const IntVect &iv) { return a_vars(iv, c_phi_Re_0); };
        auto Im = [&](const IntVect &iv) { return a_vars(iv, c_phi_Im_0); };
        return a_vars(a_iv, c_Pi_Re_0) *
                   FiniteDifferences::derivative(Re, a_iv, a_dx, a_dir) +
               a_vars(a_iv, c_Pi_Im_0) *
                   FiniteDifferences::derivative(Im, a_iv, a_dx, a_dir);
    }

    emtensor_t compute_emtensor(const IntVect a_iv, const RealVect &a_dx,
                                const FArrayBox &a_vars) const
    {
        const Real psi = compute_psi(a_iv, a_dx, a_vars);
        emtensor_t out;
        out.rho = 0.5 * ((pow(a_vars(a_iv, c_Pi_Re_0), 2) +
                          pow(a_vars(a_iv, c_Pi_Im_0), 2)) *
                             pow(psi, -12) +
                         a_vars(a_iv, c_dphi2_0) * pow(psi, -4) +
                         compute_potential(a_iv, a_vars));
        FOR1(i) { out.Si[i] = 0.; } // not used
        return out;
    }

  private:
    template <class data_t> struct Vars
    {
        data_t phi_Re, phi_Im;
    };

    const params_t m_params;
    PsiAndAijFunctions *m_psi_and_Aij_functions;
    const std::array<double, SpaceDim> m_center;
    const RotatingBosonStar m_star;
    Real m_distance;
    Real m_scale = 1.;
    ScreenedPuncture m_puncture;

    //! The star alone, decomposed with its own psi = det(gamma)^(1/12)
    struct FreeStar
    {
        Real psi, K;
        Tensor<2, Real> h, Abar;
        RotatingBosonStar::complex_t phi, Pibar, d1_phi[SpaceDim];
    };

    FreeStar compute_star(const RealVect &a_loc) const
    {
        // The star is rescaled by c^2 = m_scale^2, which multiplies its
        // momentum by c^2
        const Real P = m_params.momentum / (m_scale * m_scale);
        const bool boosted = (m_params.prescription == BOOSTED);
        const Real u = P / m_star.get_mass(); // velocity x Lorentz factor
        const auto star = m_star.compute(
            {a_loc[0], a_loc[1], a_loc[2]},
            {m_params.position[0], m_params.position[1], m_params.position[2]},
            boosted ? u / sqrt(1. + u * u) : 0., 0., m_scale);
        FreeStar out;
        FOR2(i, j) { out.h[i][j] = star.gamma[i][j]; }
        const Real psi4 = cbrt(TensorAlgebra::compute_determinant_sym(out.h));
        FOR2(i, j) { out.h[i][j] /= psi4; }
        const auto h_UU = TensorAlgebra::compute_inverse_sym(out.h);
        out.psi = sqrt(sqrt(psi4));
        out.K = 0.;
        FOR2(i, j) { out.K += h_UU[i][j] * star.K[i][j] / psi4; }
        const Real psi2 = sqrt(psi4), psi6 = psi2 * psi4;
        FOR2(i, j)
        {
            out.Abar[i][j] =
                psi2 * (star.K[i][j] - psi4 * out.h[i][j] * out.K / 3.);
        }
        RotatingBosonStar::complex_t wave = 1.;
        Real k = 0.;
        if (!boosted)
        {
            k = m_params.momentum / m_star.get_charge();
            wave = std::polar(1., -k * (a_loc[0] - m_params.position[0]));
        }
        out.phi = star.phi * wave;
        out.Pibar = psi6 * star.Pi * wave;
        FOR1(i) { out.d1_phi[i] = star.d1_phi[i] * wave; }
        out.d1_phi[0] -= RotatingBosonStar::complex_t(0., k) * out.phi;
        return out;
    }

    //! Smooth step from 1 to 0, with all derivatives continuous
    Real compute_window(const RealVect &a_loc) const
    {
        const Real r = (a_loc - m_params.position).vectorLength();
        const Real s =
            (r - m_params.window_inner_radius) /
            (m_params.window_outer_radius - m_params.window_inner_radius);
        // the exponential overflows beyond these
        if (s < 2e-3)
            return 1.;
        if (s > 1. - 2e-3)
            return 0.;
        return 1. / (1. + exp(1. / (1. - s) - 1. / s));
    }

    void set_free_data(FArrayBox &a_vars, const IntVect &a_iv,
                       const RealVect &a_dx, const Real a_bare_mass) const
    {
        RealVect loc;
        Grids::get_loc(loc, a_iv, a_dx, m_center);
        FreeStar star = compute_star(loc);

        const Real w =
            m_params.conformal_metric == 1 ? compute_window(loc) : 0.;
        Tensor<2, Real> h;
        FOR2(i, j)
        {
            const Real flat = TensorAlgebra::delta(i, j);
            h[i][j] = flat + w * (star.h[i][j] - flat);
        }
        const Real lambda = cbrt(TensorAlgebra::compute_determinant_sym(h));
        FOR2(i, j) { h[i][j] /= lambda; }
        ConformalGeometry::remove_trace(star.Abar, h,
                                        TensorAlgebra::compute_inverse_sym(h));
        FOR1(i)
        {
            for (int j = i; j < SpaceDim; ++j)
            {
                a_vars(a_iv, symmetric_component(c_h11_0, i, j)) = h[i][j];
                a_vars(a_iv, symmetric_component(c_A_star11_0, i, j)) =
                    star.Abar[i][j];
            }
        }
        a_vars(a_iv, c_K_star_0) = w * star.K;
        a_vars(a_iv, c_phi_Re_0) = star.phi.real();
        a_vars(a_iv, c_phi_Im_0) = star.phi.imag();
        a_vars(a_iv, c_Pi_Re_0) = star.Pibar.real();
        a_vars(a_iv, c_Pi_Im_0) = star.Pibar.imag();
        a_vars(a_iv, c_psi_fixed_0) = star.psi - m_scale;
        a_vars(a_iv, c_shell_0) = 0.;
        if (m_params.pin_star)
        {
            a_vars(a_iv, c_psi_fixed_0) -=
                a_bare_mass * m_puncture.screening(loc);
            a_vars(a_iv, c_shell_0) = sqrt(a_bare_mass) * m_puncture.shell(loc);
        }

        // Algebraic in the scalar field: |d phi|^2 and - 8 pi Sbar_i
        const auto h_UU = TensorAlgebra::compute_inverse_sym(h);
        Real dphi2 = 0.;
        FOR2(i, j)
        {
            dphi2 += h_UU[i][j] *
                     (std::conj(star.d1_phi[i]) * star.d1_phi[j]).real();
        }
        a_vars(a_iv, c_dphi2_0) = dphi2;
        FOR1(i)
        {
            a_vars(a_iv, c_source1_0 + i) =
                -8. * M_PI * (std::conj(star.Pibar) * star.d1_phi[i]).real();
        }
    }

    //! Everything that needs derivatives of the free data
    void set_derived_data(FArrayBox &a_vars, const IntVect &a_iv,
                          const RealVect &a_dx) const
    {
        namespace FD = FiniteDifferences;
        RealVect loc;
        Grids::get_loc(loc, a_iv, a_dx, m_center);
        const ConformalGeometry geometry(a_vars, a_iv, a_dx, c_h11_0,
                                         is_flat(loc, a_dx));

        a_vars(a_iv, c_ricci_0) = geometry.compute_ricci_scalar();
        FOR1(i) { a_vars(a_iv, c_Gamma1_0 + i) = geometry.Gamma_U[i]; }

        // The puncture is harmonic where h_ij is flat
        const bool add_puncture = !geometry.is_flat;
        auto psi = [&](const IntVect &iv)
        {
            Real out = a_vars(iv, c_psi_fixed_0);
            if (add_puncture)
            {
                RealVect x;
                Grids::get_loc(x, iv, a_dx, m_center);
                out += m_psi_and_Aij_functions->compute_bowenyork_psi(x);
            }
            return out;
        };
        Tensor<1, Real> d1_psi;
        Tensor<2, Real> d2_psi;
        FOR1(i)
        {
            d1_psi[i] = FD::derivative(psi, a_iv, a_dx, i);
            FOR1(j)
            {
                d2_psi[i][j] =
                    (geometry.is_flat && i != j)
                        ? 0.
                        : FD::second_derivative(psi, a_iv, a_dx, i, j);
            }
        }
        a_vars(a_iv, c_lap_fixed_0) =
            geometry.compute_laplacian(d1_psi, d2_psi);

        // The same for the Bowen-York solution
        Tensor<2, Real> A;
        Tensor<3, Real> d1_A;
        std::array<std::array<Tensor<2, Real>, 5>, SpaceDim> stencil;
        FOR1(k)
        {
            for (int s = -2; s <= 2; ++s)
            {
                stencil[k][s + 2] = compute_fixed_Abar(
                    a_vars, a_iv + s * BASISV(k), a_dx, add_puncture);
            }
        }
        FOR2(i, j)
        {
            A[i][j] = stencil[0][2][i][j];
            FOR1(k)
            {
                const auto &f = stencil[k];
                d1_A[i][j][k] =
                    (8. * (f[3][i][j] - f[1][i][j]) - f[4][i][j] + f[0][i][j]) /
                    (12. * a_dx[k]);
            }
        }
        const auto divergence = geometry.compute_divergence(A, d1_A);
        FOR1(i) { a_vars(a_iv, c_source1_0 + i) += divergence[i]; }
    }

  public:
    //! Abar_ij of the star, and of the black hole if a_add_bh
    Tensor<2, Real> compute_fixed_Abar(const FArrayBox &a_vars,
                                       const IntVect &a_iv,
                                       const RealVect &a_dx,
                                       const bool a_add_bh) const
    {
        auto out = load_symmetric(a_vars, a_iv, c_A_star11_0);
        if (a_add_bh)
        {
            RealVect loc;
            Grids::get_loc(loc, a_iv, a_dx, m_center);
            Tensor<2, Real> A_bh;
            m_psi_and_Aij_functions->compute_bowenyork_Aij(A_bh, loc);
            const auto h = load_symmetric(a_vars, a_iv, c_h11_0);
            ConformalGeometry::remove_trace(
                A_bh, h, TensorAlgebra::compute_inverse_sym(h));
            FOR2(i, j) { out[i][j] += A_bh[i][j]; }
        }
        return out;
    }
};

#endif /* ROTATINGSTARMATTER_HPP_ */
