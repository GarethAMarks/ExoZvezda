/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOSONSTARMATTER_HPP_
#define BOSONSTARMATTER_HPP_

#include "BowenYorkStar.hpp"
#include "EMTensor.hpp"
#include "FArrayBox.H"
#include "GRParmParse.hpp"
#include "Grids.hpp"
#include "LevelData.H"
#include "MultigridVariables.hpp"
#include "PsiAndAijFunctions.hpp"

//! Matter class for GRTresna: one boson star with fixed fields
class BosonStarMatter
{
  public:
    //! How the star is rescaled to the potential of the black hole
    enum Rescale
    {
        NO_RESCALE = 0,
        BARE_MASS = 1, //!< from the isolated puncture, c = 1 + m_bare / (2 d)
        SOLVED = 2     //!< from the solution, c = psi / psi_iso at the centre
    };

    struct params_t
    {
        BosonStar_params_t star;
        ComplexPotential::params_t potential;
        int prescription;
        int rescale;
        Real momentum;
        RealVect position; // relative to the grid centre
    };

    static void read_params(GRParmParse &pp, params_t &a_params)
    {
        pp.load("central_amplitude_CSF", a_params.star.central_amplitude_CSF);
        pp.load("gridpoints", a_params.star.gridpoints, 1000000);
        pp.load("BS_solver_psc", a_params.star.PSC, 2.0);
        pp.load("BS_solver_omc", a_params.star.OMC, 0.5);
        pp.load("BS_solver_verbosity", a_params.star.BS_solver_verbosity,
                false);
        pp.load("BS_enable_matching", a_params.star.BS_enable_matching, true);
        pp.load("BS_solver_niter", a_params.star.niter, 17);

        pp.load("scalar_mass", a_params.potential.scalar_mass, 1.0);
        pp.load("phi4_coeff", a_params.potential.phi4_coeff, 0.0);
        pp.load("solitonic", a_params.potential.solitonic, false);
        pp.load("sigma_solitonic", a_params.potential.sigma_solitonic, 0.2);

        pp.load("star_prescription", a_params.prescription,
                int(BowenYorkStar::BOOSTED));
        pp.load("star_rescale", a_params.rescale, int(BARE_MASS));
        pp.get("star_momentum", a_params.momentum);
        std::vector<Real> offset(SpaceDim);
        pp.getarr("star_offset", offset, 0, SpaceDim);
        FOR1(i) { a_params.position[i] = offset[i]; }
    }

    BosonStarMatter(const params_t &a_params,
                    PsiAndAijFunctions *a_psi_and_Aij_functions,
                    const std::array<double, SpaceDim> a_center,
                    const RealVect &a_domain_length)
        : m_params(a_params), m_psi_and_Aij_functions(a_psi_and_Aij_functions),
          m_center(a_center),
          m_star(a_params.star, a_params.potential, a_params.prescription,
                 a_params.momentum, a_params.position, 2.2 * a_domain_length[0])
    {
        // For SOLVED this is the first guess
        if (m_params.rescale != NO_RESCALE)
            m_star.set_scale(1. + compute_puncture_psi_at_star());
    }

    //! To be called when the bare mass has changed
    void update_scale()
    {
        if (m_params.rescale == BARE_MASS)
            m_star.set_scale(1. + compute_puncture_psi_at_star());
    }

    void set_scale(const Real a_scale) { m_star.set_scale(a_scale); }
    int get_rescale() const { return m_params.rescale; }
    const RealVect &get_position() const { return m_params.position; }

    Real compute_puncture_psi_at_star() const
    {
        return m_psi_and_Aij_functions->compute_bowenyork_psi(
            m_params.position);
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
            for (BoxIterator bit(vars.box()); bit.ok(); ++bit)
            {
                const IntVect iv = bit();
                RealVect loc;
                Grids::get_loc(loc, iv, a_dx, m_center);
                const auto star = m_star.compute(loc);
                vars(iv, c_phi_Re_0) = star.phi_Re;
                vars(iv, c_phi_Im_0) = star.phi_Im;
                vars(iv, c_Pi_Re_0) = star.Pibar_Re;
                vars(iv, c_Pi_Im_0) = star.Pibar_Im;
                vars(iv, c_dphi2_0) = star.dphi2;
                vars(iv, c_psi_star_0) = star.psi;
                vars(iv, c_lap_psi_star_0) = star.laplacian_psi;
                vars(iv, c_BH_bare_mass_0) = bare_mass;

                // The momentum constraint is solved analytically, so Abar_ij
                // is fixed as well
                Tensor<2, Real> A_bh;
                m_psi_and_Aij_functions->compute_bowenyork_Aij(A_bh, loc);
                vars(iv, c_A11_0) = star.Abar[0][0] + A_bh[0][0];
                vars(iv, c_A12_0) = star.Abar[0][1] + A_bh[0][1];
                vars(iv, c_A13_0) = star.Abar[0][2] + A_bh[0][2];
                vars(iv, c_A22_0) = star.Abar[1][1] + A_bh[1][1];
                vars(iv, c_A23_0) = star.Abar[1][2] + A_bh[1][2];
                vars(iv, c_A33_0) = star.Abar[2][2] + A_bh[2][2];
            }
        }
    }

    //! Full conformal factor
    Real compute_psi(const IntVect &a_iv, const RealVect &a_dx,
                     const FArrayBox &a_vars) const
    {
        RealVect loc;
        Grids::get_loc(loc, a_iv, a_dx, m_center);
        return a_vars(a_iv, c_psi_reg) + a_vars(a_iv, c_psi_star_0) +
               m_psi_and_Aij_functions->compute_bowenyork_psi(loc);
    }

    static Real compute_mod_phi(const IntVect &a_iv, const FArrayBox &a_vars)
    {
        return sqrt(pow(a_vars(a_iv, c_phi_Re_0), 2) +
                    pow(a_vars(a_iv, c_phi_Im_0), 2));
    }

    //! f in Lap psi + f = 0, including the extrinsic curvature, and df/dpsi:
    //! 2 rho = |Pibar|^2 psi^-12 + |d phi|^2 psi^-4 + V
    void compute_source(Real &a_source, Real &a_dsource, const IntVect &a_iv,
                        const FArrayBox &a_vars, const Real a_psi,
                        const Real a_A2) const
    {
        const Real Pi2 =
            pow(a_vars(a_iv, c_Pi_Re_0), 2) + pow(a_vars(a_iv, c_Pi_Im_0), 2);
        const Real dphi2 = a_vars(a_iv, c_dphi2_0);
        const Real V = m_star.potential(compute_mod_phi(a_iv, a_vars));

        const Real psim7 = pow(a_psi, -7), psi4 = pow(a_psi, 4);
        const Real kinetic = a_A2 / 8. + M_PI * Pi2;
        a_source = kinetic * psim7 + M_PI * (dphi2 + V * psi4) * a_psi;
        a_dsource =
            -7. * kinetic * psim7 / a_psi + M_PI * (dphi2 + 5. * V * psi4);
    }

    //! Physical fields in the GRChombo checkpoint
    static void set_output_fields(FArrayBox &a_out, const FArrayBox &a_in,
                                  const IntVect &a_iv, const Real a_psi)
    {
        const Real psim6 = pow(a_psi, -6);
        a_out(a_iv, c_phi_Re) = a_in(a_iv, c_phi_Re_0);
        a_out(a_iv, c_phi_Im) = a_in(a_iv, c_phi_Im_0);
        a_out(a_iv, c_Pi_Re) = a_in(a_iv, c_Pi_Re_0) * psim6;
        a_out(a_iv, c_Pi_Im) = a_in(a_iv, c_Pi_Im_0) * psim6;
    }

    //! Only used for output and tagging, neither of which needs S_i
    emtensor_t compute_emtensor(const IntVect a_iv, const RealVect &a_dx,
                                const FArrayBox &a_vars) const
    {
        const Real psi = compute_psi(a_iv, a_dx, a_vars);
        emtensor_t out;
        out.rho = 0.5 * ((pow(a_vars(a_iv, c_Pi_Re_0), 2) +
                          pow(a_vars(a_iv, c_Pi_Im_0), 2)) *
                             pow(psi, -12) +
                         a_vars(a_iv, c_dphi2_0) * pow(psi, -4) +
                         m_star.potential(compute_mod_phi(a_iv, a_vars)));
        FOR1(i) { out.Si[i] = 0.; }
        return out;
    }

    const BowenYorkStar &get_star() const { return m_star; }

  private:
    const params_t m_params;
    PsiAndAijFunctions *m_psi_and_Aij_functions;
    const std::array<double, SpaceDim> m_center;
    BowenYorkStar m_star;
};

#endif /* BOSONSTARMATTER_HPP_ */
