/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef RESTFRAMEMATTER_HPP_
#define RESTFRAMEMATTER_HPP_

#include "../../BHBSBowenYork/BowenYorkStar.hpp"
#include "EMTensor.hpp"
#include "FArrayBox.H"
#include "GRParmParse.hpp"
#include "Grids.hpp"
#include "LevelData.H"
#include "MultigridVariables.hpp"
#include "PsiAndAijFunctions.hpp"
#include "ScreenedPuncture.hpp"

//! Matter class for GRTresna: one static boson star with fixed fields, and the
//! prescribed parts of the conformal factor
class RestFrameMatter
{
  public:
    struct params_t
    {
        BosonStar_params_t star;
        ComplexPotential::params_t potential;
        bool rescale_star;
        bool pin_star;
        Real pin_inner_radius, pin_outer_radius;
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

        pp.load("pin_star", a_params.pin_star, true);
        pp.load("pin_inner_radius", a_params.pin_inner_radius, 6.);
        pp.load("pin_outer_radius", a_params.pin_outer_radius, 16.);
        pp.load("star_rescale", a_params.rescale_star, !a_params.pin_star);
        std::vector<Real> offset(SpaceDim);
        pp.getarr("star_offset", offset, 0, SpaceDim);
        FOR1(i) { a_params.position[i] = offset[i]; }
    }

    RestFrameMatter(const params_t &a_params,
                    PsiAndAijFunctions *a_psi_and_Aij_functions,
                    const std::array<double, SpaceDim> a_center,
                    const RealVect &a_domain_length)
        : m_params(a_params), m_psi_and_Aij_functions(a_psi_and_Aij_functions),
          m_center(a_center),
          m_star(a_params.star, a_params.potential, BowenYorkStar::BOOSTED, 0.,
                 a_params.position, 2.2 * a_domain_length[0])
    {
        const auto &bh = m_psi_and_Aij_functions->m_psi_and_Aij_params;
        if (m_params.pin_star)
        {
            const Real distance =
                (bh.bh1_offset - m_params.position).vectorLength();
            if (m_params.rescale_star)
                MayDay::Error("pin_star keeps the isolated star, so "
                              "star_rescale must be 0");
            if (!(0. < m_params.pin_inner_radius &&
                  m_params.pin_inner_radius < m_params.pin_outer_radius &&
                  m_params.pin_outer_radius < distance))
                MayDay::Error("The pinning radii must satisfy 0 < inner < "
                              "outer < distance to the black hole");
            m_puncture = ScreenedPuncture(m_params.position, bh.bh1_offset,
                                          m_params.pin_inner_radius,
                                          m_params.pin_outer_radius);
        }
        update_scale();
    }

    //! Rescale the star to the potential of the black hole at its centre. To be
    //! called when the bare mass has changed.
    void update_scale()
    {
        m_star.set_scale(
            m_params.rescale_star
                ? 1. + m_psi_and_Aij_functions->compute_bowenyork_psi(
                           m_params.position)
                : 1.);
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
                vars(iv, c_psi_fixed_0) = star.psi;
                vars(iv, c_lap_psi_star_0) = star.laplacian_psi;
                vars(iv, c_shell_0) = 0.;
                if (m_params.pin_star)
                {
                    vars(iv, c_psi_fixed_0) -=
                        bare_mass * m_puncture.screening(loc);
                    vars(iv, c_shell_0) =
                        sqrt(bare_mass) * m_puncture.shell(loc);
                }
                vars(iv, c_BH_bare_mass_0) = bare_mass;
            }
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

    static Real compute_mod_phi(const IntVect &a_iv, const FArrayBox &a_vars)
    {
        return sqrt(pow(a_vars(a_iv, c_phi_Re_0), 2) +
                    pow(a_vars(a_iv, c_phi_Im_0), 2));
    }

    //! The star is at rest, so S_i = 0 exactly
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
    ScreenedPuncture m_puncture;
};

#endif /* RESTFRAMEMATTER_HPP_ */
