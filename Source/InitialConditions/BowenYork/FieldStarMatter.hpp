/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef FIELDSTARMATTER_HPP_
#define FIELDSTARMATTER_HPP_

#include "BowenYorkFieldStar.hpp"
#include "EMTensor.hpp"
#include "FArrayBox.H"
#include "GRChomboVariables.hpp"
#include "GRParmParse.hpp"
#include "Grids.hpp"
#include "LevelData.H"
#include "MultigridVariables.hpp"
#include "PsiAndAijFunctions.hpp"
#include "parstream.H"

/*
 * Matter class for GRTresna and CTTMaximal: one Proca or Dirac star with fixed
 * conformal fields. The counterpart of BosonStarMatter in
 * Examples/BHBSBowenYork. model_t is ProcaStarModel or DiracStarModel.
 */
template <class model_t> class FieldStarMatter
{
  public:
    using solution_t = typename model_t::solution_t;

    //! As in BosonStarMatter
    enum Rescale
    {
        NO_RESCALE = 0,
        BARE_MASS = 1, //!< from the isolated puncture, c = 1 + m_bare / (2 d)
        SOLVED = 2     //!< from the solution, c = psi / psi_iso at the centre
    };

    struct params_t
    {
        typename solution_t::params_t solver;
        int rescale;
        Real momentum;
        RealVect position; // relative to the grid centre
    };

    static void read_params(GRParmParse &pp, params_t &a_params)
    {
        read_star_params(pp, a_params.solver); // from StarParams.hpp
        pp.load("star_rescale", a_params.rescale, int(SOLVED));
        pp.get("star_momentum", a_params.momentum);
        std::vector<Real> offset(SpaceDim);
        pp.getarr("star_offset", offset, 0, SpaceDim);
        FOR1(i) { a_params.position[i] = offset[i]; }
    }

    FieldStarMatter(const params_t &a_params,
                    PsiAndAijFunctions *a_psi_and_Aij_functions,
                    const std::array<double, SpaceDim> a_center,
                    const RealVect &a_domain_length)
        : m_params(a_params), m_psi_and_Aij_functions(a_psi_and_Aij_functions),
          m_center(a_center)
    {
        solution_t solution;
        if (!solution.solve(a_params.solver, pout()))
            MayDay::Error("FieldStarMatter: the star solver failed");
        m_star.initialise(solution, a_params.solver.mu, a_params.momentum,
                          2.2 * a_domain_length[0]);
        pout() << "Star: mass = " << solution.M << ", momentum / velocity = "
               << m_star.get_momentum_per_velocity() << endl;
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
    const BowenYorkFieldStar<model_t> &get_star() const { return m_star; }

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
                const double x[3] = {loc[0] - m_params.position[0],
                                     loc[1] - m_params.position[1],
                                     loc[2] - m_params.position[2]};
                const auto star = m_star.compute(x);
                for (int i = 0; i < model_t::num_fields; ++i)
                    vars(iv, c_field_0 + i) = star.matter.fields[i];
                vars(iv, c_rho_12_0) = star.matter.rho_12;
                vars(iv, c_rho_8_0) = star.matter.rho_8;
                vars(iv, c_rho_6_0) = star.matter.rho_6;
                vars(iv, c_rho_4_0) = star.matter.rho_4;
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

    //! f in Lap psi + f = 0, including the extrinsic curvature, and df/dpsi
    void compute_source(Real &a_source, Real &a_dsource, const IntVect &a_iv,
                        const FArrayBox &a_vars, const Real a_psi,
                        const Real a_A2) const
    {
        const Real psim1 = 1. / a_psi, psim3 = pow(a_psi, -3),
                   psim7 = pow(a_psi, -7);
        const Real c12 = a_A2 / 8. + 2. * M_PI * a_vars(a_iv, c_rho_12_0);
        const Real c8 = 2. * M_PI * a_vars(a_iv, c_rho_8_0);
        const Real c6 = 2. * M_PI * a_vars(a_iv, c_rho_6_0);
        const Real c4 = 2. * M_PI * a_vars(a_iv, c_rho_4_0);
        a_source = c12 * psim7 + c8 * psim3 + c6 * psim1 + c4 * a_psi;
        a_dsource =
            (-7. * c12 * psim7 - 3. * c8 * psim3 - c6 * psim1) * psim1 + c4;
    }

    //! Physical fields in the GRChombo checkpoint
    static void set_output_fields(FArrayBox &a_out, const FArrayBox &a_in,
                                  const IntVect &a_iv, const Real a_psi)
    {
        for (int i = 0; i < model_t::num_fields; ++i)
        {
            a_out(a_iv, c_first_field + i) =
                a_in(a_iv, c_field_0 + i) *
                pow(a_psi, -model_t::conformal_power(i));
        }
    }

    //! Only used for output and tagging, neither of which needs S_i
    emtensor_t compute_emtensor(const IntVect a_iv, const RealVect &a_dx,
                                const FArrayBox &a_vars) const
    {
        const Real psi = compute_psi(a_iv, a_dx, a_vars);
        Real source, dsource;
        compute_source(source, dsource, a_iv, a_vars, psi, 0.);
        emtensor_t out;
        out.rho = source / (2. * M_PI * pow(psi, 5));
        FOR1(i) { out.Si[i] = 0.; }
        return out;
    }

  private:
    const params_t m_params;
    PsiAndAijFunctions *m_psi_and_Aij_functions;
    const std::array<double, SpaceDim> m_center;
    BowenYorkFieldStar<model_t> m_star;
};

#endif /* FIELDSTARMATTER_HPP_ */
