/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CTTMAXIMAL_HPP_
#define CTTMAXIMAL_HPP_

#include "BosonStarMatter.hpp"
#include "FourthOrderCFInterp.H"
#include "GRParmParse.hpp"
#include "GRSolver.hpp"
#include "Grids.hpp"
#include "PsiAndAijFunctions.hpp"
#include "WriteOutput.H"

/*
 * GRTresna method for conformally flat, maximally sliced data with an analytic
 * solution of the momentum constraint. The only equation left is
 *
 *   Lap psi = - Abar_ij Abar_ij psi^-7 / 8 - 2 pi psi^5 rho ,
 *   2 rho   = |Pibar|^2 psi^-12 + |d phi|^2 psi^-4 + V ,
 *
 * for psi = m_bare / (2 |x - x_BH|) + psi_star + u, which is solved for u by
 * Newton iterations. psi_star is the isolated star, whose Laplacian is known,
 * so finite differences only act on u. Residuals use a fourth-order Laplacian
 * and the linear solver a second-order one (deferred correction). The two also
 * differ at refinement boundaries, where the ratio of the operators reaches
 * about 1.8, so full updates converge slowly and updates are under-relaxed.
 *
 * The bare mass is adjusted during the iterations such that the ADM mass
 * measured at the puncture, m_bare (psi_star + u)(x_BH), is BH_target_mass.
 *
 * With star_rescale = 2, the scale c of the star is adjusted as well, such that
 * psi = c psi_iso at the centre of the star. The proper volume element there is
 * then that of the isolated star. Since psi_star = c (psi_iso - 1), this holds
 * if c equals the rest of psi, m_bare / (2 d) + u.
 */
class CTTMaximal
{
  public:
    struct params_t
    {
        Real target_mass; // zero to keep the bare mass fixed
        Real mass_tolerance;
        Real scale_tolerance;
        Real relaxation;           // multiplies the Newton updates
        bool deactivate_zero_mode; // read by GRSolver
    };

    static void read_params(GRParmParse &pp, params_t &a_params)
    {
        pp.load("BH_target_mass", a_params.target_mass, 0.);
        pp.load("BH_mass_tolerance", a_params.mass_tolerance, 1e-10);
        pp.load("star_scale_tolerance", a_params.scale_tolerance, 1e-10);
        pp.load("relaxation", a_params.relaxation, 0.7);
        a_params.deactivate_zero_mode = false;
    }

    CTTMaximal(const params_t &a_params, BosonStarMatter *a_matter,
               PsiAndAijFunctions *a_psi_and_Aij_functions,
               const int a_num_levels,
               const std::array<double, SpaceDim> a_center, const Real)
        : psi_and_Aij_functions(a_psi_and_Aij_functions), m_params(a_params),
          m_matter(a_matter), m_num_levels(a_num_levels), m_center(a_center)
    {
    }

    void initialise_method_vars(LevelData<FArrayBox> &a_multigrid_vars,
                                const RealVect &) const
    {
        DataIterator dit = a_multigrid_vars.dataIterator();
        for (dit.begin(); dit.ok(); ++dit)
        {
            a_multigrid_vars[dit()].setVal(0.);
            a_multigrid_vars[dit()].setVal(1., c_psi_reg);
        }
    }

    void initialise_constraint_vars(LevelData<FArrayBox> &a_constraint_vars,
                                    const RealVect &) const
    {
        DataIterator dit = a_constraint_vars.dataIterator();
        for (dit.begin(); dit.ok(); ++dit)
            a_constraint_vars[dit()].setVal(0.);
    }

    //! Called once per level, coarsest first, at the start of an iteration
    void solve_analytic(LevelData<FArrayBox> *a_multigrid_vars,
                        LevelData<FArrayBox> *, const RealVect &a_dx)
    {
        if (m_level == 0)
        {
            m_update_sources = m_new_bare_mass > 0. || m_new_scale > 0.;
            m_background_at_star = 0.;
            if (m_new_scale > 0.)
            {
                m_matter->set_scale(m_new_scale);
                m_new_scale = 0.;
            }
            if (m_new_bare_mass > 0.)
            {
                psi_and_Aij_functions->m_psi_and_Aij_params.bh1_bare_mass =
                    m_new_bare_mass;
                m_matter->update_scale();
                m_new_bare_mass = 0.;
            }
        }
        if (m_update_sources)
            m_matter->initialise_matter_vars(*a_multigrid_vars, a_dx);
        measure_background_at_star(*a_multigrid_vars, a_dx);
        if (m_level == m_num_levels - 1)
        {
            measure_black_hole(*a_multigrid_vars, a_dx);
            adjust_star_scale();
        }
        m_level = (m_level + 1) % m_num_levels;
    }

    void set_elliptic_terms(LevelData<FArrayBox> *a_multigrid_vars,
                            LevelData<FArrayBox> *a_rhs,
                            RefCountedPtr<LevelData<FArrayBox>> a_aCoef,
                            RefCountedPtr<LevelData<FArrayBox>> a_bCoef,
                            const RealVect &a_dx)
    {
        LevelData<FArrayBox> &vars = *a_multigrid_vars;
        fill_fine_ghosts(vars);

        DataIterator dit = a_rhs->dataIterator();
        for (dit.begin(); dit.ok(); ++dit)
        {
            FArrayBox &rhs = (*a_rhs)[dit()];
            FArrayBox &aCoef = (*a_aCoef)[dit()];
            rhs.setVal(0.);
            aCoef.setVal(0.);
            (*a_bCoef)[dit()].setVal(1.);
            for (BoxIterator bit(rhs.box()); bit.ok(); ++bit)
            {
                const Terms terms = compute_terms(bit(), a_dx, vars[dit()]);
                rhs(bit(), c_psi) =
                    -m_params.relaxation * (terms.laplacian + terms.source);
                aCoef(bit(), c_psi) = terms.dsource;
            }
        }
    }

    struct Terms
    {
        Real psi, laplacian, source, dsource;
    };

    //! Lap psi, and the source f(psi) in Lap psi + f = 0 with its derivative
    Terms compute_terms(const IntVect &a_iv, const RealVect &a_dx,
                        const FArrayBox &a_vars) const
    {
        Terms out;
        const Real psi = m_matter->compute_psi(a_iv, a_dx, a_vars);
        out.psi = psi;
        out.laplacian =
            laplacian_4th(a_iv, a_dx, a_vars) + a_vars(a_iv, c_lap_psi_star_0);

        const Real A2 =
            pow(a_vars(a_iv, c_A11_0), 2) + pow(a_vars(a_iv, c_A22_0), 2) +
            pow(a_vars(a_iv, c_A33_0), 2) +
            2. *
                (pow(a_vars(a_iv, c_A12_0), 2) + pow(a_vars(a_iv, c_A13_0), 2) +
                 pow(a_vars(a_iv, c_A23_0), 2));
        const Real Pi2 =
            pow(a_vars(a_iv, c_Pi_Re_0), 2) + pow(a_vars(a_iv, c_Pi_Im_0), 2);
        const Real dphi2 = a_vars(a_iv, c_dphi2_0);
        const Real V = m_matter->get_star().potential(
            BosonStarMatter::compute_mod_phi(a_iv, a_vars));

        const Real psim7 = pow(psi, -7), psi4 = pow(psi, 4);
        const Real kinetic = A2 / 8. + M_PI * Pi2;
        out.source = kinetic * psim7 + M_PI * (dphi2 + V * psi4) * psi;
        out.dsource =
            -7. * kinetic * psim7 / psi + M_PI * (dphi2 + 5. * V * psi4);
        return out;
    }

    PsiAndAijFunctions *psi_and_Aij_functions;

  private:
    const params_t m_params;
    BosonStarMatter *m_matter;
    const int m_num_levels;
    const std::array<double, SpaceDim> m_center;

    int m_level = 0;
    bool m_update_sources = false;
    Real m_new_bare_mass = 0.;
    Real m_new_scale = 0.;
    Real m_background_at_star = 0.;
    Real m_old_background = 0., m_old_scale = 0., m_old_mismatch = 0.;
    int m_scale_age = 0;
    LevelData<FArrayBox> *m_coarser_vars = nullptr;
    int m_ghost_level = 0;

    static Real laplacian_4th(const IntVect &a_iv, const RealVect &a_dx,
                              const FArrayBox &a_vars)
    {
        Real out = 0.;
        FOR1(dir)
        {
            const IntVect e = BASISV(dir);
            out += (-30. * a_vars(a_iv, c_psi_reg) +
                    16. * (a_vars(a_iv + e, c_psi_reg) +
                           a_vars(a_iv - e, c_psi_reg)) -
                    a_vars(a_iv + 2 * e, c_psi_reg) -
                    a_vars(a_iv - 2 * e, c_psi_reg)) /
                   (12. * a_dx[dir] * a_dx[dir]);
        }
        return out;
    }

    // GRSolver only fills one layer of coarse-fine ghosts, quadratically
    void fill_fine_ghosts(LevelData<FArrayBox> &a_vars)
    {
        if (m_ghost_level > 0)
        {
            const DisjointBoxLayout &grids = a_vars.disjointBoxLayout();
            const DisjointBoxLayout &coarse_grids =
                m_coarser_vars->disjointBoxLayout();
            FourthOrderCFInterp interpolator;
            interpolator.define(grids, coarse_grids, 1,
                                coarse_grids.physDomain(), 2, 2);
            interpolator.coarseFineInterp(a_vars, *m_coarser_vars, c_psi_reg,
                                          c_psi_reg, 1);
            a_vars.exchange(Interval(c_psi_reg, c_psi_reg));
        }
        m_coarser_vars = &a_vars;
        m_ghost_level = (m_ghost_level + 1) % m_num_levels;
    }

    //! psi - psi_star at the centre of the star, by linear interpolation on the
    //! finest level there. psi itself has a much larger curvature.
    void measure_background_at_star(const LevelData<FArrayBox> &a_vars,
                                    const RealVect &a_dx)
    {
        Real local[2] = {0., 0.}, total[2];
        const DisjointBoxLayout &grids = a_vars.disjointBoxLayout();
        DataIterator dit = a_vars.dataIterator();
        for (dit.begin(); dit.ok(); ++dit)
        {
            for (BoxIterator bit(grids[dit()]); bit.ok(); ++bit)
            {
                RealVect loc;
                Grids::get_loc(loc, bit(), a_dx, m_center);
                loc -= m_matter->get_star().get_position();
                Real weight = 1.;
                FOR1(i) { weight *= std::max(1. - abs(loc[i]) / a_dx[i], 0.); }
                local[0] += weight;
                local[1] += weight * a_vars[dit()](bit(), c_psi_reg);
            }
        }
        MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, Chombo_MPI::comm);
        // Normalising accounts for cells beyond a reflective boundary
        if (total[0] > 0.)
        {
            m_background_at_star =
                total[1] / total[0] + m_matter->compute_puncture_psi_at_star();
        }
    }

    void adjust_star_scale()
    {
        const Real c = m_matter->get_star().get_scale();
        const Real psi_iso = m_matter->get_star().get_central_psi();
        const Real psi = c * (psi_iso - 1.) + m_background_at_star;
        pout() << setprecision(12) << "Star: scale " << c
               << ", psi / (scale psi_iso) - 1 at the centre "
               << psi / (c * psi_iso) - 1. << setprecision(6) << endl;
        if (m_matter->get_rescale() != BosonStarMatter::SOLVED)
            return;

        // b responds to c, so the mismatch b - c changes by less than c does.
        // Give b a few iterations to respond, extrapolate the rest of the
        // response (under-relaxed updates leave a fraction 1 - relaxation of
        // the error), then use the secant method.
        const Real last_update = m_background_at_star - m_old_background;
        m_old_background = m_background_at_star;
        if (++m_scale_age < 3)
            return;
        m_scale_age = 0;
        const Real mismatch = m_background_at_star - c +
                              last_update * (1. / m_params.relaxation - 1.);
        if (abs(mismatch) < m_params.scale_tolerance)
            return;
        Real slope = 1.; // -d(mismatch) / dc
        if (m_old_scale > 0. && c != m_old_scale)
        {
            slope = (m_old_mismatch - mismatch) / (c - m_old_scale);
            slope = std::min(std::max(slope, 0.1), 1.);
        }
        m_old_scale = c;
        m_old_mismatch = mismatch;
        m_new_scale = c + mismatch / slope;
    }

    //! Mass at the puncture, from the cells of the finest level around it
    void measure_black_hole(const LevelData<FArrayBox> &a_vars,
                            const RealVect &a_dx)
    {
        const auto &bh = psi_and_Aij_functions->m_psi_and_Aij_params;
        if (bh.bh1_bare_mass == 0.)
            return;

        Real local[2] = {0., 0.}, total[2];
        const DisjointBoxLayout &grids = a_vars.disjointBoxLayout();
        DataIterator dit = a_vars.dataIterator();
        for (dit.begin(); dit.ok(); ++dit)
        {
            for (BoxIterator bit(grids[dit()]); bit.ok(); ++bit)
            {
                RealVect loc;
                Grids::get_loc(loc, bit(), a_dx, m_center);
                loc -= bh.bh1_offset;
                if (abs(loc[0]) < a_dx[0] && abs(loc[1]) < a_dx[1] &&
                    abs(loc[2]) < a_dx[2])
                {
                    local[0] += 1.;
                    local[1] += a_vars[dit()](bit(), c_psi_reg) +
                                a_vars[dit()](bit(), c_psi_star_0);
                }
            }
        }
        MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, Chombo_MPI::comm);
        if (total[0] == 0.)
            MayDay::Error("CTTMaximal: puncture not covered by finest level");

        const Real psi_regular = total[1] / total[0];
        const Real mass = bh.bh1_bare_mass * psi_regular;
        pout() << setprecision(12) << "Puncture: bare mass " << bh.bh1_bare_mass
               << ", ADM mass " << mass << setprecision(6) << endl;
        if (m_params.target_mass > 0. &&
            abs(mass - m_params.target_mass) > m_params.mass_tolerance)
        {
            m_new_bare_mass = m_params.target_mass / psi_regular;
        }
    }
};

using BHBSSolver = GRSolver<CTTMaximal, BosonStarMatter>;

// GRTresna's versions of the next two assume a CTTK decomposition and a real
// scalar field

template <>
inline void Diagnostics<CTTMaximal, BosonStarMatter>::compute_constraint_terms(
    LevelData<FArrayBox> *a_multigrid_vars,
    LevelData<FArrayBox> *a_diagnostic_vars, LevelData<FArrayBox> *a_rhs,
    const RealVect &a_dx) const
{
    DataIterator dit = a_rhs->dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        const FArrayBox &vars = (*a_multigrid_vars)[dit()];
        FArrayBox &out = (*a_diagnostic_vars)[dit()];
        out.setVal(0.);
        // The momentum constraint is not solved for. Avoid 0 / 0 in its norm.
        out.setVal(1., c_Mom_abs);
        for (BoxIterator bit((*a_rhs)[dit()].box()); bit.ok(); ++bit)
        {
            const auto terms = method->compute_terms(bit(), a_dx, vars);
            const Real factor = 8. * pow(terms.psi, -5);
            out(bit(), c_Ham) = -factor * (terms.laplacian + terms.source);
            out(bit(), c_Ham_abs) =
                factor * (abs(terms.laplacian) + abs(terms.source));
            out(bit(), c_rho) = matter->compute_emtensor(bit(), a_dx, vars).rho;
        }
    }
}

template <>
inline void set_output_data<CTTMaximal, BosonStarMatter>(
    LevelData<FArrayBox> &a_grchombo_vars,
    LevelData<FArrayBox> &a_multigrid_vars,
    const SimulationParameters<CTTMaximal, BosonStarMatter> &a_params,
    const RealVect &a_dx)
{
    DataIterator dit = a_grchombo_vars.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        FArrayBox &out = a_grchombo_vars[dit()];
        const FArrayBox &in = a_multigrid_vars[dit()];

        out.setVal(0.);
        out.setVal(1., c_h11);
        out.setVal(1., c_h22);
        out.setVal(1., c_h33);

        for (BoxIterator bit(in.box()); bit.ok(); ++bit)
        {
            const IntVect iv = bit();
            RealVect loc;
            Grids::get_loc(loc, iv, a_dx, a_params.grid_params.center);

            // a_params has the bare mass from before its adjustment
            auto bh = a_params.psi_and_Aij_params;
            bh.bh1_bare_mass = in(iv, c_BH_bare_mass_0);
            const Real psi = in(iv, c_psi_reg) + in(iv, c_psi_star_0) +
                             PsiAndAijFunctions(bh).compute_bowenyork_psi(loc);
            const Real psim6 = pow(psi, -6);

            out(iv, c_chi) = pow(psi, -4);
            out(iv, c_lapse) = pow(psi, -2);
            out(iv, c_A11) = in(iv, c_A11_0) * psim6;
            out(iv, c_A12) = in(iv, c_A12_0) * psim6;
            out(iv, c_A13) = in(iv, c_A13_0) * psim6;
            out(iv, c_A22) = in(iv, c_A22_0) * psim6;
            out(iv, c_A23) = in(iv, c_A23_0) * psim6;
            out(iv, c_A33) = in(iv, c_A33_0) * psim6;
            out(iv, c_phi_Re) = in(iv, c_phi_Re_0);
            out(iv, c_phi_Im) = in(iv, c_phi_Im_0);
            out(iv, c_Pi_Re) = in(iv, c_Pi_Re_0) * psim6;
            out(iv, c_Pi_Im) = in(iv, c_Pi_Im_0) * psim6;
        }
    }
}

#endif /* CTTMAXIMAL_HPP_ */
