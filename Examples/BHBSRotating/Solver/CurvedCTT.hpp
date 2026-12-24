/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CURVEDCTT_HPP_
#define CURVEDCTT_HPP_

// GRTresna's headers rely on being included after this one
#include "RotatingStarMatter.hpp"

#include "FourthOrderCFInterp.H"
#include "GRParmParse.hpp"
#include "GRSolver.hpp"
#include "Grids.hpp"
#include "PsiAndAijFunctions.hpp"
#include "WriteOutput.H"

/*
 * GRTresna method for the conformal transverse-traceless equations on a
 * conformal metric h_ij that need not be flat. With D_i and R those of h_ij and
 * the free data of RotatingStarMatter.hpp,
 *
 *   psi     = psi_star + m_bare / (2 |x - x_BH|) - screening + u ,
 *   Abar_ij = Abar^star_ij + Abar^BH_ij + (L W)_ij ,
 *   D^2 psi = R psi / 8 + K^2 psi^5 / 12 - Abar^2 psi^-7 / 8
 *             - 2 pi psi^5 rho ,
 *   D^j Abar_ij = (2/3) psi^6 d_i K + 8 pi Sbar_i ,
 *
 * where Abar^BH_ij is the Bowen-York solution without its trace in h_ij. The
 * star solves both equations on its own if h_ij is its conformal metric, so u
 * and W^i only contain the effects of the companion, of the window and, if h_ij
 * is flat, of the difference to the star's metric.
 *
 * With pin_star, psi is that of the isolated star around it up to u, and
 * K = shell psi^(-5/2) balances the Laplacian of the screened puncture, as in
 * BHBSRestFrame/Solver/CTTKPinned.hpp.
 *
 * u and W^i are found by under-relaxed iterations with fourth-order residuals.
 * The linear solves use the flat, second-order Laplacian for each component.
 * The operators differ by O(h_ij - delta_ij), by up to 4/3 for the vector
 * Laplacian, and at refinement boundaries.
 *
 * GRTresna's variables V_i hold W^i (upper index), and U is not used.
 */
class CurvedCTT
{
  public:
    struct params_t
    {
        Real target_mass; // zero to keep the bare mass fixed
        Real mass_tolerance;
        Real scale_tolerance;
        Real relaxation;           // multiplies the updates
        int sign_of_K;             // with pin_star. 1 = contracting
        bool deactivate_zero_mode; // read by GRSolver. True means that it adds
                                   // the solution of each linear solve to V_i,
                                   // instead of replacing it.
    };

    static void read_params(GRParmParse &pp, params_t &a_params)
    {
        pp.load("BH_target_mass", a_params.target_mass, 0.);
        pp.load("BH_mass_tolerance", a_params.mass_tolerance, 1e-10);
        pp.load("star_scale_tolerance", a_params.scale_tolerance, 1e-10);
        pp.load("relaxation", a_params.relaxation, 0.7);
        pp.load("sign_of_K", a_params.sign_of_K, 1);
        a_params.deactivate_zero_mode = true;
    }

    CurvedCTT(const params_t &a_params, RotatingStarMatter *a_matter,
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
        m_levels.resize(m_num_levels);
        m_levels[m_level] = a_multigrid_vars;
        if (m_level == m_num_levels - 1)
            restrict_to_coarser_levels();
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
            FArrayBox &box = vars[dit()];
            FArrayBox &rhs = (*a_rhs)[dit()];
            FArrayBox &aCoef = (*a_aCoef)[dit()];
            rhs.setVal(0.);
            aCoef.setVal(0.);
            (*a_bCoef)[dit()].setVal(1.);
            for (BoxIterator bit(rhs.box()); bit.ok(); ++bit)
            {
                const Terms terms = compute_terms(bit(), a_dx, box);
                rhs(bit(), c_psi) =
                    -m_params.relaxation * (terms.laplacian + terms.source);
                aCoef(bit(), c_psi) = terms.dsource;
                FOR1(i)
                {
                    rhs(bit(), c_V1 + i) =
                        -m_params.relaxation *
                        (terms.divergence[i] - terms.source_K[i]);
                    // the output needs Abar_ij and K
                    for (int j = i; j < SpaceDim; ++j)
                    {
                        box(bit(), symmetric_component(c_A11_0, i, j)) =
                            terms.Abar[i][j];
                    }
                }
                box(bit(), c_K_0) = terms.K;
            }
        }
    }

    struct Terms
    {
        Real psi, K;
        Tensor<2, Real> Abar;
        Real laplacian, source, dsource; // D^2 psi + source = 0
        // D^j Abar_ij - 8 pi Sbar_i, and (2/3) psi^6 d_i K
        Tensor<1, Real> divergence, source_K;
    };

    Terms compute_terms(const IntVect &a_iv, const RealVect &a_dx,
                        const FArrayBox &a_vars) const
    {
        namespace FD = FiniteDifferences;
        RealVect loc;
        Grids::get_loc(loc, a_iv, a_dx, m_center);
        const ConformalGeometry geometry(a_vars, a_iv, a_dx, c_h11_0,
                                         m_matter->is_flat(loc, a_dx));
        Terms out;
        const Real psi = m_matter->compute_psi(a_iv, a_dx, a_vars);
        out.psi = psi;
        out.K = compute_K(a_iv, a_dx, a_vars);

        // Derivatives of u and W^i
        Tensor<1, Real> d1_u, W;
        Tensor<2, Real> d2_u, d1_W;
        Tensor<3, Real> d2_W;
        for (int comp = -1; comp < SpaceDim; ++comp)
        {
            const int c = (comp < 0) ? int(c_psi_reg) : c_V1_0 + comp;
            auto f = [&](const IntVect &iv) { return a_vars(iv, c); };
            FOR1(i)
            {
                const Real d1 = FD::derivative(f, a_iv, a_dx, i);
                (comp < 0 ? d1_u[i] : d1_W[comp][i]) = d1;
                for (int j = i; j < SpaceDim; ++j)
                {
                    const Real d2 = FD::second_derivative(f, a_iv, a_dx, i, j);
                    if (comp < 0)
                        d2_u[i][j] = d2_u[j][i] = d2;
                    else
                        d2_W[comp][i][j] = d2_W[comp][j][i] = d2;
                }
            }
            if (comp >= 0)
                W[comp] = a_vars(a_iv, c);
        }
        out.laplacian = geometry.compute_laplacian(d1_u, d2_u) +
                        a_vars(a_iv, c_lap_fixed_0);

        geometry.compute_LW(out.Abar, out.divergence, W, d1_W, d2_W);
        const auto fixed_Abar =
            m_matter->compute_fixed_Abar(a_vars, a_iv, a_dx, true);
        FOR2(i, j) { out.Abar[i][j] += fixed_Abar[i][j]; }

        // The Hamiltonian constraint
        const Real Pi2 =
            pow(a_vars(a_iv, c_Pi_Re_0), 2) + pow(a_vars(a_iv, c_Pi_Im_0), 2);
        const Real dphi2 = a_vars(a_iv, c_dphi2_0);
        const Real V = m_matter->compute_potential(a_iv, a_vars);
        const Real ricci = a_vars(a_iv, c_ricci_0);
        const Real psim7 = pow(psi, -7), psi4 = pow(psi, 4);
        const Real kinetic =
            geometry.compute_square(out.Abar) / 8. + M_PI * Pi2;
        // The part of K from the screening makes K^2 psi^5 independent of psi
        const Real K_star = a_vars(a_iv, c_K_star_0);
        out.source = kinetic * psim7 - ricci * psi / 8. -
                     out.K * out.K * psi4 * psi / 12. +
                     M_PI * (dphi2 + V * psi4) * psi;
        out.dsource = -7. * kinetic * psim7 / psi - ricci / 8. -
                      5. * K_star * K_star * psi4 / 12. +
                      M_PI * (dphi2 + 5. * V * psi4);

        // The momentum constraint
        const bool has_K = !geometry.is_flat || a_vars(a_iv, c_shell_0) > 0.;
        auto K = [&](const IntVect &iv) { return compute_K(iv, a_dx, a_vars); };
        FOR1(i)
        {
            out.divergence[i] += a_vars(a_iv, c_source1_0 + i);
            out.source_K[i] =
                has_K ? 2. / 3. * pow(psi, 6) * FD::derivative(K, a_iv, a_dx, i)
                      : 0.;
        }
        return out;
    }

    PsiAndAijFunctions *psi_and_Aij_functions;

  private:
    const params_t m_params;
    RotatingStarMatter *m_matter;
    const int m_num_levels;
    const std::array<double, SpaceDim> m_center;

    int m_level = 0;
    bool m_update_sources = false;
    Real m_new_bare_mass = 0.;
    Real m_new_scale = 0.;
    Real m_background_at_star = 0.;
    Real m_old_background = 0., m_old_scale = 0., m_old_mismatch = 0.;
    int m_scale_age = 0;
    std::vector<LevelData<FArrayBox> *> m_levels;
    LevelData<FArrayBox> *m_coarser_vars = nullptr;
    int m_ghost_level = 0;

    Real compute_K(const IntVect &a_iv, const RealVect &a_dx,
                   const FArrayBox &a_vars) const
    {
        const Real shell = a_vars(a_iv, c_shell_0);
        Real out = a_vars(a_iv, c_K_star_0);
        if (shell > 0.)
            out += m_params.sign_of_K * shell *
                   pow(m_matter->compute_psi(a_iv, a_dx, a_vars), -2.5);
        return out;
    }

    //! GRSolver leaves the solution on coarse cells below finer ones as it
    //! comes out of the multigrid solver, which differs from the finer
    //! solution. Coarse cells next to a refinement boundary use it in their
    //! stencils, and the mismatch would give errors in Abar_ij that grow with
    //! resolution. So replace it by the finer solution, interpolated to fourth
    //! order (the mean over the finer cells would only be second order).
    void restrict_to_coarser_levels()
    {
        const Interval comps(c_psi_reg, c_U_0);
        for (int level = m_num_levels - 1; level > 0; --level)
        {
            LevelData<FArrayBox> &fine = *m_levels[level];
            fine.exchange(comps);
            reflect_ghosts(fine, comps);
            DisjointBoxLayout grids;
            coarsen(grids, fine.disjointBoxLayout(), 2);
            LevelData<FArrayBox> coarsened(grids, comps.size());
            DataIterator dit = coarsened.dataIterator();
            for (dit.begin(); dit.ok(); ++dit)
            {
                const FArrayBox &in = fine[dit()];
                FArrayBox &out = coarsened[dit()];
                for (BoxIterator bit(out.box()); bit.ok(); ++bit)
                {
                    for (int comp = 0; comp < comps.size(); ++comp)
                    {
                        out(bit(), comp) = interpolate_to_coarse(
                            in, bit(), comps.begin() + comp);
                    }
                }
            }
            coarsened.copyTo(Interval(0, comps.size() - 1),
                             *m_levels[level - 1], comps);
        }
    }

    static Real interpolate_to_coarse(const FArrayBox &a_fine,
                                      const IntVect &a_coarse_iv,
                                      const int a_comp)
    {
        static const std::array<Real, 4> weight = {-1. / 16., 9. / 16.,
                                                   9. / 16., -1. / 16.};
        Real out = 0.;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                for (int k = 0; k < 4; ++k)
                {
                    const IntVect iv =
                        2 * a_coarse_iv + IntVect(i - 1, j - 1, k - 1);
                    out +=
                        weight[i] * weight[j] * weight[k] * a_fine(iv, a_comp);
                }
        return out;
    }

    // GRSolver only fills one layer of coarse-fine ghosts, quadratically
    void fill_fine_ghosts(LevelData<FArrayBox> &a_vars)
    {
        const Interval comps(c_psi_reg, c_U_0);
        if (m_ghost_level > 0)
        {
            const DisjointBoxLayout &grids = a_vars.disjointBoxLayout();
            const DisjointBoxLayout &coarse_grids =
                m_coarser_vars->disjointBoxLayout();
            FourthOrderCFInterp interpolator;
            interpolator.define(grids, coarse_grids, comps.size(),
                                coarse_grids.physDomain(), 2, 2);
            interpolator.coarseFineInterp(a_vars, *m_coarser_vars,
                                          comps.begin(), comps.begin(),
                                          comps.size());
            a_vars.exchange(comps);
            reflect_ghosts(a_vars, comps);
        }
        m_coarser_vars = &a_vars;
        m_ghost_level = (m_ghost_level + 1) % m_num_levels;
    }

    //! Mixed derivatives next to a reflective boundary also need the ghosts
    //! that lie across it and outside the refined region. As in GRTresna, a
    //! lower boundary is reflective if the centre lies on it.
    void reflect_ghosts(LevelData<FArrayBox> &a_vars,
                        const Interval &a_comps) const
    {
        DataIterator dit = a_vars.dataIterator();
        FOR1(dir)
        {
            if (m_center[dir] != 0.)
                continue;
            for (dit.begin(); dit.ok(); ++dit)
            {
                FArrayBox &vars = a_vars[dit()];
                if (vars.box().smallEnd(dir) >= 0)
                    continue;
                Box ghosts = vars.box();
                ghosts.setBig(dir, -1);
                for (BoxIterator bit(ghosts); bit.ok(); ++bit)
                {
                    IntVect mirror = bit();
                    mirror[dir] = -1 - mirror[dir];
                    for (int comp = a_comps.begin(); comp <= a_comps.end();
                         ++comp)
                    {
                        const Real sign = (comp == c_V1_0 + dir) ? -1. : 1.;
                        vars(bit(), comp) = sign * vars(mirror, comp);
                    }
                }
            }
        }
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
                loc -= m_matter->get_position();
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
        const Real c = m_matter->get_scale();
        const Real psi_iso = m_matter->compute_central_psi();
        const Real psi = c * (psi_iso - 1.) + m_background_at_star;
        pout() << setprecision(12) << "Star: scale " << c
               << ", psi / (scale psi_iso) - 1 at the centre "
               << psi / (c * psi_iso) - 1. << setprecision(6) << endl;
        if (m_matter->get_rescale() != RotatingStarMatter::SOLVED)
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

        // The puncture need not lie on a cell corner, so interpolate linearly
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
                Real weight = 1.;
                FOR1(i) { weight *= max(0., 1. - abs(loc[i]) / a_dx[i]); }
                if (weight > 0.)
                {
                    local[0] += weight;
                    local[1] += weight * (a_vars[dit()](bit(), c_psi_reg) +
                                          a_vars[dit()](bit(), c_psi_fixed_0));
                }
            }
        }
        MPI_Allreduce(local, total, 2, MPI_DOUBLE, MPI_SUM, Chombo_MPI::comm);
        if (total[0] == 0.)
            MayDay::Error("CurvedCTT: puncture not covered by finest level");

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

using RotatingStarSolver = GRSolver<CurvedCTT, RotatingStarMatter>;

// GRTresna's versions of the next two assume its CTTK decomposition and a real
// scalar field

template <>
inline void
Diagnostics<CurvedCTT, RotatingStarMatter>::compute_constraint_terms(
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
        // Avoids 0 / 0 where nothing sources the momentum constraint
        out.setVal(1e-20, c_Mom_abs);
        for (BoxIterator bit((*a_rhs)[dit()].box()); bit.ok(); ++bit)
        {
            const auto terms = method->compute_terms(bit(), a_dx, vars);
            const Real factor = 8. * pow(terms.psi, -5);
            out(bit(), c_Ham) = -factor * (terms.laplacian + terms.source);
            out(bit(), c_Ham_abs) =
                factor * (abs(terms.laplacian) + abs(terms.source));

            const Real psim6 = pow(terms.psi, -6);
            Real Mom2 = 0., Mom_abs2 = 0.;
            FOR1(i)
            {
                const Real Mom_i =
                    psim6 * (terms.divergence[i] - terms.source_K[i]);
                out(bit(), c_Mom1 + i) = Mom_i;
                Mom2 += Mom_i * Mom_i;
                Mom_abs2 +=
                    pow(psim6 * (abs(terms.source_K[i]) +
                                 8. * M_PI *
                                     abs(matter->compute_momentum_density(
                                         bit(), a_dx, vars, i))),
                        2);
            }
            out(bit(), c_Mom) = sqrt(Mom2);
            out(bit(), c_Mom_abs) += sqrt(Mom_abs2);
            out(bit(), c_rho) = matter->compute_emtensor(bit(), a_dx, vars).rho;
        }
    }
}

template <>
inline void set_output_data<CurvedCTT, RotatingStarMatter>(
    LevelData<FArrayBox> &a_grchombo_vars,
    LevelData<FArrayBox> &a_multigrid_vars,
    const SimulationParameters<CurvedCTT, RotatingStarMatter> &a_params,
    const RealVect &a_dx)
{
    DataIterator dit = a_grchombo_vars.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        FArrayBox &out = a_grchombo_vars[dit()];
        const FArrayBox &in = a_multigrid_vars[dit()];

        out.setVal(0.);
        for (BoxIterator bit(in.box()); bit.ok(); ++bit)
        {
            const IntVect iv = bit();
            RealVect loc;
            Grids::get_loc(loc, iv, a_dx, a_params.grid_params.center);

            // a_params has the bare mass from before its adjustment
            auto bh = a_params.psi_and_Aij_params;
            bh.bh1_bare_mass = in(iv, c_BH_bare_mass_0);
            const Real psi = in(iv, c_psi_reg) + in(iv, c_psi_fixed_0) +
                             PsiAndAijFunctions(bh).compute_bowenyork_psi(loc);
            const Real psim6 = pow(psi, -6);

            out(iv, c_chi) = pow(psi, -4);
            out(iv, c_lapse) = pow(psi, -2);
            out(iv, c_K) = in(iv, c_K_0);
            for (int comp = 0; comp < 6; ++comp)
                out(iv, c_h11 + comp) = in(iv, c_h11_0 + comp);
            FOR1(i) { out(iv, c_Gamma1 + i) = in(iv, c_Gamma1_0 + i); }
            for (int comp = 0; comp < 6; ++comp)
                out(iv, c_A11 + comp) = in(iv, c_A11_0 + comp) * psim6;
            out(iv, c_phi_Re) = in(iv, c_phi_Re_0);
            out(iv, c_phi_Im) = in(iv, c_phi_Im_0);
            out(iv, c_Pi_Re) = in(iv, c_Pi_Re_0) * psim6;
            out(iv, c_Pi_Im) = in(iv, c_Pi_Im_0) * psim6;
        }
    }
}

#endif /* CURVEDCTT_HPP_ */
