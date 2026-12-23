/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CTTKPINNED_HPP_
#define CTTKPINNED_HPP_

// GRTresna's headers rely on being included after this one
#include "RestFrameMatter.hpp"

#include "FourthOrderCFInterp.H"
#include "GRParmParse.hpp"
#include "GRSolver.hpp"
#include "Grids.hpp"
#include "PsiAndAijFunctions.hpp"
#include "WriteOutput.H"

/*
 * GRTresna method for a black hole and a boson star in the rest frame of the
 * star, where the star is conformally flat. In between GRTresna's CTTK (psi
 * prescribed, Hamiltonian constraint solved for K) and CTTKHybrid (K
 * prescribed, solved for psi):
 *
 *   psi  = psi_star + delta + u ,
 *   K^2  = 12 psi^-5 Lap delta ,
 *   Lap u = - Abar_ij Abar_ij psi^-7 / 8 - 2 pi psi^5 rho - Lap psi_star ,
 *   d_j Abar_ij = (2/3) psi^6 d_i K .
 *
 * With pin_star = 1, delta is the puncture of ScreenedPuncture.hpp: it vanishes
 * around the star, and K^2 cannot become negative. With pin_star = 0, delta is
 * the bare puncture, so K = 0 and the momentum constraint is solved by the
 * Bowen-York solution alone. u only contains the small effects of the momentum
 * and of the change of the black hole's volume element.
 *
 * Abar_ij is the Bowen-York solution plus (L W)_ij, with W from the compact
 * ansatz of Baumgarte & Shapiro, Eq. (B.7), about the centre of the star,
 *
 *   Lap V_i = (2/3) psi^6 d_i K ,   Lap U = - x^i Lap V_i ,
 *   W_i = (7/8) V_i - (1/8) (d_i U + x^k d_i V_k) .
 *
 * u, V_i and U are found by under-relaxed Newton (u) and fixed-point (V_i, U)
 * iterations with fourth-order residuals and second-order linear solves, as in
 * BHBSBowenYork/CTTMaximal.hpp. The bare mass is adjusted such that the ADM
 * mass measured at the puncture is BH_target_mass.
 */
class CTTKPinned
{
  public:
    struct params_t
    {
        Real target_mass; // zero to keep the bare mass fixed
        Real mass_tolerance;
        Real relaxation; // multiplies the updates
        int sign_of_K;   // 1 = contracting (K > 0 in GRChombo's convention)
        bool deactivate_zero_mode; // read by GRSolver. True means that it adds
                                   // the solution of each linear solve to V_i
                                   // and U, instead of replacing them.
    };

    static void read_params(GRParmParse &pp, params_t &a_params)
    {
        pp.load("BH_target_mass", a_params.target_mass, 0.);
        pp.load("BH_mass_tolerance", a_params.mass_tolerance, 1e-10);
        pp.load("relaxation", a_params.relaxation, 0.7);
        pp.load("sign_of_K", a_params.sign_of_K, 1);
        a_params.deactivate_zero_mode = true;
    }

    CTTKPinned(const params_t &a_params, RestFrameMatter *a_matter,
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
            m_update_sources = m_new_bare_mass > 0.;
            if (m_update_sources)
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
        {
            restrict_to_coarser_levels();
            measure_black_hole(*a_multigrid_vars, a_dx);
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
            set_Aij_and_K(box, rhs.box(), a_dx);
            for (BoxIterator bit(rhs.box()); bit.ok(); ++bit)
            {
                const Terms terms = compute_terms(bit(), a_dx, box);
                rhs(bit(), c_psi) =
                    -m_params.relaxation * (terms.laplacian + terms.source);
                aCoef(bit(), c_psi) = terms.dsource;

                const RealVect x = star_coords(bit(), a_dx);
                Real x_dot_source = 0.;
                FOR1(i)
                {
                    rhs(bit(), c_V1 + i) =
                        -m_params.relaxation *
                        (terms.laplacian_V[i] - terms.source_V[i]);
                    x_dot_source += x[i] * terms.source_V[i];
                }
                rhs(bit(), c_U) =
                    -m_params.relaxation *
                    (laplacian(bit(), a_dx, box, c_U_0) + x_dot_source);
            }
        }
    }

    struct Terms
    {
        Real psi;
        Real laplacian, source, dsource; // Lap psi + source = 0
        Tensor<1, Real> laplacian_V, source_V;
    };

    //! Both constraints, without the terms K^2 and Lap delta, which cancel
    Terms compute_terms(const IntVect &a_iv, const RealVect &a_dx,
                        const FArrayBox &a_vars) const
    {
        Terms out;
        const Real psi = m_matter->compute_psi(a_iv, a_dx, a_vars);
        out.psi = psi;
        out.laplacian = laplacian(a_iv, a_dx, a_vars, c_psi_reg) +
                        a_vars(a_iv, c_lap_psi_star_0);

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
            RestFrameMatter::compute_mod_phi(a_iv, a_vars));

        const Real psim7 = pow(psi, -7), psi4 = pow(psi, 4);
        const Real kinetic = A2 / 8. + M_PI * Pi2;
        out.source = kinetic * psim7 + M_PI * (dphi2 + V * psi4) * psi;
        out.dsource =
            -7. * kinetic * psim7 / psi + M_PI * (dphi2 + 5. * V * psi4);

        // The star is at rest, so K is the only source of momentum
        FOR1(i)
        {
            out.laplacian_V[i] = laplacian(a_iv, a_dx, a_vars, c_V1_0 + i);
            out.source_V[i] = 0.;
        }
        if (a_vars(a_iv, c_shell_0) > 0.)
        {
            const Real psi6 = pow(psi, 6);
            FOR1(i)
            {
                const IntVect e = BASISV(i);
                const Real dK = (8. * (compute_K(a_iv + e, a_dx, a_vars) -
                                       compute_K(a_iv - e, a_dx, a_vars)) -
                                 compute_K(a_iv + 2 * e, a_dx, a_vars) +
                                 compute_K(a_iv - 2 * e, a_dx, a_vars)) /
                                (12. * a_dx[i]);
                out.source_V[i] = 2. / 3. * psi6 * dK;
            }
        }
        return out;
    }

    PsiAndAijFunctions *psi_and_Aij_functions;

  private:
    const params_t m_params;
    RestFrameMatter *m_matter;
    const int m_num_levels;
    const std::array<double, SpaceDim> m_center;

    int m_level = 0;
    bool m_update_sources = false;
    Real m_new_bare_mass = 0.;
    std::vector<LevelData<FArrayBox> *> m_levels;
    LevelData<FArrayBox> *m_coarser_vars = nullptr;
    int m_ghost_level = 0;

    RealVect star_coords(const IntVect &a_iv, const RealVect &a_dx) const
    {
        RealVect loc;
        Grids::get_loc(loc, a_iv, a_dx, m_center);
        return loc - m_matter->get_star().get_position();
    }

    Real compute_K(const IntVect &a_iv, const RealVect &a_dx,
                   const FArrayBox &a_vars) const
    {
        const Real shell = a_vars(a_iv, c_shell_0);
        if (shell == 0.)
            return 0.;
        return m_params.sign_of_K * shell *
               pow(m_matter->compute_psi(a_iv, a_dx, a_vars), -2.5);
    }

    void set_Aij_and_K(FArrayBox &a_vars, const Box &a_box,
                       const RealVect &a_dx) const
    {
        for (BoxIterator bit(a_box); bit.ok(); ++bit)
        {
            const IntVect iv = bit();
            RealVect loc;
            Grids::get_loc(loc, iv, a_dx, m_center);
            Tensor<2, Real> A;
            psi_and_Aij_functions->compute_bowenyork_Aij(A, loc);

            const RealVect x = star_coords(iv, a_dx);
            Tensor<2, Real> dW; // d_j W_i up to its antisymmetric part
            Real trace = 0.;
            FOR2(i, j)
            {
                dW[i][j] =
                    0.75 * derivative(iv, a_dx, a_vars, c_V1_0 + i, j) -
                    0.125 * second_derivative(iv, a_dx, a_vars, c_U_0, i, j);
                FOR1(k)
                {
                    dW[i][j] -=
                        0.125 * x[k] *
                        second_derivative(iv, a_dx, a_vars, c_V1_0 + k, i, j);
                }
            }
            FOR1(i) { trace += dW[i][i]; }
            FOR2(i, j)
            {
                A[i][j] += dW[i][j] + dW[j][i] -
                           2. / 3. * TensorAlgebra::delta(i, j) * trace;
            }
            a_vars(iv, c_A11_0) = A[0][0];
            a_vars(iv, c_A12_0) = A[0][1];
            a_vars(iv, c_A13_0) = A[0][2];
            a_vars(iv, c_A22_0) = A[1][1];
            a_vars(iv, c_A23_0) = A[1][2];
            a_vars(iv, c_A33_0) = A[2][2];
            a_vars(iv, c_K_0) = compute_K(iv, a_dx, a_vars);
        }
    }

    // Fourth-order finite differences

    static Real derivative(const IntVect &a_iv, const RealVect &a_dx,
                           const FArrayBox &a_vars, const int a_comp,
                           const int a_dir)
    {
        const IntVect e = BASISV(a_dir);
        return (8. * (a_vars(a_iv + e, a_comp) - a_vars(a_iv - e, a_comp)) -
                a_vars(a_iv + 2 * e, a_comp) + a_vars(a_iv - 2 * e, a_comp)) /
               (12. * a_dx[a_dir]);
    }

    static Real second_derivative(const IntVect &a_iv, const RealVect &a_dx,
                                  const FArrayBox &a_vars, const int a_comp,
                                  const int a_dir1, const int a_dir2)
    {
        const IntVect e = BASISV(a_dir1);
        if (a_dir1 == a_dir2)
        {
            return (-30. * a_vars(a_iv, a_comp) +
                    16. *
                        (a_vars(a_iv + e, a_comp) + a_vars(a_iv - e, a_comp)) -
                    a_vars(a_iv + 2 * e, a_comp) -
                    a_vars(a_iv - 2 * e, a_comp)) /
                   (12. * a_dx[a_dir1] * a_dx[a_dir1]);
        }
        return (8. * (derivative(a_iv + e, a_dx, a_vars, a_comp, a_dir2) -
                      derivative(a_iv - e, a_dx, a_vars, a_comp, a_dir2)) -
                derivative(a_iv + 2 * e, a_dx, a_vars, a_comp, a_dir2) +
                derivative(a_iv - 2 * e, a_dx, a_vars, a_comp, a_dir2)) /
               (12. * a_dx[a_dir1]);
    }

    static Real laplacian(const IntVect &a_iv, const RealVect &a_dx,
                          const FArrayBox &a_vars, const int a_comp)
    {
        Real out = 0.;
        FOR1(i) { out += second_derivative(a_iv, a_dx, a_vars, a_comp, i, i); }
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
            MayDay::Error("CTTKPinned: puncture not covered by finest level");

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

using RestFrameSolver = GRSolver<CTTKPinned, RestFrameMatter>;

// GRTresna's versions of the next two assume its CTTK decomposition and a real
// scalar field

template <>
inline void Diagnostics<CTTKPinned, RestFrameMatter>::compute_constraint_terms(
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
                    psim6 * (terms.laplacian_V[i] - terms.source_V[i]);
                out(bit(), c_Mom1 + i) = Mom_i;
                Mom2 += Mom_i * Mom_i;
                Mom_abs2 += pow(psim6 * (abs(terms.laplacian_V[i]) +
                                         abs(terms.source_V[i])),
                                2);
            }
            out(bit(), c_Mom) = sqrt(Mom2);
            out(bit(), c_Mom_abs) += sqrt(Mom_abs2);
            out(bit(), c_rho) = matter->compute_emtensor(bit(), a_dx, vars).rho;
        }
    }
}

template <>
inline void set_output_data<CTTKPinned, RestFrameMatter>(
    LevelData<FArrayBox> &a_grchombo_vars,
    LevelData<FArrayBox> &a_multigrid_vars,
    const SimulationParameters<CTTKPinned, RestFrameMatter> &a_params,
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
            const Real psi = in(iv, c_psi_reg) + in(iv, c_psi_fixed_0) +
                             PsiAndAijFunctions(bh).compute_bowenyork_psi(loc);
            const Real psim6 = pow(psi, -6);

            out(iv, c_chi) = pow(psi, -4);
            out(iv, c_lapse) = pow(psi, -2);
            out(iv, c_K) = in(iv, c_K_0);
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

#endif /* CTTKPINNED_HPP_ */
