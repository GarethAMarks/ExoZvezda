/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include "BoostLevel.hpp"
#include "BoostGauge.hpp"
#include "BoxIterator.H"
#include "BoxLoops.hpp"
#include "ComputePack.hpp"
#include "FixedGauge.hpp"
#include "GammaCalculator.hpp"
#include "MatterCCZ4RHS.hpp"
#include "SetValue.hpp"
#include "TraceARemoval.hpp"

namespace
{
//! Sets the lapse and shift to those of BoostGauge
class SetBoostGauge
{
  public:
    SetBoostGauge(const BoostGauge &a_gauge, const double a_dx)
        : m_gauge(a_gauge), m_dx(a_dx)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const std::array<double, CH_SPACEDIM> origin = {0., 0., 0.};
        const Coordinates<data_t> coords(current_cell, m_dx, origin);
        const auto gauge = m_gauge.compute({coords.x, coords.y, coords.z});
        current_cell.store_vars(gauge.lapse, c_lapse);
        current_cell.store_vars(gauge.shift[0], c_shift1);
        current_cell.store_vars(gauge.shift[1], c_shift2);
        current_cell.store_vars(gauge.shift[2], c_shift3);
    }

  private:
    const BoostGauge &m_gauge;
    const double m_dx;
};

//! Kreiss-Oliger dissipation in proportion to the local lapse
class LapseWeightedDissipation
{
  public:
    LapseWeightedDissipation(const double a_sigma, const double a_dx)
        : m_sigma(a_sigma), m_deriv(a_dx)
    {
    }

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const auto &pointers = current_cell.get_box_pointers();
        const auto in = current_cell.get_in_index();
        const auto out = current_cell.get_out_index();
        const data_t factor = m_sigma * abs(current_cell.load_vars(c_lapse));
        for (int comp = 0; comp < NUM_VARS; ++comp)
        {
            // the gauge variables are prescribed
            if (comp >= c_lapse && comp <= c_B3)
                continue;
            data_t sum = 0.;
            FOR(dir)
            {
                sum += m_deriv.template dissipation_term<data_t>(
                    pointers.m_in_ptr[comp], in, pointers.m_in_stride[dir]);
            }
            pointers.m_out_ptr[comp][out] += factor * sum;
        }
    }

  private:
    const double m_sigma;
    const FourthOrderDerivatives m_deriv;
};

class ChiFloor
{
  public:
    ChiFloor(const double a_min_chi) : m_min_chi(a_min_chi) {}

    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        auto chi = current_cell.load_vars(c_chi);
        chi = simd_max(chi, m_min_chi);
        current_cell.store_vars(chi, c_chi);
    }

  private:
    const double m_min_chi;
};

//! Precollapsed lapse and zero shift
class RestoreGauge
{
  public:
    template <class data_t> void compute(Cell<data_t> current_cell) const
    {
        const data_t chi = current_cell.load_vars(c_chi);
        const data_t lapse = sqrt(chi);
        current_cell.store_vars(lapse, c_lapse);
    }
};
} // namespace

const BosonStarSolver &BoostLevel::get_star() const
{
    // The 1D star does not depend on the level, so only solve for it once
    static BosonStarSolver star;
    static bool star_is_solved = false;
    if (!star_is_solved && m_p.rotating_star_file.empty())
    {
        star.set_initialcondition_params(m_p.star_params, m_p.potential_params,
                                         2.2 * m_p.L);
        star.main();
        star_is_solved = true;
    }
    return star;
}

const RotatingBosonStar &BoostLevel::get_rotating_star() const
{
    static const RotatingBosonStar star =
        m_p.rotating_star_file.empty()
            ? RotatingBosonStar()
            : RotatingBosonStar(m_p.rotating_star_file, m_p.star_spin_sign);
    return star;
}

void BoostLevel::initialData()
{
    // The data come from restart_file. This is for levels that it does not
    // have.
    m_state_new.setVal(0.);
}

void BoostLevel::begin_boost()
{
    // The solver leaves Gamma^i = 0
    fillAllGhosts();
    BoxLoops::loop(GammaCalculator(m_dx), m_state_new, m_state_new,
                   EXCLUDE_GHOST_CELLS, disable_simd());
    const auto &grids = m_state_new.disjointBoxLayout();
    m_rhs.define(grids, NUM_VARS, IntVect::Zero);
    m_sum.define(grids, NUM_VARS, IntVect::Zero);
    m_state_old.define(grids, NUM_VARS, m_num_ghosts * IntVect::Unit);
}

void BoostLevel::begin_step()
{
    m_state_new.copyTo(m_state_new.interval(), m_state_old,
                       m_state_old.interval());
    m_sum.setVal(0.);
}

void BoostLevel::fill_evolved_ghosts()
{
    fillAllGhosts(VariableType::evolution, Interval(c_chi, c_Gamma3));
    fillAllGhosts(VariableType::evolution, Interval(c_phi_Re, c_Pi_Im));
}

void BoostLevel::set_gauge(GRLevelData &a_soln, const double a_eta)
{
    const BoostGauge gauge(m_p.boost_params, get_star(), get_rotating_star(),
                           a_eta);
    BoxLoops::loop(SetBoostGauge(gauge, m_dx), a_soln, a_soln,
                   INCLUDE_GHOST_CELLS, disable_simd());
}

void BoostLevel::eval_stage(const double a_eta)
{
    specificEvalRHS(m_state_new, m_rhs, a_eta);
}

void BoostLevel::specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                 const double a_eta)
{
    BoxLoops::loop(
        make_compute_pack(TraceARemoval(), ChiFloor(m_p.boost_min_chi)), a_soln,
        a_soln, INCLUDE_GHOST_CELLS);
    set_gauge(a_soln, a_eta);

    // No constraint damping: its sign would follow that of the lapse
    CCZ4_params_t<FixedGauge::params_t> ccz4_params;
    ccz4_params.kappa1 = 0.;
    ccz4_params.kappa2 = 0.;
    ccz4_params.kappa3 = 0.;
    ccz4_params.covariantZ4 = false;

    ComplexPotential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);
    BoxLoops::loop(MatterCCZ4RHS<ComplexScalarFieldWithPotential, FixedGauge>(
                       complex_scalar_field, ccz4_params, m_dx, 0.,
                       m_p.boost_formulation, m_p.G_Newton),
                   a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
    BoxLoops::loop(LapseWeightedDissipation(m_p.boost_sigma, m_dx), a_soln,
                   a_rhs, EXCLUDE_GHOST_CELLS, disable_simd());
}

void BoostLevel::update_stage(const double a_weight, const double a_next_time)
{
    DataIterator dit = m_state_new.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        const Box &box = m_state_new.disjointBoxLayout()[dit()];
        FArrayBox &soln = m_state_new[dit()];
        m_sum[dit()].plus(m_rhs[dit()], a_weight);
        soln.copy(m_state_old[dit()], box);
        if (a_next_time >= 0.)
            soln.plus(m_rhs[dit()], box, box, a_next_time, 0, 0, NUM_VARS);
        else
            soln.plus(m_sum[dit()], box, box, 1., 0, 0, NUM_VARS);
    }
}

void BoostLevel::restrict_to_coarser()
{
    // Fourth-order interpolation, as in CTTKPinned.hpp. The mean over the finer
    // cells is only second-order accurate.
    const std::array<double, 4> weight = {-1. / 16., 9. / 16., 9. / 16.,
                                          -1. / 16.};
    DisjointBoxLayout grids;
    coarsen(grids, m_state_new.disjointBoxLayout(), 2);
    LevelData<FArrayBox> coarsened(grids, NUM_VARS);
    DataIterator dit = coarsened.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        const FArrayBox &fine = m_state_new[dit()];
        FArrayBox &coarse = coarsened[dit()];
        coarse.setVal(0.);
        for (int k = 0; k < 4; ++k)
            for (int j = 0; j < 4; ++j)
                for (int i = 0; i < 4; ++i)
                {
                    const double factor = weight[i] * weight[j] * weight[k];
                    for (int comp = 0; comp < NUM_VARS; ++comp)
                        for (BoxIterator bit(coarse.box()); bit.ok(); ++bit)
                        {
                            coarse(bit(), comp) +=
                                factor *
                                fine(2 * bit() + IntVect(i - 1, j - 1, k - 1),
                                     comp);
                        }
                }
    }
    BoostLevel *coarser = dynamic_cast<BoostLevel *>(m_coarser_level_ptr);
    coarsened.copyTo(coarser->m_state_new);
}

void BoostLevel::end_boost()
{
    BoxLoops::loop(make_compute_pack(
                       TraceARemoval(), ChiFloor(m_p.boost_min_chi),
                       SetValue(0., Interval(c_Theta, c_Theta)),
                       SetValue(0., Interval(c_shift1, c_B3)), RestoreGauge()),
                   m_state_new, m_state_new, EXCLUDE_GHOST_CELLS,
                   disable_simd());
    fillAllGhosts();
    BoxLoops::loop(GammaCalculator(m_dx), m_state_new, m_state_new,
                   EXCLUDE_GHOST_CELLS, disable_simd());
    fillAllGhosts();
    m_time = 0.;
}

double BoostLevel::get_courant_number(const double a_step) const
{
    // the lapse is close to -X
    double local = 0., global;
    DataIterator dit = m_state_new.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        const Box &box = m_state_new.disjointBoxLayout()[dit()];
        const double x_star = m_p.boost_params.star_position[0];
        local = max(local, abs(box.smallEnd(0) * m_dx - x_star));
        local = max(local, abs((box.bigEnd(0) + 1) * m_dx - x_star));
    }
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, Chombo_MPI::comm);
    return global * a_step / m_dx;
}

double BoostLevel::get_max(const int a_comp) const
{
    double local = 0., global;
    DataIterator dit = m_state_new.dataIterator();
    for (dit.begin(); dit.ok(); ++dit)
    {
        const Box &box = m_state_new.disjointBoxLayout()[dit()];
        const double box_max = m_state_new[dit()].norm(box, 0, a_comp, 1);
        // keeps NaNs
        local = (box_max <= local) ? local : box_max;
    }
    if (local != local)
        local = 1e300;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, Chombo_MPI::comm);
    return global;
}

void BoostLevel::computeTaggingCriterion(FArrayBox &tagging_criterion,
                                         const FArrayBox &, const FArrayBox &)
{
    tagging_criterion.setVal(0.);
}
