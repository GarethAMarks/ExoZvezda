/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include "BHFieldStarLevel.hpp"
#include "AMRReductions.hpp"
#include "BlackHoleFieldStarBinary.hpp"
#include "BosonChiPunctureExtractionTaggingCriterion.hpp"
#include "BoxLoops.hpp"
#include "ComputePack.hpp"
#include "GammaCalculator.hpp"
#include "NanCheck.hpp"
#include "PositiveChiAndAlpha.hpp"
#include "SetValue.hpp"
#include "SmallDataIO.hpp"
#include "TraceARemoval.hpp"

void BHFieldStarLevel::specificAdvance()
{
    BoxLoops::loop(make_compute_pack(TraceARemoval(), PositiveChiAndAlpha()),
                   m_state_new, m_state_new, INCLUDE_GHOST_CELLS);
    if (m_p.nan_check)
        BoxLoops::loop(
            NanCheck(m_dx, m_p.center, "NaNCheck in specific Advance"),
            m_state_new, m_state_new, EXCLUDE_GHOST_CELLS, disable_simd());
}

void BHFieldStarLevel::initialData()
{
    CH_TIME("BHFieldStarLevel::initialData");

    // The star does not depend on the level, so only compute it once
    static StarModel::solution_t star;
    static bool star_is_set = false;
    if (!star_is_set && !star.solve(m_p.star_solver_params, pout()))
        MayDay::Error("BHFieldStarLevel: the star solver failed");
    star_is_set = true;

    BoxLoops::loop(
        make_compute_pack(SetValue(0.0), BlackHoleFieldStarBinary(
                                             m_p.binary_params, star, m_dx)),
        m_state_new, m_state_new, INCLUDE_GHOST_CELLS, disable_simd());
    fillAllGhosts();
    BoxLoops::loop(GammaCalculator(m_dx), m_state_new, m_state_new,
                   EXCLUDE_GHOST_CELLS, disable_simd());
}

void BHFieldStarLevel::compute_diagnostics()
{
    fillAllGhosts();
    BoxLoops::loop(
        make_star_constraints(StarField(m_p.field_params), m_dx, m_p.G_Newton),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}

void BHFieldStarLevel::preCheckpointLevel() { compute_diagnostics(); }

void BHFieldStarLevel::prePlotLevel() { compute_diagnostics(); }

void BHFieldStarLevel::specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                       const double a_time)
{
    BoxLoops::loop(make_compute_pack(TraceARemoval(), PositiveChiAndAlpha()),
                   a_soln, a_soln, INCLUDE_GHOST_CELLS);
    BoxLoops::loop(StarRHS(StarField(m_p.field_params), m_p.ccz4_params, m_dx,
                           m_p.sigma, m_p.formulation, m_p.G_Newton),
                   a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
}

void BHFieldStarLevel::specificUpdateODE(GRLevelData &a_soln,
                                         const GRLevelData &a_rhs, Real a_dt)
{
    BoxLoops::loop(TraceARemoval(), a_soln, a_soln, INCLUDE_GHOST_CELLS);
}

void BHFieldStarLevel::specificPostTimeStep()
{
    CH_TIME("BHFieldStarLevel::specificPostTimeStep");
    const bool first_step = (m_time == 0.0);

    if (at_level_timestep_multiple(0))
        compute_diagnostics();
    if (m_level == 0)
    {
        AMRReductions<VariableType::diagnostic> reductions(m_gr_amr);
        AMRReductions<VariableType::evolution> reductions_ev(m_gr_amr);
        SmallDataIO file(m_p.data_path + "diagnostics", m_dt, m_time,
                         m_restart_time, SmallDataIO::APPEND, first_step);
        file.remove_duplicate_time_data();
        if (first_step)
        {
            file.write_header_line({"particle number", "min chi", "L^2_Ham",
                                    "L^2_Mom", "L^2_Gauss"});
        }
        const double gauss_norm =
            c_Gauss >= 0 ? reductions.norm(c_Gauss, 2, true) : 0.;
        file.write_time_data_line(
            {reductions.sum(c_N), reductions_ev.min(c_chi),
             reductions.norm(c_Ham, 2, true),
             reductions.norm(Interval(c_Mom1, c_Mom3), 2, true), gauss_norm});
    }

    if (m_level == m_p.tracking_level)
    {
        const bool write_coords = at_level_timestep_multiple(0);
        m_star_amr.m_puncture_tracker.execute_tracking(m_time, m_restart_time,
                                                       m_dt, write_coords);
        if (write_coords)
        {
            m_star_amr.m_star_tracker.update();
            m_star_amr.m_star_tracker.write(m_dt, m_time, m_restart_time,
                                            first_step);
        }
        m_star_amr.update_object_coords();
    }
}

void BHFieldStarLevel::computeTaggingCriterion(
    FArrayBox &tagging_criterion, const FArrayBox &current_state,
    const FArrayBox &current_state_diagnostics)
{
    BoxLoops::loop(BosonChiPunctureExtractionTaggingCriterion(
                       m_dx, m_level, m_p.object_max_levels,
                       m_p.extraction_params, m_star_amr.m_object_coords, false,
                       true,
                       {m_p.object_box_widths[0], m_p.object_box_widths[1]},
                       {m_p.binary_params.bh_mass, m_p.star_mass}),
                   current_state, tagging_criterion);
}
