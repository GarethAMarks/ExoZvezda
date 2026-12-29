/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// General includes common to most GR problems
#include "BHBSBinaryLevel.hpp"
#include "BoxLoops.hpp"
#include "GammaCalculator.hpp"
#include "NanCheck.hpp"
#include "PositiveChiAndAlpha.hpp"
#include "TraceARemoval.hpp"

// For RHS update
#include "MatterCCZ4.hpp"
#include "SixthOrderDerivatives.hpp"

// For constraints calculation
#include "NewConstraints.hpp"
#include "NewMatterConstraints.hpp"

// For tag cells
#include "BosonChiPunctureExtractionTaggingCriterion.hpp"

// Problem specific includes
#include "BlackHoleBosonStarBinary.hpp"
#include "ComplexPotential.hpp"
#include "ComplexScalarField.hpp"
#include "ComputePack.hpp"
#include "SetValue.hpp"

// For GW extraction
#include "MatterWeyl4.hpp"
#include "WeylExtraction.hpp"

// For Noether Charge calculation
#include "NoetherCharge.hpp"
#include "SmallDataIO.hpp"

// For Chombo grid functions
#include "AMRReductions.hpp"

void BHBSBinaryLevel::set_asymptotic_metric(SimulationParameters &a_params)
{
    // The constant metric shift also applies far from the binary, where the
    // Sommerfeld boundaries would otherwise drive the metric back to 1
    if (a_params.binary_params.correction == BlackHoleBosonStarBinary::METRIC)
    {
        const auto far_metric =
            BlackHoleBosonStarBinary::get_far_metric(a_params.binary_params);
        const double lambda =
            cbrt(far_metric[0] * far_metric[1] * far_metric[2]);
        auto &values = a_params.boundary_params.vars_asymptotic_values;
        values[c_chi] = 1. / lambda;
        values[c_h11] = far_metric[0] / lambda;
        values[c_h22] = far_metric[1] / lambda;
        values[c_h33] = far_metric[2] / lambda;
        values[c_lapse] = 1. / sqrt(lambda);
        pout() << "Outer boundary: chi = " << values[c_chi]
               << ", h11 = " << values[c_h11] << ", h22 = " << values[c_h22]
               << ", h33 = " << values[c_h33] << ", lapse = " << values[c_lapse]
               << endl;
    }
}

// Things to do at each advance step, after the RK4 is calculated
void BHBSBinaryLevel::specificAdvance()
{
    // Enforce trace free A_ij and positive chi and alpha
    BoxLoops::loop(make_compute_pack(TraceARemoval(), PositiveChiAndAlpha()),
                   m_state_new, m_state_new, INCLUDE_GHOST_CELLS);

    // Check for nan's
    if (m_p.nan_check)
        BoxLoops::loop(
            NanCheck(m_dx, m_p.center, "NaNCheck in specific Advance"),
            m_state_new, m_state_new, EXCLUDE_GHOST_CELLS, disable_simd());
}

// Initial data for field and metric variables
void BHBSBinaryLevel::initialData()
{
    CH_TIME("BHBSBinaryLevel::initialData");
    if (m_verbosity)
        pout() << "BHBSBinaryLevel::initialData " << m_level << endl;

    // The star does not depend on the level, so only compute it once
    static BosonStarSolver star;
    static RotatingBosonStar rotating_star;
    static bool star_is_set = false;
    const bool is_rotating = !m_p.rotating_star_file.empty();
    if (!star_is_set && is_rotating)
    {
        rotating_star =
            RotatingBosonStar(m_p.rotating_star_file, m_p.star_spin_sign);
        pout() << std::setprecision(10)
               << "Rotating star: mass = " << rotating_star.get_mass()
               << ", Noether charge = " << rotating_star.get_charge()
               << ", spin = " << rotating_star.get_spin()
               << ", frequency = " << rotating_star.get_frequency() << endl;
    }
    else if (!star_is_set)
    {
        // L is the longest side of the box, so 2 L reaches past every corner
        star.set_initialcondition_params(m_p.star_params, m_p.potential_params,
                                         2. * m_p.L);
        star.main();
        pout() << std::setprecision(10) << "Star: A(0) = " << star.A[0]
               << ", mass = " << star.boson_mass[m_p.star_params.gridpoints - 1]
               << ", frequency = " << star.get_BSfrequency()
               << ", isotropic r_99.9 = " << star.radius << endl;
    }
    star_is_set = true;

    const BlackHoleBosonStarBinary binary =
        is_rotating
            ? BlackHoleBosonStarBinary(m_p.binary_params, m_p.star_params.phase,
                                       rotating_star, m_dx)
            : BlackHoleBosonStarBinary(m_p.binary_params, m_p.star_params.phase,
                                       star, m_dx);
    if (m_level == 0)
    {
        pout() << "delta lambda at the centre of the star = "
               << binary.get_delta_lambda() << endl;
    }

    // First set everything to zero, as we do not want undefined values in
    // constraints. Then set the binary data.
    BoxLoops::loop(make_compute_pack(SetValue(0.0), binary), m_state_new,
                   m_state_new, INCLUDE_GHOST_CELLS, disable_simd());

    fillAllGhosts();
    BoxLoops::loop(GammaCalculator(m_dx), m_state_new, m_state_new,
                   EXCLUDE_GHOST_CELLS, disable_simd());
}

// Things to do before outputting a checkpoint file
void BHBSBinaryLevel::preCheckpointLevel()
{
    CH_TIME("BHBSBinaryLevel::preCheckpointLevel");

    fillAllGhosts();
    ComplexPotential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);
    BoxLoops::loop(
        make_compute_pack(MatterWeyl4<ComplexScalarFieldWithPotential>(
                              complex_scalar_field,
                              m_p.extraction_params.extraction_center, m_dx,
                              m_p.formulation, m_p.G_Newton),
                          MatterConstraints<ComplexScalarFieldWithPotential>(
                              complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                              Interval(c_Mom1, c_Mom3)),
                          NoetherCharge()),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}

// Things to do before outputting a plot file
void BHBSBinaryLevel::prePlotLevel()
{
    CH_TIME("BHBSBinaryLevel::prePlotLevel");

    fillAllGhosts();
    ComplexPotential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);
    BoxLoops::loop(
        make_compute_pack(MatterWeyl4<ComplexScalarFieldWithPotential>(
                              complex_scalar_field,
                              m_p.extraction_params.extraction_center, m_dx,
                              m_p.formulation, m_p.G_Newton),
                          MatterConstraints<ComplexScalarFieldWithPotential>(
                              complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                              Interval(c_Mom1, c_Mom3)),
                          NoetherCharge()),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}

// Things to do in RHS update, at each RK4 step
void BHBSBinaryLevel::specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                      const double a_time)
{
    // Enforce trace free A_ij and positive chi and alpha
    BoxLoops::loop(make_compute_pack(TraceARemoval(), PositiveChiAndAlpha()),
                   a_soln, a_soln, INCLUDE_GHOST_CELLS);

    // Calculate MatterCCZ4 right hand side with matter_t = ComplexScalarField
    // We don't want undefined values floating around in the constraints so
    // zero these
    ComplexPotential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);
    if (m_p.max_spatial_derivative_order == 4)
    {
        BoxLoops::loop(MatterCCZ4RHS<ComplexScalarFieldWithPotential,
                                     MovingPunctureGauge,
                                     FourthOrderDerivatives>(
                           complex_scalar_field, m_p.ccz4_params, m_dx,
                           m_p.sigma, m_p.formulation, m_p.G_Newton),
                       a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
    }
    else if (m_p.max_spatial_derivative_order == 6)
    {
        BoxLoops::loop(MatterCCZ4RHS<ComplexScalarFieldWithPotential,
                                     MovingPunctureGauge,
                                     SixthOrderDerivatives>(
                           complex_scalar_field, m_p.ccz4_params, m_dx,
                           m_p.sigma, m_p.formulation, m_p.G_Newton),
                       a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
    }
}

// Things to do at ODE update, after soln + rhs
void BHBSBinaryLevel::specificUpdateODE(GRLevelData &a_soln,
                                        const GRLevelData &a_rhs, Real a_dt)
{
    // Enforce trace free A_ij
    BoxLoops::loop(TraceARemoval(), a_soln, a_soln, INCLUDE_GHOST_CELLS);
}

void BHBSBinaryLevel::specificPostTimeStep()
{
    CH_TIME("BHBSBinaryLevel::specificPostTimeStep");

    bool first_step = (m_time == 0.0);

    // First compute the Weyl4 +
    // constraints
    fillAllGhosts();
    ComplexPotential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);

    BoxLoops::loop(MatterWeyl4<ComplexScalarFieldWithPotential>(
                       complex_scalar_field,
                       m_p.extraction_params.extraction_center, m_dx,
                       m_p.formulation, m_p.G_Newton),
                   m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);

    BoxLoops::loop(MatterConstraints<ComplexScalarFieldWithPotential>(
                       complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                       Interval(c_Mom1, c_Mom3)),
                   m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);

    if (m_p.activate_extraction == 1 &&
        at_level_timestep_multiple(
            m_p.extraction_params.min_extraction_level()))
    {
        CH_TIME("BHBSBinaryLevel::specificPostTimeStep::MatterWeyl4");

        // Do the extraction on the min extraction level
        if (m_level == m_p.extraction_params.min_extraction_level())
        {
            if (m_verbosity)
            {
                pout() << "BHBSBinaryLevel::specificPostTimeStep:"
                          " Extracting gravitational waves."
                       << endl;
            }

            // Refresh the interpolator and do the interpolation
            m_gr_amr.m_interpolator->refresh();
            WeylExtraction gw_extraction(m_p.extraction_params, m_dt, m_time,
                                         first_step, m_restart_time);
            gw_extraction.execute_query(m_gr_amr.m_interpolator);
        }
    }

    // Noether charge, max mod phi, min chi, constraint violations
    if (at_level_timestep_multiple(0))
    {
        BoxLoops::loop(NoetherCharge(), m_state_new, m_state_diagnostics,
                       EXCLUDE_GHOST_CELLS);
    }
    if (m_level == 0)
    {
        AMRReductions<VariableType::diagnostic> amr_reductions(m_gr_amr);
        AMRReductions<VariableType::evolution> amr_reductions_ev(m_gr_amr);
        if (m_p.calculate_noether_charge)
        {
            // Compute volume weighted Noether charge integral
            double noether_charge = amr_reductions.sum(c_N);
            SmallDataIO noether_charge_file(m_p.data_path + "NoetherCharge",
                                            m_dt, m_time, m_restart_time,
                                            SmallDataIO::APPEND, first_step);
            noether_charge_file.remove_duplicate_time_data();
            if (m_time == 0.)
            {
                noether_charge_file.write_header_line({"Noether Charge"});
            }
            noether_charge_file.write_time_data_line({noether_charge});
        }

        // Compute the maximum of mod_phi
        double mod_phi_max = amr_reductions.max(c_mod_phi);
        SmallDataIO mod_phi_max_file(m_p.data_path + "mod_phi_max", m_dt,
                                     m_time, m_restart_time,
                                     SmallDataIO::APPEND, first_step);
        mod_phi_max_file.remove_duplicate_time_data();
        if (m_time == 0.)
        {
            mod_phi_max_file.write_header_line({"max mod phi"});
        }
        mod_phi_max_file.write_time_data_line({mod_phi_max});

        // Compute the min of \chi
        double min_chi = amr_reductions_ev.min(c_chi);
        SmallDataIO min_chi_file(m_p.data_path + "min_chi", m_dt, m_time,
                                 m_restart_time, SmallDataIO::APPEND,
                                 first_step);
        min_chi_file.remove_duplicate_time_data();
        if (m_time == 0.)
        {
            min_chi_file.write_header_line({"min chi"});
        }
        min_chi_file.write_time_data_line({min_chi});

        // Constraints below
        double L2_Ham = amr_reductions.norm(c_Ham, 2, true);
        double L2_Mom = amr_reductions.norm(Interval(c_Mom1, c_Mom3), 2, true);
        double L1_Ham = amr_reductions.norm(c_Ham, 1, true);
        double L1_Mom = amr_reductions.norm(Interval(c_Mom1, c_Mom3), 1, true);
        SmallDataIO constraints_file(m_p.data_path + "constraint_norms", m_dt,
                                     m_time, m_restart_time,
                                     SmallDataIO::APPEND, first_step);
        constraints_file.remove_duplicate_time_data();
        if (first_step)
        {
            constraints_file.write_header_line({
                "L^2_Ham",
                "L^2_Mom",
                "L^1_Ham",
                "L^1_Mom",
            });
        }
        constraints_file.write_time_data_line({L2_Ham, L2_Mom, L1_Ham, L1_Mom});
    }

    if (m_p.track_objects && m_level == m_p.tracking_level)
    {
        CH_TIME("BHBSBinaryLevel::specificPostTimeStep::tracking");
        const bool write_coords = at_level_timestep_multiple(0);
        m_bhbs_amr.m_puncture_tracker.execute_tracking(m_time, m_restart_time,
                                                       m_dt, write_coords);

        if (m_time > 0.)
        {
            auto &star_tracker = m_bhbs_amr.m_star_centroid_tracker;
            // once the star has been swallowed, keep its label on the BH
            if (!star_tracker.update())
            {
                star_tracker.set_position(
                    m_bhbs_amr.m_puncture_tracker.get_puncture_coords()[0]);
            }
            if (write_coords)
                star_tracker.write(m_dt, m_time, m_restart_time);
        }
        m_bhbs_amr.update_object_coords();
    }

#ifdef USE_AHFINDER
    if (m_p.AH_activate && m_level == m_p.AH_params.level_to_run)
    {
        if (m_p.AH_set_origins_to_punctures && m_p.track_objects)
        {
            m_bhbs_amr.m_ah_finder.set_origins(
                m_bhbs_amr.m_puncture_tracker.get_puncture_coords());
        }
        m_bhbs_amr.m_ah_finder.solve(m_dt, m_time, m_restart_time);
    }
#endif
}

void BHBSBinaryLevel::computeTaggingCriterion(
    FArrayBox &tagging_criterion, const FArrayBox &current_state,
    const FArrayBox &current_state_diagnostics)
{
    BoxLoops::loop(BosonChiPunctureExtractionTaggingCriterion(
                       m_dx, m_level, m_p.object_max_levels,
                       m_p.extraction_params, m_bhbs_amr.m_object_coords,
                       m_p.activate_extraction, true,
                       {m_p.object_box_widths[0], m_p.object_box_widths[1]},
                       {m_p.binary_params.bh_mass, m_p.star_mass}),
                   current_state, tagging_criterion);
}
