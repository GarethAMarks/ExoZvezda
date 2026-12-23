/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// Chombo includes
#include "CH_Timer.H"
#include "parstream.H"

// System includes
#include <chrono>
#include <iostream>

#include "DefaultLevelFactory.hpp"
#include "GRAMR.hpp"
#include "GRParmParse.hpp"
#include "MultiLevelTask.hpp"
#include "SetupFunctions.hpp"
#include "SimulationParameters.hpp"

// Problem specific includes:
#include "BHBSBinaryLevel.hpp"

// Black hole and star tracking
#include "BHBSAMR.hpp"

int runGRChombo(int argc, char *argv[])
{
    // Load the parameter file and construct the SimulationParameter class
    // To add more parameters edit the SimulationParameters file.
    char *in_file = argv[1];
    GRParmParse pp(argc - 2, argv + 2, NULL, in_file);
    SimulationParameters sim_params(pp);

    BHBSBinaryLevel::set_asymptotic_metric(sim_params);

    // The line below selects the problem that is simulated
    // (To simulate a different problem, define a new child of AMRLevel
    // and an associated LevelFactory)
    BHBSAMR bhbs_amr;

    // The tagging criterion needs the positions, so this has to come before
    // setupAMRObject
    bhbs_amr.m_puncture_tracker.initial_setup(
        {sim_params.binary_params.bh_position}, "puncture",
        sim_params.data_path, sim_params.tracking_level);
    bhbs_amr.m_star_centroid_tracker.initial_setup(
        sim_params.star_tracker_params, sim_params.binary_params.star_position,
        sim_params.data_path + "star_centroid");
    bhbs_amr.update_object_coords();

    DefaultLevelFactory<BHBSBinaryLevel> binary_level_fact(bhbs_amr,
                                                           sim_params);
    setupAMRObject(bhbs_amr, binary_level_fact);

    // Instantiate AMR interpolator for mass/GW extraction
    AMRInterpolator<Lagrange<4>> interpolator(
        bhbs_amr, sim_params.origin, sim_params.dx, sim_params.boundary_params,
        sim_params.verbosity);
    bhbs_amr.set_interpolator(&interpolator);

    // must be after interpolator is set
    if (sim_params.track_objects)
    {
        bhbs_amr.m_puncture_tracker.restart_punctures();
        bhbs_amr.m_star_centroid_tracker.restart();
        bhbs_amr.update_object_coords();
    }

#ifdef USE_AHFINDER
    if (sim_params.AH_activate)
    {
        AHSurfaceGeometry sph(sim_params.binary_params.bh_position);
        bhbs_amr.m_ah_finder.add_ah(sph, sim_params.AH_initial_guess,
                                    sim_params.AH_params);
    }
#endif

    using Clock = std::chrono::steady_clock;
    using Minutes = std::chrono::duration<double, std::ratio<60, 1>>;

    std::chrono::time_point<Clock> start_time = Clock::now();

    // Add a scheduler to call specificPostTimeStep on every AMRLevel at t=0
    auto task = [](GRAMRLevel *level)
    {
        if (level->time() == 0.)
            level->specificPostTimeStep();
    };
    // call 'now' really now
    MultiLevelTaskPtr<> call_task(task);
    call_task.execute(bhbs_amr);

    // Engage! Run the evolution.
    bhbs_amr.run(sim_params.stop_time, sim_params.max_steps);

    auto now = Clock::now();
    auto duration = std::chrono::duration_cast<Minutes>(now - start_time);
    pout() << "Total simulation time (mins): " << duration.count() << ".\n";

    bhbs_amr.conclude();

    // Write Chombo timer report
    CH_TIMER_REPORT();

    return 0;
}

int main(int argc, char *argv[])
{
    mainSetup(argc, argv);

    int status = runGRChombo(argc, argv);

    if (status == 0)
        pout() << "GRChombo finished." << std::endl;
    else
        pout() << "GRChombo failed with return code " << status << std::endl;

    mainFinalize();
    return status;
}
