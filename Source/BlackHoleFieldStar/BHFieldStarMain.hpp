/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BHFIELDSTARMAIN_HPP_
#define BHFIELDSTARMAIN_HPP_

// The main function of the examples with a black hole and a Proca or Dirac star

#include "CH_Timer.H"
#include "parstream.H"

#include "BHFieldStarAMR.hpp"
#include "BHFieldStarLevel.hpp"
#include "DefaultLevelFactory.hpp"
#include "GRParmParse.hpp"
#include "MultiLevelTask.hpp"
#include "SetupFunctions.hpp"
#include "SimulationParameters.hpp"

int runGRChombo(int argc, char *argv[])
{
    GRParmParse pp(argc - 2, argv + 2, NULL, argv[1]);
    SimulationParameters sim_params(pp);

    // The tagging criterion needs the positions, so this has to come before
    // setupAMRObject
    BHFieldStarAMR amr;
    amr.m_puncture_tracker.initial_setup({sim_params.binary_params.bh_position},
                                         "puncture", sim_params.data_path,
                                         sim_params.tracking_level);
    amr.m_star_tracker.initial_setup(sim_params.binary_params.star_position,
                                     sim_params.star_track_width,
                                     sim_params.data_path + "star");
    amr.update_object_coords();

    DefaultLevelFactory<BHFieldStarLevel> level_factory(amr, sim_params);
    setupAMRObject(amr, level_factory);

    AMRInterpolator<Lagrange<4>> interpolator(
        amr, sim_params.origin, sim_params.dx, sim_params.boundary_params,
        sim_params.verbosity);
    amr.set_interpolator(&interpolator);
    amr.m_puncture_tracker.restart_punctures();
    amr.m_star_tracker.restart();
    amr.update_object_coords();

    // Call specificPostTimeStep on every AMRLevel at t = 0
    auto task = [](GRAMRLevel *level)
    {
        if (level->time() == 0.)
            level->specificPostTimeStep();
    };
    MultiLevelTaskPtr<> call_task(task);
    call_task.execute(amr);

    amr.run(sim_params.stop_time, sim_params.max_steps);
    amr.conclude();
    CH_TIMER_REPORT();
    return 0;
}

int main(int argc, char *argv[])
{
    mainSetup(argc, argv);
    const int status = runGRChombo(argc, argv);
    if (status == 0)
        pout() << "GRChombo finished." << std::endl;
    else
        pout() << "GRChombo failed with return code " << status << std::endl;
    mainFinalize();
    return status;
}

#endif /* BHFIELDSTARMAIN_HPP_ */
