/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// Boosts data from the rest frame of the star to the frame of the binary. See
// BoostGauge.hpp and ../README.md.

#include "parstream.H"
#include <iostream>

#include "BoostAMR.hpp"
#include "BoostLevel.hpp"
#include "DefaultLevelFactory.hpp"
#include "GRParmParse.hpp"
#include "SetupFunctions.hpp"
#include "SimulationParameters.hpp"

int main(int argc, char *argv[])
{
    mainSetup(argc, argv);
    {
        GRParmParse pp(argc - 2, argv + 2, NULL, argv[1]);
        SimulationParameters sim_params(pp);

        BoostAMR amr;
        DefaultLevelFactory<BoostLevel> level_factory(amr, sim_params);
        setupAMRObject(amr, level_factory);

        amr.run_boost(sim_params.boost_params.get_total_rapidity(),
                      sim_params.boost_steps,
                      sim_params.hdf5_path + sim_params.output_filename);
    }
    mainFinalize();
    return 0;
}
