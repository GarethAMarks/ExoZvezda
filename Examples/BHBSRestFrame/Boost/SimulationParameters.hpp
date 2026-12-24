/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOOSTSIMULATIONPARAMETERS_HPP_
#define BOOSTSIMULATIONPARAMETERS_HPP_

#include "BoostParams.hpp"

// The parameters of the binary are those of BHBSBinary
#define SimulationParameters BHBSBinaryParameters
#include "../../BHBSBinary/SimulationParameters.hpp"
#undef SimulationParameters

class SimulationParameters : public BHBSBinaryParameters
{
  public:
    SimulationParameters(GRParmParse &pp) : BHBSBinaryParameters(pp)
    {
        // Equal steps in rapidity, the same on all levels
        pp.load("boost_steps", boost_steps);
        // Kreiss-Oliger dissipation, relative to the local lapse
        pp.load("boost_sigma", boost_sigma, 0.3);
        pp.load("boost_formulation", boost_formulation, 0);
        pp.load("boost_min_chi", boost_min_chi, 1e-4);
        // Does the solver's star_rescale = 1 apply?
        bool star_rescale;
        pp.load("star_rescale", star_rescale, false);
        pp.load("output_filename", output_filename,
                std::string("BHBSBoosted_000000.3d.hdf5"));

        boost_params.bh_mass = binary_params.bh_mass;
        boost_params.star_velocity = binary_params.star_velocity;
        boost_params.bh_velocity = binary_params.bh_velocity;
        boost_params.star_position = binary_params.star_position;
        boost_params.bh_position = binary_params.bh_position;
        boost_params.star_scale = 1.;
        if (star_rescale)
        {
            double distance2 = 0.;
            const auto rest_position = boost_params.get_bh_position(0.);
            FOR(i)
            {
                distance2 +=
                    pow(rest_position[i] - boost_params.star_position[i], 2);
            }
            boost_params.star_scale +=
                0.5 * binary_params.bh_mass / sqrt(distance2);
        }
        // Overrides it, for scales that the solver has found itself. This only
        // enters the lapse and shift of the boost.
        pp.load("star_scale", boost_params.star_scale, boost_params.star_scale);
    }

    int boost_steps;
    double boost_sigma;
    int boost_formulation;
    double boost_min_chi;
    std::string output_filename;
    BoostParams boost_params;
};

#endif /* BOOSTSIMULATIONPARAMETERS_HPP_ */
