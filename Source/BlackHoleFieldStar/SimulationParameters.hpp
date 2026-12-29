/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

#include "BlackHoleFieldStarBinary.hpp"
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"
#include "StarModel.hpp" // from the example

class SimulationParameters : public SimulationParametersBase
{
  public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        pp.load("G_Newton", G_Newton, 1.0);
        read_star_params(pp, star_solver_params);
        read_field_params(pp, field_params);

        // Only used to place the objects about the centre and for tagging
        pp.load("star_mass", star_mass);
        pp.load("BH_mass", binary_params.bh_mass);
        // The offset points from the star to the black hole
        double separation;
        pp.load("separation_x", separation);
        pp.load("star_velocity", binary_params.star_velocity);
        pp.load("BH_velocity", binary_params.bh_velocity);
        const double bh_fraction =
            star_mass / (binary_params.bh_mass + star_mass);
        binary_params.bh_position = center;
        binary_params.star_position = center;
        binary_params.bh_position[0] += bh_fraction * separation;
        binary_params.star_position[0] -= (1. - bh_fraction) * separation;

        pp.load("tracking_level", tracking_level, max_level);
        pp.load("star_track_width", star_track_width, 16.);
        // Finest level and full width of the finest box, in the order {BH,
        // star}
        pp.load("object_max_levels", object_max_levels, {max_level, max_level});
        pp.load("object_box_widths", object_box_widths, {4., 16.});

        check_parameter("BH_mass", binary_params.bh_mass,
                        binary_params.bh_mass >= 0., "must not be negative");
        check_parameter("BH_velocity", binary_params.bh_velocity,
                        abs(binary_params.bh_velocity) < 1.,
                        "must be subluminal");
        check_parameter("star_velocity", binary_params.star_velocity,
                        abs(binary_params.star_velocity) < 1.,
                        "must be subluminal");
    }

    double G_Newton;
    StarModel::solution_t::params_t star_solver_params;
    StarField::params_t field_params;
    BlackHoleFieldStarBinary::params_t binary_params;
    double star_mass;

    int tracking_level;
    double star_track_width;
    std::array<int, 2> object_max_levels;
    std::array<double, 2> object_box_widths;
};

#endif /* SIMULATIONPARAMETERS_HPP_ */
