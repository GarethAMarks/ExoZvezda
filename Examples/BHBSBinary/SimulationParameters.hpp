/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

// General includes
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"

// Problem specific includes:
#include "BlackHoleBosonStarParams.hpp"
#include "BosonStarParams.hpp"
#include "ComplexPotential.hpp"
#include "ScalarCentroidTracker.hpp"

class SimulationParameters : public SimulationParametersBase
{
  public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        // Read the problem specific params
        readParams(pp);
    }

    void readParams(GRParmParse &pp)
    {
        pout() << "---------------------------------" << endl;
        pout() << "Hello! You are running a black hole-boson star binary!"
               << endl;

        // Gravitional constant
        pp.load("G_Newton", G_Newton, 1.0);

        // ######################################
        //  Boson star solver and potential
        // ######################################

        // Table of a rotating star, see RotatingBosonStar.hpp. If it is empty,
        // the star is spherical with the central amplitude below.
        pp.load("rotating_star_file", rotating_star_file, std::string(""));
        pp.load("star_spin_sign", star_spin_sign, 1); // along z

        if (rotating_star_file.empty())
            pp.load("central_amplitude_CSF", star_params.central_amplitude_CSF);
        else // only sets the default of star_track_min_amplitude
            pp.load("central_amplitude_CSF", star_params.central_amplitude_CSF,
                    0.1);
        pp.load("phase", star_params.phase, 0.0); // in radians
        pp.load("gridpoints", star_params.gridpoints, 1000000);
        pp.load("BS_solver_psc", star_params.PSC, 2.0);
        pp.load("BS_solver_omc", star_params.OMC, 0.5);
        pp.load("BS_solver_verbosity", star_params.BS_solver_verbosity, false);
        pp.load("BS_enable_matching", star_params.BS_enable_matching, true);
        pp.load("BS_solver_niter", star_params.niter, 17);

        pp.load("scalar_mass", potential_params.scalar_mass, 1.0);
        pp.load("phi4_coeff", potential_params.phi4_coeff, 0.0);
        pp.load("solitonic", potential_params.solitonic, false);
        pp.load("sigma_solitonic", potential_params.sigma_solitonic, 0.2);

        // ######################################
        //  Binary parameters
        // ######################################

        pp.load("BH_mass", binary_params.bh_mass);
        // Only used to place the objects about the centre and for tagging
        pp.load("BS_mass", star_mass);

        // Coordinate offsets of the BH from the star along and perpendicular
        // to the boosts, and signed velocities along x
        double separation, impact_parameter;
        pp.load("separation_x", separation);
        pp.load("separation_y", impact_parameter, 0.0);
        pp.load("BH_velocity", binary_params.bh_velocity);
        pp.load("BS_velocity", binary_params.star_velocity);

        const double bh_fraction =
            star_mass / (binary_params.bh_mass + star_mass);
        const std::array<double, CH_SPACEDIM> offset = {separation,
                                                        impact_parameter, 0.};
        FOR(i)
        {
            binary_params.bh_position[i] = center[i] + bh_fraction * offset[i];
            binary_params.star_position[i] =
                center[i] - (1. - bh_fraction) * offset[i];
        }

        // Superposition correction: 0 = none, 1 = conformal factor
        // (arXiv:2604.15240), 2 = constant metric shift (arXiv:2604.06312)
        pp.load("initial_data_correction", binary_params.correction, 1);
        pp.load("correction_radius", binary_params.correction_radius, 50.);

        // ######################################
        //  Tracking, tagging and diagnostics
        // ######################################

        pp.load("track_objects", track_objects, true);
        pp.load("tracking_level", tracking_level, max_level);
        pp.load("star_track_width", star_tracker_params.width, 6.);
        pp.load("star_track_points", star_tracker_params.num_points, 25);
        pp.load("star_track_min_amplitude", star_tracker_params.min_amplitude,
                0.1 * star_params.central_amplitude_CSF);

        // Finest level and full width of the finest box, in the order {BH, BS}
        pp.load("object_max_levels", object_max_levels, {max_level, max_level});
        pp.load("object_box_widths", object_box_widths, {6., 8.});
        // Number of coarser levels over which these boxes double in size
        pp.load("object_num_doublings", object_num_doublings, {2, 2});

#ifdef USE_AHFINDER
        pp.load("AH_initial_guess", AH_initial_guess,
                0.5 * binary_params.bh_mass);
        pp.load("AH_set_origins_to_punctures", AH_set_origins_to_punctures,
                true);
#endif

        // Do we want to calculate and write the Noether Charge to a file
        pp.load("calculate_noether_charge", calculate_noether_charge, true);

        check_params();
    }

    void check_params()
    {
        check_parameter("BH_mass", binary_params.bh_mass,
                        binary_params.bh_mass > 0., "must be positive");
        check_parameter("BH_velocity", binary_params.bh_velocity,
                        abs(binary_params.bh_velocity) < 1.,
                        "must be subluminal");
        check_parameter("BS_velocity", binary_params.star_velocity,
                        abs(binary_params.star_velocity) < 1.,
                        "must be subluminal");
        check_parameter("initial_data_correction", binary_params.correction,
                        binary_params.correction >= 0 &&
                            binary_params.correction <= 2,
                        "must be 0, 1 or 2");
        check_parameter("star_spin_sign", star_spin_sign,
                        abs(star_spin_sign) == 1, "must be 1 or -1");
        check_parameter("lo_boundary y", boundary_params.lo_boundary[1],
                        rotating_star_file.empty() ||
                            boundary_params.lo_boundary[1] !=
                                BoundaryConditions::REFLECTIVE_BC,
                        "a star with spin along z is not symmetric in y");
        check_parameter("correction_radius", binary_params.correction_radius,
                        binary_params.correction_radius > 0.,
                        "must be positive");
    }

    double G_Newton;

    BosonStar_params_t star_params;
    std::string rotating_star_file;
    int star_spin_sign;
    ComplexPotential::params_t potential_params;
    BlackHoleBosonStarParams binary_params;
    double star_mass;

    bool track_objects;
    int tracking_level;
    ScalarCentroidTracker::params_t star_tracker_params;

    std::array<int, 2> object_max_levels;
    std::array<double, 2> object_box_widths;
    std::array<int, 2> object_num_doublings;

    // Do we want to write the Noether Charge to a file
    bool calculate_noether_charge;

#ifdef USE_AHFINDER
    double AH_initial_guess;
    bool AH_set_origins_to_punctures;
#endif
};

#endif /* SIMULATIONPARAMETERS_HPP_ */
