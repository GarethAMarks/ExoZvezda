/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef DIRACSTARPARAMS_HPP_
#define DIRACSTARPARAMS_HPP_

#include "DiracStarSolution.hpp"

//! Parameters of the 1D solver, named as in the Dirac star examples. For the
//! GRParmParse of both GRChombo and GRTresna.
template <class parm_parse_t>
void read_star_params(parm_parse_t &pp, DiracStarSolution::params_t &a_params)
{
    pp.load("dirac_mass", a_params.mu, 1.);
    pp.load("central_amplitude_dirac", a_params.A_central);
    pp.load("dirac_solver_radius", a_params.R, 100.);
    pp.load("dirac_gridpoints", a_params.n_gridpoints, 20001);
    pp.load("dirac_frequency_guess", a_params.frequency_guess, 1.8);
    pp.load("dirac_alpha_central_guess", a_params.alpha_central, 0.95);
    pp.load("dirac_r_match_fac", a_params.r_match_fac, 0.85);
    pp.load("dirac_freq_epsilon", a_params.freq_epsilon, 1e-19);
}

#endif /* DIRACSTARPARAMS_HPP_ */
