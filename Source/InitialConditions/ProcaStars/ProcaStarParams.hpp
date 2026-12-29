/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef PROCASTARPARAMS_HPP_
#define PROCASTARPARAMS_HPP_

#include "ProcaStarSolution.hpp"

//! Parameters of the 1D solver, named as in the Proca star examples. For the
//! GRParmParse of both GRChombo and GRTresna.
template <class parm_parse_t>
void read_star_params(parm_parse_t &pp, ProcaStarSolution::params_t &a_params)
{
    pp.load("proca_mass", a_params.mu, 1.);
    pp.load("central_amplitude_proca", a_params.A_central);
    pp.load("proca_solver_radius", a_params.R, 150.);
    pp.load("proca_gridpoints", a_params.n_gridpoints, 30001);
    pp.load("proca_frequency_guess", a_params.frequency_guess, 1.5);
    pp.load("proca_alpha_central_guess", a_params.alpha_central, 0.9);
    pp.load("proca_r_match_fac", a_params.r_match_fac, 0.85);
    pp.load("proca_freq_epsilon", a_params.freq_epsilon, 1e-19);
}

#endif /* PROCASTARPARAMS_HPP_ */
