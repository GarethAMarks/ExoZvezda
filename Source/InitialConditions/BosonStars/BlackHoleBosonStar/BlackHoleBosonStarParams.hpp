/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BLACKHOLEBOSONSTARPARAMS_HPP_
#define BLACKHOLEBOSONSTARPARAMS_HPP_

#include <array>

//! Parameters of BlackHoleBosonStarBinary
struct BlackHoleBosonStarParams
{
    int correction;           //!< see BlackHoleBosonStarBinary::Correction
    double correction_radius; //!< R in the CONFORMAL weight function
    double bh_mass;           //!< bare mass of the black hole
    double bh_velocity;       //!< velocity of the black hole along x
    double star_velocity;     //!< velocity of the star along x
    std::array<double, CH_SPACEDIM> bh_position;
    std::array<double, CH_SPACEDIM> star_position;
};

#endif /* BLACKHOLEBOSONSTARPARAMS_HPP_ */
