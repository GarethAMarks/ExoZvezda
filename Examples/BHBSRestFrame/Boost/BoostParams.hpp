/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOOSTPARAMS_HPP_
#define BOOSTPARAMS_HPP_

#include <array>
#include <cmath>

//! Kinematics of the boost from the rest frame of the star (eta = 0) to the
//! frame of the binary (eta = get_total_rapidity())
struct BoostParams
{
    double bh_mass;
    double star_velocity; //!< in the final frame
    double bh_velocity;   //!< in the final frame
    double star_scale;    //!< the star is psi(r) = c psi_iso(c^2 r)
    std::array<double, CH_SPACEDIM> star_position;
    std::array<double, CH_SPACEDIM> bh_position; //!< in the final frame

    double get_total_rapidity() const { return atanh(star_velocity); }

    //! Velocity of the black hole in the frame eta
    double get_bh_velocity(const double a_eta) const
    {
        return tanh(atanh(bh_velocity) - atanh(star_velocity) + a_eta);
    }

    //! Where the black hole crosses the slice T = 0 of the frame eta
    std::array<double, CH_SPACEDIM> get_bh_position(const double a_eta) const
    {
        // x = X + v T in the final frame, seen from a frame moving relative to
        // it with rapidity eta_total - eta
        const double w = tanh(get_total_rapidity() - a_eta);
        std::array<double, CH_SPACEDIM> out = bh_position;
        out[0] = star_position[0] + (bh_position[0] - star_position[0]) *
                                        sqrt(1. - w * w) /
                                        (1. - w * bh_velocity);
        return out;
    }
};

#endif /* BOOSTPARAMS_HPP_ */
