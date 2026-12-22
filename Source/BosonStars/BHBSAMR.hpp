/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BHBSAMR_HPP_
#define BHBSAMR_HPP_

#include "BHAMR.hpp"
#include "ScalarCentroidTracker.hpp"

/*
 * AMR object for black hole-boson star binaries: the black hole is followed by
 * the puncture tracker of BHAMR, the star by a ScalarCentroidTracker.
 */
class BHBSAMR : public BHAMR
{
  public:
    ScalarCentroidTracker m_star_centroid_tracker;

    //! Positions used by the tagging criterion, in the order {BH, star}
    std::vector<std::array<double, CH_SPACEDIM>> m_object_coords;

    void set_interpolator(AMRInterpolator<Lagrange<4>> *a_interpolator) override
    {
        BHAMR::set_interpolator(a_interpolator);
        m_star_centroid_tracker.set_interpolator(a_interpolator);
    }

    void update_object_coords()
    {
        m_object_coords = {m_puncture_tracker.get_puncture_coords()[0],
                           m_star_centroid_tracker.get_position()};
    }
};

#endif /* BHBSAMR_HPP_ */
