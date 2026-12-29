/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BHFIELDSTARAMR_HPP_
#define BHFIELDSTARAMR_HPP_

#include "AMRInterpolator.hpp"
#include "BHAMR.hpp"
#include "InterpolationQuery.hpp"
#include "Lagrange.hpp"
#include "SmallDataIO.hpp"
#include "StarModel.hpp" // from the example
#include <array>
#include <string>
#include <vector>

/*
 * Tracks the star by its centroid along x, weighted with the fourth power of a
 * slicing-independent amplitude (StarAmplitude), on a line along x through the
 * star. Also gives that amplitude at the centroid, whose variation measures the
 * oscillations of the star. For head-on collisions only.
 */
class FieldStarTracker
{
  public:
    void initial_setup(const std::array<double, CH_SPACEDIM> &a_position,
                       const double a_width, const std::string &a_filename)
    {
        m_position = a_position;
        m_width = a_width;
        m_filename = a_filename;
    }

    void set_interpolator(AMRInterpolator<Lagrange<4>> *a_interpolator)
    {
        m_interpolator = a_interpolator;
    }

    //! Read the position back when restarting
    void restart()
    {
        const int step = m_interpolator->getAMR().s_step;
        if (step == 0)
            return;
        const double time = m_interpolator->getAMR().getCurrentTime();
        SmallDataIO file(m_filename, time / step, time, time,
                         SmallDataIO::APPEND, false);
        std::vector<double> data;
        file.get_specific_data_line(data, time);
        if (data.empty())
            MayDay::Error("FieldStarTracker: no position to restart from");
        m_position[0] = data[0];
    }

    void update()
    {
        const int n = 65;
        std::vector<double> x(n);
        for (int i = 0; i < n; ++i)
            x[i] = m_position[0] + m_width * (double(i) / (n - 1) - 0.5);
        const auto amplitudes = get_amplitudes(x);
        double sum = 0., sum_x = 0.;
        for (int i = 0; i < n; ++i)
        {
            const double weight = pow(amplitudes[i], 4);
            sum += weight;
            sum_x += weight * x[i];
        }
        if (sum > 0.)
            m_position[0] = sum_x / sum;
        m_amplitude = get_amplitudes({m_position[0]})[0];
    }

    void write(const double a_dt, const double a_time,
               const double a_restart_time, const bool a_first_step) const
    {
        SmallDataIO file(m_filename, a_dt, a_time, a_restart_time,
                         SmallDataIO::APPEND, a_first_step);
        file.remove_duplicate_time_data();
        if (a_first_step)
            file.write_header_line({"x", "amplitude"});
        file.write_time_data_line({m_position[0], m_amplitude});
    }

    const std::array<double, CH_SPACEDIM> &get_position() const
    {
        return m_position;
    }

  private:
    std::array<double, CH_SPACEDIM> m_position;
    double m_width, m_amplitude = 0.;
    std::string m_filename;
    AMRInterpolator<Lagrange<4>> *m_interpolator = nullptr;

    std::vector<double> get_amplitudes(const std::vector<double> &a_x) const
    {
        const int n = a_x.size(), num_comps = StarAmplitude::num_comps;
        const auto comps = StarAmplitude::comps();
        const std::vector<double> y(n, m_position[1]), z(n, m_position[2]);
        std::vector<std::vector<double>> data(num_comps,
                                              std::vector<double>(n));
        m_interpolator->refresh();
        InterpolationQuery query(n);
        query.setCoords(0, a_x.data())
            .setCoords(1, y.data())
            .setCoords(2, z.data());
        for (int i = 0; i < num_comps; ++i)
            query.addComp(comps[i], data[i].data());
        m_interpolator->interp(query);

        std::vector<double> out(n);
        for (int ipoint = 0; ipoint < n; ++ipoint)
        {
            std::array<double, StarAmplitude::num_comps> values;
            for (int i = 0; i < num_comps; ++i)
                values[i] = data[i][ipoint];
            out[ipoint] =
                sqrt(std::max(StarAmplitude::compute_squared(values), 0.));
        }
        return out;
    }
};

//! AMR with a black hole tracked as a puncture and a star
class BHFieldStarAMR : public BHAMR
{
  public:
    FieldStarTracker m_star_tracker;

    //! Positions used by the tagging criterion, in the order {BH, star}
    std::vector<std::array<double, CH_SPACEDIM>> m_object_coords;

    void set_interpolator(AMRInterpolator<Lagrange<4>> *a_interpolator) override
    {
        BHAMR::set_interpolator(a_interpolator);
        m_star_tracker.set_interpolator(a_interpolator);
    }

    void update_object_coords()
    {
        m_object_coords = {m_puncture_tracker.get_puncture_coords()[0],
                           m_star_tracker.get_position()};
    }
};

#endif /* BHFIELDSTARAMR_HPP_ */
