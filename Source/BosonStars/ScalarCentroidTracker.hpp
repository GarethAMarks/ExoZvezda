/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SCALARCENTROIDTRACKER_HPP_
#define SCALARCENTROIDTRACKER_HPP_

#include "AMRInterpolator.hpp"
#include "InterpolationQuery.hpp"
#include "Lagrange.hpp"
#include "SmallDataIO.hpp"
#include "UserVariables.hpp"
#include <array>
#include <string>
#include <vector>

/*
 * Tracks one boson star by the |phi|^4-weighted centroid on a square patch of
 * the orbital plane, centred on the previous position. There is no fit that can
 * fail, so tracking keeps working for a tidally deformed star. Once the largest
 * amplitude on the patch falls below a threshold, the star counts as lost and
 * the caller decides what to do with its position.
 */
class ScalarCentroidTracker
{
  public:
    struct params_t
    {
        double width;         //!< side length of the patch
        int num_points;       //!< points per side of the patch
        double min_amplitude; //!< below this |phi| the star counts as lost
    };

    //! Must be called before setupAMRObject, as tagging needs the position
    void initial_setup(const params_t &a_params,
                       const std::array<double, CH_SPACEDIM> &a_position,
                       const std::string &a_filename)
    {
        m_params = a_params;
        m_position = a_position;
        m_filename = a_filename;
    }

    void set_interpolator(AMRInterpolator<Lagrange<4>> *a_interpolator)
    {
        m_interpolator = a_interpolator;
    }

    //! Write the initial position, or read it back when restarting
    void restart()
    {
        const int step = m_interpolator->getAMR().s_step;
        if (step == 0)
        {
            SmallDataIO file(m_filename, 1., 0., 0., SmallDataIO::APPEND, true);
            file.write_header_line({"x", "y", "z", "max mod phi"});
            write_line(file, 0.);
            return;
        }
        const double time = m_interpolator->getAMR().getCurrentTime();
        SmallDataIO file(m_filename, time / step, time, time,
                         SmallDataIO::APPEND, false);
        std::vector<double> data;
        file.get_specific_data_line(data, time);
        if (data.size() < CH_SPACEDIM)
            MayDay::Error("ScalarCentroidTracker: no position to restart from");
        file.remove_duplicate_time_data(true);
        FOR(i) { m_position[i] = data[i]; }
    }

    //! Update the position. Returns false if the star is lost.
    bool update()
    {
        const int n = m_params.num_points;
        std::vector<double> x(n * n), y(n * n), z(n * n, m_position[2]);
        std::vector<double> phi_Re(n * n), phi_Im(n * n);
        for (int i = 0; i < n * n; ++i)
        {
            x[i] = m_position[0] +
                   m_params.width * (double(i % n) / (n - 1) - 0.5);
            y[i] = m_position[1] +
                   m_params.width * (double(i / n) / (n - 1) - 0.5);
        }

        m_interpolator->refresh();
        InterpolationQuery query(n * n);
        query.setCoords(0, x.data())
            .setCoords(1, y.data())
            .setCoords(2, z.data())
            .addComp(c_phi_Re, phi_Re.data())
            .addComp(c_phi_Im, phi_Im.data());
        m_interpolator->interp(query);

        double sum = 0., sum_x = 0., sum_y = 0., max_mod2 = 0.;
        for (int i = 0; i < n * n; ++i)
        {
            const double mod2 = phi_Re[i] * phi_Re[i] + phi_Im[i] * phi_Im[i];
            max_mod2 = std::max(max_mod2, mod2);
            sum += mod2 * mod2;
            sum_x += mod2 * mod2 * x[i];
            sum_y += mod2 * mod2 * y[i];
        }
        m_amplitude = sqrt(max_mod2);
        if (!(m_amplitude > m_params.min_amplitude))
            return false;
        m_position[0] = sum_x / sum;
        m_position[1] = sum_y / sum;
        return true;
    }

    void write(const double a_dt, const double a_time,
               const double a_restart_time) const
    {
        SmallDataIO file(m_filename, a_dt, a_time, a_restart_time,
                         SmallDataIO::APPEND, false);
        write_line(file, m_amplitude);
    }

    const std::array<double, CH_SPACEDIM> &get_position() const
    {
        return m_position;
    }

    void set_position(const std::array<double, CH_SPACEDIM> &a_position)
    {
        m_position = a_position;
    }

  private:
    params_t m_params;
    std::array<double, CH_SPACEDIM> m_position;
    double m_amplitude = 0.;
    std::string m_filename;
    AMRInterpolator<Lagrange<4>> *m_interpolator = nullptr;

    void write_line(SmallDataIO &a_file, const double a_amplitude) const
    {
        a_file.write_time_data_line(
            {m_position[0], m_position[1], m_position[2], a_amplitude});
    }
};

#endif /* SCALARCENTROIDTRACKER_HPP_ */
