/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include "BoostAMR.hpp"
#include "BoostLevel.hpp"

std::vector<BoostLevel *> BoostAMR::get_levels()
{
    std::vector<BoostLevel *> out;
    for (int level = 0; level <= m_finest_level; ++level)
        out.push_back(dynamic_cast<BoostLevel *>(m_amrlevels[level]));
    return out;
}

void BoostAMR::average_down()
{
    auto levels = get_levels();
    // The restriction needs one ghost cell on the finer level
    for (auto level : levels)
        level->fill_evolved_ghosts();
    for (int level = m_finest_level; level > 0; --level)
        levels[level]->restrict_to_coarser();
}

void BoostAMR::run_boost(const double a_total_rapidity, const int a_num_steps,
                         const std::string &a_filename)
{
    auto levels = get_levels();
    const double step = a_total_rapidity / a_num_steps;
    const std::array<double, 4> stage_time = {0., 0.5, 0.5, 1.};
    const std::array<double, 4> stage_weight = {1. / 6., 1. / 3., 1. / 3.,
                                                1. / 6.};

    double max_courant = 0.;
    for (auto level : levels)
    {
        level->begin_boost();
        max_courant = max(max_courant, level->get_courant_number(step));
    }
    pout() << "Boost by rapidity " << a_total_rapidity << " in " << a_num_steps
           << " steps, |lapse| step / dx <= " << max_courant << endl;
    // Fourth-order second derivatives in 3D and RK4
    if (max_courant > 0.7)
        MayDay::Error("BoostAMR: unstable, increase boost_steps");

    for (int istep = 0; istep < a_num_steps; ++istep)
    {
        for (auto level : levels)
            level->begin_step();
        for (int stage = 0; stage < 4; ++stage)
        {
            const double eta = (istep + stage_time[stage]) * step;
            // Coarse to fine, as the ghosts come from the coarser level
            for (auto level : levels)
                level->fill_evolved_ghosts();
            for (auto level : levels)
                level->eval_stage(eta);
            for (auto level : levels)
            {
                level->update_stage(stage_weight[stage] * step,
                                    stage < 3 ? stage_time[stage + 1] * step
                                              : -1.);
            }
        }
        average_down();

        double max_Theta = 0.;
        for (auto level : levels)
            max_Theta = max(max_Theta, level->get_max(c_Theta));
        pout() << "step " << istep + 1 << ", eta = " << (istep + 1) * step
               << ", max |Theta| = " << max_Theta << endl;
        if (!(max_Theta < 1e3))
            MayDay::Error("BoostAMR: the evolution has blown up");
    }

    for (auto level : levels)
        level->end_boost();
    write_checkpoint(a_filename);
}

// As AMR::writeCheckpointFile, with a name of our choice
void BoostAMR::write_checkpoint(const std::string &a_filename)
{
    m_cur_step = 0;
    m_cur_time = 0.;

    HDF5Handle handle(a_filename, HDF5Handle::CREATE);
    HDF5HeaderData header;
    header.m_int["max_level"] = m_max_level;
    header.m_int["num_levels"] = m_finest_level + 1;
    header.m_int["iteration"] = m_cur_step;
    header.m_real["time"] = m_cur_time;
    for (int level = 0; level < m_max_level; ++level)
        header.m_int["steps_since_regrid_" + std::to_string(level)] = 0;
    header.writeToFile(handle);

    m_amrlevels[0]->writeCheckpointHeader(handle);
    for (int level = 0; level <= m_finest_level; ++level)
        m_amrlevels[level]->writeCheckpointLevel(handle);
    handle.close();
}
