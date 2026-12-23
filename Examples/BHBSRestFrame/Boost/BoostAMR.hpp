/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOOSTAMR_HPP_
#define BOOSTAMR_HPP_

#include "GRAMR.hpp"

class BoostLevel;

/*
 * Integrates all levels over the total rapidity with the same RK4 steps. The
 * lapse grows with the distance to the star as fast as the grid spacing does,
 * so subcycling in time would only make the fine levels take needlessly many
 * steps.
 */
class BoostAMR : public GRAMR
{
  public:
    //! Take a_num_steps steps, then write a checkpoint at time 0
    void run_boost(const double a_total_rapidity, const int a_num_steps,
                   const std::string &a_filename);

  private:
    std::vector<BoostLevel *> get_levels();
    void average_down();
    void write_checkpoint(const std::string &a_filename);
};

#endif /* BOOSTAMR_HPP_ */
