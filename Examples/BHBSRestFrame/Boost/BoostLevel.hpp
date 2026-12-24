/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BOOSTLEVEL_HPP_
#define BOOSTLEVEL_HPP_

#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"
// Problem specific includes
#include "ComplexPotential.hpp"
#include "ComplexScalarField.hpp"

class BosonStarSolver;
class RotatingBosonStar;

//! One level of the evolution in rapidity that is run by BoostAMR
class BoostLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<BoostLevel>;
    using GRAMRLevel::GRAMRLevel;

    typedef ComplexScalarField<ComplexPotential>
        ComplexScalarFieldWithPotential;

  public:
    void begin_boost();
    void begin_step();
    //! All ghosts but those of the lapse and shift, which are prescribed
    void fill_evolved_ghosts();
    //! Evaluate the right hand side at the current stage
    void eval_stage(const double a_eta);
    //! Add a_weight * rhs to the sum of the step, and go to the next stage
    //! at a_next_time from the start of the step. If that is negative, complete
    //! the step.
    void update_stage(const double a_weight, const double a_next_time);
    void restrict_to_coarser();
    //! Restore standard gauge variables
    void end_boost();

    double get_courant_number(const double a_step) const;
    double get_max(const int a_comp) const;

  private:
    GRLevelData m_rhs, m_sum;

    const BosonStarSolver &get_star() const;
    //! Not defined unless rotating_star_file is set
    const RotatingBosonStar &get_rotating_star() const;
    void set_gauge(GRLevelData &a_soln, const double a_eta);

    virtual void initialData() override;
    virtual void specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                 const double a_eta) override;
    //! The grids of the restart file are kept
    virtual void computeTaggingCriterion(
        FArrayBox &tagging_criterion, const FArrayBox &current_state,
        const FArrayBox &current_state_diagnostics) override;
};

#endif /* BOOSTLEVEL_HPP_ */
