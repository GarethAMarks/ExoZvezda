/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BHFIELDSTARLEVEL_HPP_
#define BHFIELDSTARLEVEL_HPP_

#include "BHFieldStarAMR.hpp"
#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"

//! Evolution of a black hole and a Proca or Dirac star with CCZ4. The field is
//! selected by the example's StarModel.hpp.
class BHFieldStarLevel : public GRAMRLevel
{
    friend class DefaultLevelFactory<BHFieldStarLevel>;
    using GRAMRLevel::GRAMRLevel;

    BHFieldStarAMR &m_star_amr = dynamic_cast<BHFieldStarAMR &>(m_gr_amr);

    virtual void specificAdvance() override;
    virtual void initialData() override;
    virtual void preCheckpointLevel() override;
    virtual void prePlotLevel() override;
    virtual void specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                 const double a_time) override;
    virtual void specificUpdateODE(GRLevelData &a_soln,
                                   const GRLevelData &a_rhs,
                                   Real a_dt) override;
    virtual void computeTaggingCriterion(
        FArrayBox &tagging_criterion, const FArrayBox &current_state,
        const FArrayBox &current_state_diagnostics) override;
    virtual void specificPostTimeStep() override;

    void compute_diagnostics();
};

#endif /* BHFIELDSTARLEVEL_HPP_ */
