/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BHBSBINARYLEVEL_HPP_
#define BHBSBINARYLEVEL_HPP_

#include "DefaultLevelFactory.hpp"
#include "GRAMRLevel.hpp"
// Problem specific includes
#include "BHBSAMR.hpp"
#include "ComplexPotential.hpp"
#include "ComplexScalarField.hpp"

//!  A class for the evolution of a black hole-boson star binary.
/*!
     The class takes some initial data for a boson star (a compact complex
     scalar field configuration) and a black hole and evolves it using the CCZ4
   equations.
*/
class BHBSBinaryLevel : public GRAMRLevel
{
  public:
    //! Match the Sommerfeld boundaries to the metric far from the binary. To be
    //! called before the levels are set up.
    static void set_asymptotic_metric(SimulationParameters &a_params);

  private:
    friend class DefaultLevelFactory<BHBSBinaryLevel>;
    // Inherit the contructors from GRAMRLevel
    using GRAMRLevel::GRAMRLevel;

    BHBSAMR &m_bhbs_amr = dynamic_cast<BHBSAMR &>(m_gr_amr);

    // Typedef for scalar field
    typedef ComplexScalarField<ComplexPotential>
        ComplexScalarFieldWithPotential;

    //! Things to do at the end of the advance step, after RK4 calculation
    virtual void specificAdvance() override;

    //! Initialize data for the field and metric variables
    virtual void initialData() override;

    //! routines to do before outputing checkpoint file
    virtual void preCheckpointLevel() override;

    //! routines to do before outputing plot file
    virtual void prePlotLevel() override;

    //! RHS routines used at each RK4 step
    virtual void specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                 const double a_time) override;

    //! Things to do in UpdateODE step, after soln + rhs update
    virtual void specificUpdateODE(GRLevelData &a_soln,
                                   const GRLevelData &a_rhs,
                                   Real a_dt) override;

    //! Tell Chombo how to tag cells for regridding
    virtual void computeTaggingCriterion(
        FArrayBox &tagging_criterion, const FArrayBox &current_state,
        const FArrayBox &current_state_diagnostics) override;

    //! Things to do for analysis after each timestep and at the start
    virtual void specificPostTimeStep() override;
};

#endif /* BHBSBINARYLEVEL_HPP_ */
