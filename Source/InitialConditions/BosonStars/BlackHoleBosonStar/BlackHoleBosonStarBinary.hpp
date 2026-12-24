/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef BLACKHOLEBOSONSTARBINARY_HPP_
#define BLACKHOLEBOSONSTARBINARY_HPP_

#include "BlackHoleBosonStarParams.hpp"
#include "BoostedIsotropicObject.hpp"
#include "BosonStarParams.hpp"
#include "BosonStarSolver.hpp"
#include "Cell.hpp"
#include "ComplexPotential.hpp"
#include "ComplexScalarField.hpp"
#include "Coordinates.hpp"
#include "MatterCCZ4.hpp"
#include "RotatingBosonStar.hpp"
#include "Tensor.hpp"
#include "UserVariables.hpp"
#include "VarsTools.hpp"

/*
 * Superposed initial data for a boson star (BS) and a nonspinning black hole
 * (BH), both boosted along the x axis.
 *
 * With gamma_ij = gamma^BS_ij + gamma^BH_ij - delta_ij the plain superposition
 * and lambda = det(gamma_ij)^(1/3), the available corrections are
 *
 *  PLAIN      none
 *
 *  CONFORMAL  the one-body conformal-factor correction of
 *             https://arxiv.org/abs/2604.15240,
 *               lambda -> lambda + [w(x) / w(x_BS)] delta_lambda ,
 *               delta_lambda = lambda_BS(x_BS) - lambda(x_BS) ,
 *               w(x) = 1 / sqrt(R^2 + |x - x_BS|^2) ,
 *             at fixed conformal metric. The BH puncture is not corrected.
 *
 *  METRIC     gamma_ij -> gamma_ij - gamma^BH_ij(x_BS) + delta_ij, as in
 *             https://arxiv.org/abs/2604.06312
 *
 * CONFORMAL and METRIC both restore the volume element of the isolated star at
 * its centre. The mixed components K^i_j are superposed and not corrected.
 *
 * The star is spherical, or a rotating star with its spin along the z axis. The
 * matter of the latter is a torus, but the centre is still the right place to
 * match the volume element: it differs from the mean over the charge by
 * O(r^2 / d^2) only, as the potential of the black hole is harmonic.
 */
class BlackHoleBosonStarBinary
{
  public:
    enum Correction
    {
        PLAIN = 0,
        CONFORMAL = 1,
        METRIC = 2
    };

    using params_t = BlackHoleBosonStarParams;

    //! a_star must hold a computed solution and outlive this object
    BlackHoleBosonStarBinary(const params_t &a_params,
                             const double a_star_phase,
                             const BosonStarSolver &a_star, const double a_dx);

    //! The same for a rotating star, which must outlive this object
    BlackHoleBosonStarBinary(const params_t &a_params,
                             const double a_star_phase,
                             const RotatingBosonStar &a_star,
                             const double a_dx);

    //! Function to compute the value of all the initial vars on the grid
    template <class data_t> void compute(Cell<data_t> current_cell) const;

    //! Diagonal of gamma_ij far from both objects. This is not 1 for METRIC.
    static std::array<double, CH_SPACEDIM>
    get_far_metric(const params_t &a_params);

    //! lambda_BS - lambda at the centre of the star, before correction
    double get_delta_lambda() const { return m_delta_lambda; }

  private:
    const params_t m_params;
    const double m_star_phase;
    const BosonStarSolver *const m_star;            //!< if not rotating
    const RotatingBosonStar *const m_rotating_star; //!< if rotating
    const double m_dx;

    const BoostedIsotropicObject m_boosted_bh, m_boosted_star;
    Tensor<2, double> m_bh_metric_at_star;
    double m_delta_lambda;

    void set_correction();

    BoostedIsotropicObject::Vars
    compute_star(const std::array<double, CH_SPACEDIM> &a_x) const;

    static IsotropicProfile get_bh_profile(const double a_mass,
                                           const double a_r);
    IsotropicProfile get_star_profile(const double a_r) const;
};

#include "BlackHoleBosonStarBinary.impl.hpp"

#endif /* BLACKHOLEBOSONSTARBINARY_HPP_ */
