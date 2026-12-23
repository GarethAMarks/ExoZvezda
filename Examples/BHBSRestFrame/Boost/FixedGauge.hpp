/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef FIXEDGAUGE_HPP_
#define FIXEDGAUGE_HPP_

#include "DimensionDefinitions.hpp"
#include "Tensor.hpp"

//! Gauge class for CCZ4RHS: lapse and shift are set by other means
class FixedGauge
{
  public:
    struct params_t
    {
    };

    FixedGauge(const params_t &) {}

    template <class data_t, template <typename> class vars_t,
              template <typename> class diff2_vars_t>
    void rhs_gauge(vars_t<data_t> &rhs, const vars_t<data_t> &,
                   const vars_t<Tensor<1, data_t>> &,
                   const diff2_vars_t<Tensor<2, data_t>> &,
                   const vars_t<data_t> &) const
    {
        rhs.lapse = 0.;
        FOR(i)
        {
            rhs.shift[i] = 0.;
            rhs.B[i] = 0.;
        }
    }

    template <class data_t, template <typename> class vars_t, class emtensor_t>
    void rhs_gauge_add_matter_terms(vars_t<data_t> &, const vars_t<data_t> &,
                                    const Tensor<2, data_t> &,
                                    const emtensor_t &, const double) const
    {
    }
};

#endif /* FIXEDGAUGE_HPP_ */
