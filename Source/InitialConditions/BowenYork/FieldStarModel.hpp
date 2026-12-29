/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef FIELDSTARMODEL_HPP_
#define FIELDSTARMODEL_HPP_

#include <algorithm>
#include <array>

/*
 * What ProcaStarModel and DiracStarModel provide for black hole-star initial
 * data. Both fields have 16 real components, in the order of the grid
 * variables.
 */

//! The slice t = T(x) through a static star
struct TimeSlice
{
    double T;
    double dT[3];
};

//! Conformally rescaled star on a maximal slice
struct FieldStarData
{
    std::array<double, 16> fields;
    //! rho = rho_12 psi^-12 + rho_8 psi^-8 + rho_6 psi^-6 + rho_4 psi^-4
    double rho_12 = 0., rho_8 = 0., rho_6 = 0., rho_4 = 0.;
};

//! Star with an exact boost along x
struct BoostedFieldStar
{
    double gamma[3][3];
    double K[3][3];
    std::array<double, 16> fields;
};

#endif /* FIELDSTARMODEL_HPP_ */
