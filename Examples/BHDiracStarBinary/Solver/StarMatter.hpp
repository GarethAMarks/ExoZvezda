/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef STARMATTER_HPP_
#define STARMATTER_HPP_

#include "DiracStarModel.hpp"
#include "DiracStarParams.hpp"
#include "FieldStarMatter.hpp"

using StarMatter = FieldStarMatter<DiracStarModel>; // for CTTMaximal

#endif /* STARMATTER_HPP_ */
