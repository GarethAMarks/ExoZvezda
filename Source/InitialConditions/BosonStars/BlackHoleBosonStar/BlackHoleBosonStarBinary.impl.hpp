/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#if !defined(BLACKHOLEBOSONSTARBINARY_HPP_)
#error "This file should only be included through BlackHoleBosonStarBinary.hpp"
#endif

#ifndef BLACKHOLEBOSONSTARBINARY_IMPL_HPP_
#define BLACKHOLEBOSONSTARBINARY_IMPL_HPP_

inline BlackHoleBosonStarBinary::BlackHoleBosonStarBinary(
    const params_t &a_params, const double a_star_phase,
    const BosonStarSolver &a_star, const double a_dx)
    : m_params(a_params), m_star_phase(a_star_phase), m_star(&a_star),
      m_rotating_star(nullptr), m_dx(a_dx),
      m_boosted_bh(a_params.bh_position, a_params.bh_velocity),
      m_boosted_star(a_params.star_position, a_params.star_velocity)
{
    set_correction();
}

inline BlackHoleBosonStarBinary::BlackHoleBosonStarBinary(
    const params_t &a_params, const double a_star_phase,
    const RotatingBosonStar &a_star, const double a_dx)
    : m_params(a_params), m_star_phase(a_star_phase), m_star(nullptr),
      m_rotating_star(&a_star), m_dx(a_dx),
      m_boosted_bh(a_params.bh_position, a_params.bh_velocity),
      m_boosted_star(a_params.star_position, a_params.star_velocity)
{
    set_correction();
}

inline void BlackHoleBosonStarBinary::set_correction()
{
    // Both corrections are fixed by the metric at the centre of the star
    const double r_bh = m_boosted_bh.get_rest_radius(m_params.star_position);
    m_bh_metric_at_star =
        m_boosted_bh.get_metric(get_bh_profile(m_params.bh_mass, r_bh));

    const auto star_metric = compute_star(m_params.star_position).gamma_LL;
    Tensor<2, double> total;
    FOR(i, j)
    {
        total[i][j] = star_metric[i][j] + m_bh_metric_at_star[i][j] -
                      TensorAlgebra::delta(i, j);
    }
    m_delta_lambda = cbrt(TensorAlgebra::compute_determinant(star_metric)) -
                     cbrt(TensorAlgebra::compute_determinant(total));
}

inline BoostedIsotropicObject::Vars BlackHoleBosonStarBinary::compute_star(
    const std::array<double, CH_SPACEDIM> &a_x) const
{
    if (m_rotating_star == nullptr)
    {
        return m_boosted_star.compute(
            a_x, m_star_phase,
            get_star_profile(m_boosted_star.get_rest_radius(a_x)));
    }

    const auto star = m_rotating_star->compute(
        a_x, m_params.star_position, m_params.star_velocity, m_star_phase);
    BoostedIsotropicObject::Vars out;
    FOR(i, j) { out.gamma_LL[i][j] = star.gamma[i][j]; }
    const auto gamma_UU = TensorAlgebra::compute_inverse_sym(out.gamma_LL);
    FOR(i, j)
    {
        out.K_UL[i][j] = 0.;
        FOR(k) { out.K_UL[i][j] += gamma_UU[i][k] * star.K[k][j]; }
    }
    out.phi_Re = star.phi.real();
    out.phi_Im = star.phi.imag();
    out.Pi_Re = star.Pi.real();
    out.Pi_Im = star.Pi.imag();
    return out;
}

inline std::array<double, CH_SPACEDIM>
BlackHoleBosonStarBinary::get_far_metric(const params_t &a_params)
{
    std::array<double, CH_SPACEDIM> out;
    out.fill(1.);
    if (a_params.correction == METRIC)
    {
        const BoostedIsotropicObject bh(a_params.bh_position,
                                        a_params.bh_velocity);
        const auto bh_metric_at_star = bh.get_metric(get_bh_profile(
            a_params.bh_mass, bh.get_rest_radius(a_params.star_position)));
        FOR(i) { out[i] = 2. - bh_metric_at_star[i][i]; }
    }
    return out;
}

// Schwarzschild in isotropic coordinates
inline IsotropicProfile
BlackHoleBosonStarBinary::get_bh_profile(const double a_mass, const double a_r)
{
    const double half_mass = 0.5 * a_mass;
    const double psi = 1. + half_mass / a_r;

    IsotropicProfile out;
    out.lapse = (a_r - half_mass) / (a_r + half_mass);
    out.dlapse = 2. * half_mass / ((a_r + half_mass) * (a_r + half_mass));
    out.psi4 = pow(psi, 4);
    out.dlog_psi = -half_mass / (a_r * a_r * psi);
    out.A = 0.;
    out.dA = 0.;
    out.omega = 0.;
    return out;
}

// NB what BosonStarSolver calls psi is the square of the conformal factor used
// here, i.e. its spatial metric is psi_solver^2 delta_ij
inline IsotropicProfile
BlackHoleBosonStarBinary::get_star_profile(const double a_r) const
{
    const double psi_solver = m_star->get_psi_interp(a_r);

    IsotropicProfile out;
    out.lapse = m_star->get_lapse_interp(a_r);
    out.dlapse = m_star->get_dlapse_interp(a_r);
    out.psi4 = psi_solver * psi_solver;
    out.dlog_psi = 0.5 * m_star->get_dpsi_interp(a_r) / psi_solver;
    out.A = m_star->get_A_interp(a_r);
    out.dA = m_star->get_dA_interp(a_r);
    out.omega = m_star->get_BSfrequency();
    return out;
}

template <class data_t>
void BlackHoleBosonStarBinary::compute(Cell<data_t> current_cell) const
{
    using namespace TensorAlgebra;
    MatterCCZ4<ComplexScalarField<>>::Vars<data_t> vars;
    VarsTools::assign(vars, 0.);

    const std::array<double, CH_SPACEDIM> origin = {0., 0., 0.};
    const Coordinates<data_t> coords(current_cell, m_dx, origin);
    const std::array<double, CH_SPACEDIM> x = {coords.x, coords.y, coords.z};

    const auto bh = m_boosted_bh.compute(
        x, 0.,
        get_bh_profile(m_params.bh_mass, m_boosted_bh.get_rest_radius(x)));
    const auto star = compute_star(x);

    // Superposed metric
    Tensor<2, data_t> gamma_LL;
    FOR(i, j)
    {
        gamma_LL[i][j] = star.gamma_LL[i][j] + bh.gamma_LL[i][j] - delta(i, j);
        if (m_params.correction == METRIC)
            gamma_LL[i][j] += delta(i, j) - m_bh_metric_at_star[i][j];
    }

    const data_t lambda = cbrt(compute_determinant(gamma_LL));
    data_t lambda_new = lambda;
    if (m_params.correction == CONFORMAL)
    {
        const double R2 =
            m_params.correction_radius * m_params.correction_radius;
        double dist2 = 0.;
        FOR(i)
        {
            const double dx_i = x[i] - m_params.star_position[i];
            dist2 += dx_i * dx_i;
        }
        lambda_new += sqrt(R2 / (R2 + dist2)) * m_delta_lambda;
    }
    vars.chi = 1. / lambda_new;

    // K_ij = gamma_m(i K^m_j). Rescaling gamma_ij at fixed K^i_j leaves K and
    // the conformal A_ij unchanged, so lambda (not lambda_new) enters below.
    Tensor<2, data_t> K_LL = 0.;
    FOR(i, j, m)
    {
        K_LL[i][j] +=
            0.5 * (gamma_LL[m][i] * (star.K_UL[m][j] + bh.K_UL[m][j]) +
                   gamma_LL[m][j] * (star.K_UL[m][i] + bh.K_UL[m][i]));
    }
    vars.K = compute_trace(K_LL, compute_inverse_sym(gamma_LL));
    FOR(i, j)
    {
        vars.h[i][j] = gamma_LL[i][j] / lambda;
        vars.A[i][j] =
            (K_LL[i][j] - vars.K * gamma_LL[i][j] / GR_SPACEDIM) / lambda;
    }

    vars.phi_Re = star.phi_Re + bh.phi_Re;
    vars.phi_Im = star.phi_Im + bh.phi_Im;
    vars.Pi_Re = star.Pi_Re + bh.Pi_Re;
    vars.Pi_Im = star.Pi_Im + bh.Pi_Im;

    // Pre-collapsed lapse and zero shift
    vars.lapse = sqrt(vars.chi);

    current_cell.store_vars(vars);
}

#endif /* BLACKHOLEBOSONSTARBINARY_IMPL_HPP_ */
