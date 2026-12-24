/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef CONFORMALGEOMETRY_HPP_
#define CONFORMALGEOMETRY_HPP_

#include "FArrayBox.H"
#include "RealVect.H"
#include "Tensor.hpp"
#include "TensorAlgebra.hpp"

#include "UsingNamespace.H"

//! Fourth-order centred finite differences
namespace FiniteDifferences
{
//! f(iv) can be any function of the cell
template <class function_t>
Real derivative(const function_t &a_f, const IntVect &a_iv,
                const RealVect &a_dx, const int a_dir)
{
    const IntVect e = BASISV(a_dir);
    return (8. * (a_f(a_iv + e) - a_f(a_iv - e)) - a_f(a_iv + 2 * e) +
            a_f(a_iv - 2 * e)) /
           (12. * a_dx[a_dir]);
}

template <class function_t>
Real second_derivative(const function_t &a_f, const IntVect &a_iv,
                       const RealVect &a_dx, const int a_dir1, const int a_dir2)
{
    if (a_dir1 == a_dir2)
    {
        const IntVect e = BASISV(a_dir1);
        return (-30. * a_f(a_iv) + 16. * (a_f(a_iv + e) + a_f(a_iv - e)) -
                a_f(a_iv + 2 * e) - a_f(a_iv - 2 * e)) /
               (12. * a_dx[a_dir1] * a_dx[a_dir1]);
    }
    auto df = [&](const IntVect &iv)
    { return derivative(a_f, iv, a_dx, a_dir2); };
    return derivative(df, a_iv, a_dx, a_dir1);
}
} // namespace FiniteDifferences

//! Component of a symmetric tensor stored in the order 11, 12, 13, 22, 23, 33
inline int symmetric_component(const int a_first, const int i, const int j)
{
    static const int offset[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    return a_first + offset[i][j];
}

inline Tensor<2, Real> load_symmetric(const FArrayBox &a_vars,
                                      const IntVect &a_iv, const int a_first)
{
    Tensor<2, Real> out;
    FOR2(i, j) { out[i][j] = a_vars(a_iv, symmetric_component(a_first, i, j)); }
    return out;
}

/*
 * The conformal metric h_ij at one cell, with its derivatives. h_ij has unit
 * determinant.
 *
 * Far from the star h_ij = delta_ij exactly. The caller says so with a_is_flat,
 * which avoids the finite differences.
 */
struct ConformalGeometry
{
    bool is_flat;
    Tensor<2, Real> h, h_UU;
    Tensor<3, Real> d1_h;    //!< d1_h[i][j][k] = d_k h_ij
    Tensor<4, Real> d2_h;    //!< d2_h[i][j][k][l] = d_k d_l h_ij
    Tensor<3, Real> chris;   //!< Gamma^i_jk
    Tensor<1, Real> Gamma_U; //!< h^jk Gamma^i_jk

    ConformalGeometry(const FArrayBox &a_vars, const IntVect &a_iv,
                      const RealVect &a_dx, const int a_first_h,
                      const bool a_is_flat)
        : is_flat(a_is_flat)
    {
        FOR3(i, j, k)
        {
            h[i][j] = h_UU[i][j] = TensorAlgebra::delta(i, j);
            d1_h[i][j][k] = chris[i][j][k] = 0.;
            Gamma_U[i] = 0.;
            FOR1(l) { d2_h[i][j][k][l] = 0.; }
        }
        if (is_flat)
            return;

        h = load_symmetric(a_vars, a_iv, a_first_h);
        h_UU = TensorAlgebra::compute_inverse_sym(h);
        FOR1(i)
        {
            for (int j = i; j < SpaceDim; ++j)
            {
                const int comp = symmetric_component(a_first_h, i, j);
                auto f = [&](const IntVect &iv) { return a_vars(iv, comp); };
                FOR1(k)
                {
                    d1_h[i][j][k] = d1_h[j][i][k] =
                        FiniteDifferences::derivative(f, a_iv, a_dx, k);
                    for (int l = k; l < SpaceDim; ++l)
                    {
                        const Real d2 = FiniteDifferences::second_derivative(
                            f, a_iv, a_dx, k, l);
                        d2_h[i][j][k][l] = d2_h[i][j][l][k] = d2;
                        d2_h[j][i][k][l] = d2_h[j][i][l][k] = d2;
                    }
                }
            }
        }
        FOR3(i, j, k)
        {
            FOR1(l) { chris[i][j][k] += h_UU[i][l] * chris_L(l, j, k); }
        }
        FOR3(i, j, k) { Gamma_U[i] += h_UU[j][k] * chris[i][j][k]; }
    }

    Real chris_L(const int l, const int j, const int k) const
    {
        return 0.5 * (d1_h[l][j][k] + d1_h[l][k][j] - d1_h[j][k][l]);
    }

    Real compute_ricci_scalar() const
    {
        Real out = 0.;
        if (is_flat)
            return out;
        FOR2(i, j)
        {
            FOR2(k, l)
            {
                Real term = d2_h[j][l][i][k] - d2_h[k][l][i][j];
                FOR1(p)
                {
                    term += chris_L(p, i, l) * chris[p][j][k] -
                            chris_L(p, i, j) * chris[p][k][l];
                }
                out += h_UU[i][j] * h_UU[k][l] * term;
            }
        }
        return out;
    }

    //! Laplacian of a scalar from its partial derivatives
    Real compute_laplacian(const Tensor<1, Real> &a_d1,
                           const Tensor<2, Real> &a_d2) const
    {
        Real out = 0.;
        FOR1(i)
        {
            out -= Gamma_U[i] * a_d1[i];
            FOR1(j) { out += h_UU[i][j] * a_d2[i][j]; }
        }
        return out;
    }

    //! D^j T_ij of a symmetric tensor, a_d1[i][j][k] = d_k T_ij
    Tensor<1, Real> compute_divergence(const Tensor<2, Real> &a_T,
                                       const Tensor<3, Real> &a_d1) const
    {
        Tensor<1, Real> out;
        FOR1(i)
        {
            out[i] = 0.;
            FOR2(j, k) { out[i] += h_UU[j][k] * a_d1[i][j][k]; }
            if (is_flat)
                continue;
            FOR1(l)
            {
                out[i] -= Gamma_U[l] * a_T[i][l];
                FOR2(j, k)
                {
                    out[i] -= h_UU[j][k] * chris[l][k][i] * a_T[l][j];
                }
            }
        }
        return out;
    }

    //! (L W)_ij = D_i W_j + D_j W_i - (2/3) h_ij D_k W^k, and its divergence.
    //! a_d1[k][i] = d_i W^k, a_d2[k][i][j] = d_i d_j W^k
    void compute_LW(Tensor<2, Real> &a_LW, Tensor<1, Real> &a_divergence,
                    const Tensor<1, Real> &a_W, const Tensor<2, Real> &a_d1,
                    const Tensor<3, Real> &a_d2) const
    {
        const Real third = 2. / 3.;
        Real theta = 0.;
        Tensor<1, Real> d1_theta;
        FOR1(l)
        {
            theta += a_d1[l][l];
            d1_theta[l] = 0.;
            FOR1(k) { d1_theta[l] += a_d2[k][k][l]; }
        }
        Tensor<3, Real> d1_LW;
        FOR2(i, j)
        {
            a_LW[i][j] = -third * h[i][j] * theta;
            FOR1(k)
            {
                a_LW[i][j] += a_W[k] * d1_h[i][j][k] + h[k][j] * a_d1[k][i] +
                              h[i][k] * a_d1[k][j];
            }
            FOR1(l)
            {
                Real sum =
                    -third * (d1_h[i][j][l] * theta + h[i][j] * d1_theta[l]);
                FOR1(k)
                {
                    sum +=
                        a_d1[k][l] * d1_h[i][j][k] + a_W[k] * d2_h[i][j][k][l] +
                        d1_h[k][j][l] * a_d1[k][i] + h[k][j] * a_d2[k][i][l] +
                        d1_h[i][k][l] * a_d1[k][j] + h[i][k] * a_d2[k][j][l];
                }
                d1_LW[i][j][l] = sum;
            }
        }
        a_divergence = compute_divergence(a_LW, d1_LW);
    }

    Real compute_square(const Tensor<2, Real> &a_T) const
    {
        Real out = 0.;
        Tensor<2, Real> mixed;
        FOR2(i, j)
        {
            mixed[i][j] = 0.;
            FOR1(k) { mixed[i][j] += h_UU[i][k] * a_T[k][j]; }
        }
        FOR2(i, j) { out += mixed[i][j] * mixed[j][i]; }
        return out;
    }

    void remove_trace(Tensor<2, Real> &a_T) const
    {
        remove_trace(a_T, h, h_UU);
    }

    static void remove_trace(Tensor<2, Real> &a_T, const Tensor<2, Real> &a_h,
                             const Tensor<2, Real> &a_h_UU)
    {
        Real trace = 0.;
        FOR2(i, j) { trace += a_h_UU[i][j] * a_T[i][j]; }
        FOR2(i, j) { a_T[i][j] -= a_h[i][j] * trace / 3.; }
    }
};

#endif /* CONFORMALGEOMETRY_HPP_ */
