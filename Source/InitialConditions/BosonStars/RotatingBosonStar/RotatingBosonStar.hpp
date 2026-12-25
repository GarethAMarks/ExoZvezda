/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef ROTATINGBOSONSTAR_HPP_
#define ROTATINGBOSONSTAR_HPP_

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/*
 * A stationary, axisymmetric boson star, read from a table that
 * make_star_table.py writes from the output of
 * https://github.com/GarethAMarks/Rotating_BS_solver, and boosted along x.
 *
 * With xi^i = (-y, x, 0) the rotational Killing vector, the star at rest is
 *
 *     gamma_ij = A delta_ij + C xi_i xi_j ,   beta^i = -Omega xi^i ,
 *     phi      = q (x +- i y)^m exp(i omega t) ,
 *
 * where alpha, A, C, Omega and q are smooth functions of x^2 + y^2 and z^2,
 * including on the axis. They are tabulated on a uniform grid in
 * r / (L + r) and theta, and interpolated with 6-point Lagrange polynomials.
 *
 * The solver's phase omega t + m varphi makes the angular momentum point along
 * -z. a_spin_sign = 1 reflects the star such that it points along +z.
 *
 * The metric is transformed as a 4-metric together with its first derivatives,
 * so the boosted data solve the constraints as well as the table does.
 *
 * With a_scale = c, the star is evaluated at coordinates c^2 (x - x_star),
 * which gives the same star in coordinates where the metric tends to
 * c^4 delta_ij.
 */
class RotatingBosonStar
{
  public:
    using vector_t = std::array<double, 3>;
    using matrix_t = std::array<std::array<double, 3>, 3>;
    using complex_t = std::complex<double>;

    struct Vars
    {
        matrix_t gamma, K;               //!< lower indices
        double lapse;                    //!< of the boosted stationary frame
        vector_t shift;                  //!< upper index
        complex_t phi, Pi;               //!< Pi = -n^a d_a phi
        std::array<complex_t, 3> d1_phi; //!< spatial derivatives
    };

    RotatingBosonStar() = default;

    explicit RotatingBosonStar(const std::string &a_filename,
                               const int a_spin_sign = 1)
        : m_spin_sign(a_spin_sign)
    {
        std::ifstream file(a_filename);
        if (!file)
            throw std::runtime_error("RotatingBosonStar: cannot open " +
                                     a_filename);
        std::string line;
        while (file.peek() == '#')
            std::getline(file, line);
        file >> m_omega >> m_m >> m_mass >> m_charge >> m_L >> m_nr >> m_nt;
        if (!file || m_nr < 6 || m_nt < 7)
            throw std::runtime_error("RotatingBosonStar: bad header in " +
                                     a_filename);
        m_table.resize(size_t(m_nr) * m_nt);
        for (auto &row : m_table)
            for (auto &value : row)
                file >> value;
        if (!file)
            throw std::runtime_error("RotatingBosonStar: " + a_filename +
                                     " is truncated");
    }

    bool is_defined() const { return !m_table.empty(); }
    double get_frequency() const { return m_omega; }
    double get_mass() const { return m_mass; }
    double get_charge() const { return m_charge; }
    //! Component of the angular momentum along z
    double get_spin() const { return m_spin_sign * m_m * m_charge; }

    //! 3+1 variables on the slice t = 0, where the centre is at a_position
    Vars compute(const vector_t &a_x, const vector_t &a_position,
                 const double a_velocity, const double a_phase = 0.,
                 const double a_scale = 1.) const
    {
        const double cosh = 1. / sqrt(1. - a_velocity * a_velocity);
        const double sinh = a_velocity * cosh;
        const double c2 = a_scale * a_scale, c4 = c2 * c2;

        // Rest frame, X = c2 cosh (x - v t), T = c2 cosh (t - v x)
        const double x_lab = c2 * (a_x[0] - a_position[0]);
        const Rest rest =
            compute_rest({cosh * x_lab, c2 * (a_x[1] - a_position[1]),
                          c2 * (a_x[2] - a_position[2])});
        const complex_t phase =
            std::polar(1., a_phase - m_omega * sinh * x_lab);

        // Lambda[a][b] = d (rest)^a / d (lab)^b, up to the factor c2
        double Lambda[4][4] = {{cosh, -sinh, 0., 0.},
                               {-sinh, cosh, 0., 0.},
                               {0., 0., 1., 0.},
                               {0., 0., 0., 1.}};
        double g[4][4];
        transform(g, rest.g, Lambda);
        double dg_half[4][4][4], dg[4][4][4]; // first index: derivative
        for (int e = 0; e < 4; ++e)
            transform(dg_half[e], rest.dg[e], Lambda);
        for (int c = 0; c < 4; ++c)
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                {
                    dg[c][a][b] = 0.;
                    for (int e = 0; e < 4; ++e)
                        dg[c][a][b] += Lambda[e][c] * dg_half[e][a][b];
                }

        Vars out;
        // 3+1 split in the coordinates c2 x^i
        double inverse[3][3];
        invert(inverse, g);
        double shift2 = 0.;
        for (int i = 0; i < 3; ++i)
        {
            out.shift[i] = 0.;
            for (int j = 0; j < 3; ++j)
                out.shift[i] += inverse[i][j] * g[0][j + 1];
            shift2 += out.shift[i] * g[0][i + 1];
        }
        out.lapse = sqrt(shift2 - g[0][0]);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                // -d_t gamma_ij + D_i beta_j + D_j beta_i
                double sum = -dg[0][i + 1][j + 1] + dg[i + 1][0][j + 1] +
                             dg[j + 1][0][i + 1];
                for (int k = 0; k < 3; ++k)
                    sum -= out.shift[k] *
                           (dg[i + 1][k + 1][j + 1] + dg[j + 1][k + 1][i + 1] -
                            dg[k + 1][i + 1][j + 1]);
                out.gamma[i][j] = c4 * g[i + 1][j + 1];
                out.K[i][j] = c4 * sum / (2. * out.lapse);
            }

        complex_t dphi[4];
        for (int a = 0; a < 4; ++a)
        {
            dphi[a] = 0.;
            for (int b = 0; b < 4; ++b)
                dphi[a] += Lambda[b][a] * rest.dphi[b];
            dphi[a] *= phase;
        }
        out.phi = rest.phi * phase;
        out.Pi = -dphi[0];
        for (int i = 0; i < 3; ++i)
        {
            out.Pi += out.shift[i] * dphi[i + 1];
            out.d1_phi[i] = c2 * dphi[i + 1];
        }
        out.Pi /= out.lapse;
        for (int i = 0; i < 3; ++i)
            out.shift[i] /= c2;
        return out;
    }

    //! alpha, A, C, Omega, q at a point of the rest frame
    std::array<double, 5> get_scalars(const vector_t &a_x) const
    {
        Scalars s;
        interpolate(s, a_x);
        return s.value;
    }

  private:
    int m_spin_sign = 1;
    double m_omega = 0., m_mass = 0., m_charge = 0., m_L = 1.;
    int m_m = 1, m_nr = 0, m_nt = 0;
    std::vector<std::array<double, 5>> m_table;

    struct Scalars
    {
        std::array<double, 5> value;
        std::array<vector_t, 5> d1;
    };

    //! 4-metric and scalar field of the star at rest, with their derivatives
    //! (first index of dg). The indices are t, x, y, z.
    struct Rest
    {
        double g[4][4], dg[4][4][4];
        complex_t phi, dphi[4];
    };

    static void transform(double (&a_out)[4][4], const double (&a_in)[4][4],
                          const double (&a_Lambda)[4][4])
    {
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
            {
                a_out[a][b] = 0.;
                for (int c = 0; c < 4; ++c)
                    for (int d = 0; d < 4; ++d)
                        a_out[a][b] +=
                            a_Lambda[c][a] * a_Lambda[d][b] * a_in[c][d];
            }
    }

    //! Inverse of the spatial part of a 4-metric
    static void invert(double (&a_out)[3][3], const double (&a_g)[4][4])
    {
        double det = 0.;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                const int i1 = 1 + (i + 1) % 3, i2 = 1 + (i + 2) % 3;
                const int j1 = 1 + (j + 1) % 3, j2 = 1 + (j + 2) % 3;
                a_out[i][j] =
                    a_g[i1][j1] * a_g[i2][j2] - a_g[i1][j2] * a_g[i2][j1];
            }
        for (int j = 0; j < 3; ++j)
            det += a_g[1][j + 1] * a_out[0][j];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                a_out[i][j] /= det;
    }

    //! Weights of 6-point Lagrange interpolation and differentiation on the
    //! nodes 0, ..., 5
    static void get_weights(double (&a_w)[6], double (&a_dw)[6],
                            const double a_s)
    {
        static const double denominator[6] = {-120., 24.,  -12.,
                                              12.,   -24., 120.};
        for (int a = 0; a < 6; ++a)
        {
            double product = 1., derivative = 0.;
            for (int b = 0; b < 6; ++b)
            {
                if (b == a)
                    continue;
                derivative = derivative * (a_s - b) + product;
                product *= a_s - b;
            }
            a_w[a] = product / denominator[a];
            a_dw[a] = derivative / denominator[a];
        }
    }

    void interpolate(Scalars &a_out, const vector_t &a_x) const
    {
        const double rho =
            std::max(sqrt(a_x[0] * a_x[0] + a_x[1] * a_x[1]), 1e-12);
        const double r = std::max(sqrt(rho * rho + a_x[2] * a_x[2]), 1e-9);
        const double pi = 3.14159265358979323846;
        const double theta = atan2(rho, std::abs(a_x[2]));
        const double hemisphere = (a_x[2] < 0.) ? -1. : 1.;

        const double h_xi = 1. / (m_nr - 1), h_theta = 0.5 * pi / (m_nt - 1);
        const double s_xi = r / (m_L + r) / h_xi, s_theta = theta / h_theta;
        const int i0 = std::min(std::max(int(s_xi) - 2, 0), m_nr - 6);
        const int j0 = std::min(int(s_theta), m_nt - 1) - 2;
        double w_xi[6], dw_xi[6], w_theta[6], dw_theta[6];
        get_weights(w_xi, dw_xi, s_xi - i0);
        get_weights(w_theta, dw_theta, s_theta - j0);

        std::array<double, 5> d_r = {}, d_theta = {};
        a_out.value = {};
        for (int j = 0; j < 6; ++j)
        {
            // even about theta = 0 and pi / 2
            int jj = std::abs(j0 + j);
            if (jj > m_nt - 1)
                jj = 2 * (m_nt - 1) - jj;
            for (int i = 0; i < 6; ++i)
            {
                const auto &row = m_table[size_t(i0 + i) * m_nt + jj];
                const double w = w_xi[i] * w_theta[j];
                const double wr = dw_xi[i] * w_theta[j];
                const double wt = w_xi[i] * dw_theta[j];
                for (int n = 0; n < 5; ++n)
                {
                    a_out.value[n] += w * row[n];
                    d_r[n] += wr * row[n];
                    d_theta[n] += wt * row[n];
                }
            }
        }
        const double dxi_dr = m_L / ((m_L + r) * (m_L + r)) / h_xi;
        const vector_t e_theta = {a_x[0] * a_x[2] / (rho * r),
                                  a_x[1] * a_x[2] / (rho * r), -rho / r};
        for (int n = 0; n < 5; ++n)
            for (int i = 0; i < 3; ++i)
                a_out.d1[n][i] =
                    d_r[n] * dxi_dr * a_x[i] / r +
                    hemisphere * d_theta[n] / h_theta * e_theta[i] / r;
    }

    Rest compute_rest(const vector_t &a_x) const
    {
        Scalars s;
        interpolate(s, a_x);
        const double alpha = s.value[0], A = s.value[1], C = s.value[2];
        const double Omega = -m_spin_sign * s.value[3], q = s.value[4];

        const vector_t xi = {-a_x[1], a_x[0], 0.};
        const double d_xi[3][3] = {{0., 1., 0.}, {-1., 0., 0.}, {0., 0., 0.}};
        const double rho2 = a_x[0] * a_x[0] + a_x[1] * a_x[1];
        const vector_t d_rho2 = {2. * a_x[0], 2. * a_x[1], 0.};
        const double B = A + C * rho2;

        // z = (x -+ i y)^m
        const complex_t base(a_x[0], -m_spin_sign * a_x[1]);
        const complex_t base_power = std::pow(base, m_m - 1);
        const complex_t z = base_power * base;
        const complex_t d_z[3] = {
            double(m_m) * base_power,
            double(m_m) * base_power * complex_t(0., -m_spin_sign), 0.};

        Rest out;
        out.phi = q * z;
        out.dphi[0] = complex_t(0., m_omega) * out.phi;
        out.g[0][0] = -alpha * alpha + Omega * Omega * B * rho2;
        for (int a = 0; a < 4; ++a)
            for (int b = 0; b < 4; ++b)
                out.dg[0][a][b] = 0.;
        for (int i = 0; i < 3; ++i)
        {
            out.g[0][i + 1] = out.g[i + 1][0] = -Omega * B * xi[i];
            for (int j = 0; j < 3; ++j)
                out.g[i + 1][j + 1] = A * (i == j) + C * xi[i] * xi[j];
        }
        for (int k = 0; k < 3; ++k)
        {
            const double dA = s.d1[1][k], dC = s.d1[2][k];
            const double dOmega = -m_spin_sign * s.d1[3][k];
            const double dB = dA + dC * rho2 + C * d_rho2[k];
            auto &dg = out.dg[k + 1];
            dg[0][0] = -2. * alpha * s.d1[0][k] +
                       2. * Omega * dOmega * B * rho2 +
                       Omega * Omega * (dB * rho2 + B * d_rho2[k]);
            for (int i = 0; i < 3; ++i)
            {
                dg[0][i + 1] = dg[i + 1][0] =
                    -(dOmega * B + Omega * dB) * xi[i] - Omega * B * d_xi[k][i];
                for (int j = 0; j < 3; ++j)
                    dg[i + 1][j + 1] =
                        dA * (i == j) + dC * xi[i] * xi[j] +
                        C * (d_xi[k][i] * xi[j] + xi[i] * d_xi[k][j]);
            }
            out.dphi[k + 1] = s.d1[4][k] * z + q * d_z[k];
        }
        return out;
    }
};

#endif /* ROTATINGBOSONSTAR_HPP_ */
