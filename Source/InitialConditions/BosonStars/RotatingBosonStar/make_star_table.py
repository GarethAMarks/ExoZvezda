#!/usr/bin/env python3
"""Table for RotatingBosonStar.hpp from a scalar bs2d.dat of
https://github.com/GarethAMarks/Rotating_BS_solver (kappa = 8 pi, mu = 1).

usage: make_star_table.py bs2d.dat families2d.dat star.dat [n_r n_theta L]

families2d.dat of the same run supplies the mass and the charge (last line).

The scalar field is converted to the normalisation of ExoZvezda,
phi = sqrt(2) Phi. A solitonic star of ExoZvezda with sigma_solitonic is thus
one of the 2D solver with sigma = sigma_solitonic / sqrt(2).
"""
import re
import sys

import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline, RectBivariateSpline

GHOSTS = 6


def read_profile(filename):
    header = ''.join(line for line in open(filename) if line.startswith('#'))
    if 'matter=scalar' not in header:
        sys.exit('only scalar stars are supported')
    m = int(re.search(r'\bm=(\d+)', header).group(1))
    omega = float(re.search(r'omega=(\S+)', header).group(1))
    kappa = float(re.search(r'kappa=(\S+)', header).group(1))
    if abs(kappa / (8 * np.pi) - 1) > 1e-9:
        sys.exit('kappa must be 8 pi')
    data = np.loadtxt(filename)
    data = data.reshape(-1, int(data[:, 1].max()) + 1, data.shape[1])
    return m, omega, data


def to_origin(x, values, target, first):
    """Value at target of the even parabola in x through three nodes"""
    t = x[first:first + 3]**2
    out = 0.
    for a in range(3):
        weight = np.prod([(target**2 - t[b]) / (t[a] - t[b])
                          for b in range(3) if b != a])
        out = out + weight * values[first + a]
    return out


def smooth_scalars(m, data):
    """alpha, A, C, Omega, q on the nodes of the solver. The quotients by powers
    of r sin(theta) are extrapolated to the axis and the origin."""
    r, theta = data[:, 0, 2].copy(), data[0, :, 3]
    finite = np.isfinite(r) & (r < 1e6)
    data, r = data[finite], r[finite]
    r[0] = 0.
    f, l, g, W, phi = (data[:, :, k] for k in range(4, 9))
    rho = r[:, None] * np.sin(theta)
    with np.errstate(divide='ignore', invalid='ignore'):
        out = {'alpha': np.sqrt(f), 'A': l * g / f,
               'C': l * (1 - g) / f / rho**2, 'Omega': W / r[:, None],
               'q': np.sqrt(2) * phi / rho**m}
    for name in 'C', 'q':
        out[name][1:, 0] = to_origin(theta, out[name][1:].T, 0., 1)
    # 1 - g is a small difference close to the origin
    for name, first in ('C', 4), ('Omega', 1), ('q', 1):
        for i in range(first):
            out[name][i] = to_origin(r, out[name], r[i], first)
    return r, theta, out


def main():
    if len(sys.argv) not in (4, 7):
        sys.exit(__doc__)
    m, omega, data = read_profile(sys.argv[1])
    family = np.atleast_2d(np.loadtxt(sys.argv[2]))[-1]
    if abs(family[1] - omega) > 1e-9:
        sys.exit('the last model of the family has another frequency')
    mass, charge = family[3], family[5]
    n_r, n_theta, L = 801, 65, 4.
    if len(sys.argv) == 7:
        n_r, n_theta, L = int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])

    r, theta, scalars = smooth_scalars(m, data)
    k = GHOSTS
    index = np.arange(-k, len(r))
    r_even = np.r_[-r[k:0:-1], r]
    theta_even = np.r_[-theta[k:0:-1], theta, np.pi - theta[-2:-2 - k:-1]]
    index_of_r = InterpolatedUnivariateSpline(np.arcsinh(r_even), index, k=5)

    xi = np.linspace(0, 1, n_r)
    r_out = L * xi / np.maximum(1 - xi, 1e-12)
    inside = r_out <= r[-1]
    theta_out = np.linspace(0, np.pi / 2, n_theta)
    table = np.zeros((n_r, n_theta, 5))
    for n, (name, values) in enumerate(scalars.items()):
        values = np.concatenate([values[:, k:0:-1], values,
                                 values[:, -2:-2 - k:-1]], axis=1)
        values = np.concatenate([values[k:0:-1], values], axis=0)
        spline = RectBivariateSpline(index, theta_even, values, kx=5, ky=5, s=0)
        table[inside, :, n] = spline(index_of_r(np.arcsinh(r_out[inside])),
                                     theta_out)
        table[~inside, :, n] = 1. if name in ('alpha', 'A') else 0.

    with open(sys.argv[3], 'w') as out:
        out.write('# Rotating boson star for RotatingBosonStar.hpp, from '
                  'make_star_table.py\n'
                  '# omega m mass charge L n_r n_theta, then for each '
                  'r / (L + r) and theta: alpha A C Omega q\n')
        out.write('%.13g %d %.13g %.13g %.17g %d %d\n'
                  % (omega, m, mass, charge, L, n_r, n_theta))
        np.savetxt(out, table.reshape(-1, 5), fmt='%.16e')


if __name__ == '__main__':
    main()
