/*
  Copyright 2026 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef OPM_GEOMECH_ANALYTIC_MECH_FIELDS_HPP
#define OPM_GEOMECH_ANALYTIC_MECH_FIELDS_HPP

// Exact linear-elastic fields shared by the VEM and TPSA analytic test drivers.

#include <dune/common/fvector.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Opm::AnalyticMech
{
// phi with lap(phi) = exp(-sum x_i^2/a_i^2): gradient and Hessian (xx, yy, zz, xy, yz, xz) by the
// heat-kernel integral phi = -int_0^inf (e^{t lap} g) dt, trapezoid in log t.
inline void
gauss_potential(const double x[3], const double a[3], double grad[3], double hess[6])
{
    const double amin = std::min({a[0], a[1], a[2]}), amax = std::max({a[0], a[1], a[2]});
    const double s0 = std::log(1e-8 * amin * amin), s1 = std::log(1e9 * amax * amax);
    const int n = 600;
    const double ds = (s1 - s0) / n;
    for (int k = 0; k < 3; ++k)
        grad[k] = 0;
    for (int k = 0; k < 6; ++k)
        hess[k] = 0;
    for (int i = 0; i <= n; ++i) {
        const double t = std::exp(s0 + i * ds), w = (i == 0 || i == n ? 0.5 : 1.0) * ds * t;
        double d[3], ex = 0, pre = 1;
        for (int k = 0; k < 3; ++k) {
            d[k] = a[k] * a[k] + 4 * t;
            pre *= a[k] / std::sqrt(d[k]);
            ex += x[k] * x[k] / d[k];
        }
        if (ex > 700)
            continue;
        const double P = w * pre * std::exp(-ex);
        for (int k = 0; k < 3; ++k) {
            grad[k] += P * 2 * x[k] / d[k];
            hess[k] += P * (2 / d[k] - 4 * x[k] * x[k] / (d[k] * d[k]));
        }
        hess[3] -= P * 4 * x[0] * x[1] / (d[0] * d[1]);
        hess[4] -= P * 4 * x[1] * x[2] / (d[1] * d[2]);
        hess[5] -= P * 4 * x[0] * x[2] / (d[0] * d[2]);
    }
}

// 27-point Gauss rule on the trilinear map of a hex (Dune corner order): points and weights (|J| included)
inline void
hex_quadrature(const std::array<Dune::FieldVector<double, 3>, 8>& X, std::vector<std::array<double, 3>>& pts,
               std::vector<double>& wts)
{
    const double gp[3] = {0.5 - 0.5 * std::sqrt(0.6), 0.5, 0.5 + 0.5 * std::sqrt(0.6)};
    const double gw[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
    pts.clear();
    wts.clear();
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            for (int c = 0; c < 3; ++c) {
                const double r[3] = {gp[a], gp[b], gp[c]};
                std::array<double, 3> p {0, 0, 0};
                double J[3][3] = {{0}};
                for (int k = 0; k < 8; ++k) {
                    double N = 1, dN[3];
                    for (int e = 0; e < 3; ++e)
                        N *= ((k >> e) & 1) ? r[e] : 1 - r[e];
                    for (int e = 0; e < 3; ++e) {
                        dN[e] = ((k >> e) & 1) ? 1.0 : -1.0;
                        for (int f = 0; f < 3; ++f)
                            if (f != e)
                                dN[e] *= ((k >> f) & 1) ? r[f] : 1 - r[f];
                    }
                    for (int i = 0; i < 3; ++i) {
                        p[i] += N * X[k][i];
                        for (int j = 0; j < 3; ++j)
                            J[i][j] += X[k][i] * dN[j];
                    }
                }
                const double det = J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1])
                    - J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0])
                    + J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
                pts.push_back(p);
                wts.push_back(gw[a] * gw[b] * gw[c] * std::abs(det));
            }
}

// Voigt order xx, yy, zz, xy, yz, xz; tension positive; stress is total (sigma(u) - field I).
//   bend_x|bend_y : pure bending, sigma_ll = E kappa Z, kappa from sigma at the top
//   flex_x|flex_y : plane-strain cantilever, Airy a L Z^3 + b L Z
//   linear        : constant strain
//   gauss         : isotropic eigenstrain e0 exp(-sum x_i^2/a_i^2) around src, infinite-space solution
class Field
{
public:
    Field(const std::string& cs, double E, double nu, double sigma, const std::array<double, 3>& lo,
          const std::array<double, 3>& hi, const std::array<double, 3>& src, const std::array<double, 3>& aw,
          double e0)
        : cs_(cs), E_(E), nu_(nu), src_(src), aw_(aw), e0_(e0)
    {
        if (cs != "bend_x" && cs != "bend_y" && cs != "flex_x" && cs != "flex_y" && cs != "linear"
            && cs != "gauss")
            throw std::invalid_argument("unknown analytic case " + cs);
        for (int d = 0; d < 3; ++d)
            x0_[d] = 0.5 * (lo[d] + hi[d]);
        half_ = 0.5 * (hi[2] - lo[2]);
        kappa_ = sigma / (E * half_);
        l_ = cs == "flex_y" ? 1 : 0;
        a_ = sigma / (6 * 0.5 * (hi[l_] - lo[l_]) * half_);
        mu_ = E / (2 * (1 + nu));
        lam_ = E * nu / ((1 + nu) * (1 - 2 * nu));
        Af_ = (1 + nu) / (1 - nu) * e0;
    }

    bool gauss() const { return cs_ == "gauss"; }
    const std::array<double, 3>& source() const { return src_; }
    const std::array<double, 3>& widths() const { return aw_; }

    // eigenstrain shape exp(-sum x_i^2/a_i^2)
    double shape(const double* p) const
    {
        double r2 = 0;
        for (int d = 0; d < 3; ++d)
            r2 += (p[d] - src_[d]) * (p[d] - src_[d]) / (aw_[d] * aw_[d]);
        return std::exp(-r2);
    }

    // potential load (Pa) of the eigenstrain: 3 K e0 shape
    double field(const double* p) const
    { return gauss() ? (3 * lam_ + 2 * mu_) * e0_ * shape(p) : 0.0; }

    void displacement(const double* p, double u[3]) const
    {
        const double X = p[0] - x0_[0], Y = p[1] - x0_[1], Z = p[2] - x0_[2];
        const double Ep = E_ / (1 - nu_ * nu_), nup = nu_ / (1 - nu_), G2 = 2 * (1 + nu_) / E_;
        const double bb = -3 * a_ * half_ * half_;
        if (cs_ == "gauss") {
            const double x[3] = {p[0] - src_[0], p[1] - src_[1], p[2] - src_[2]};
            double gr[3], h[6];
            gauss_potential(x, aw_.data(), gr, h);
            for (int d = 0; d < 3; ++d)
                u[d] = Af_ * gr[d];
        } else if (cs_ == "flex_x" || cs_ == "flex_y") {
            const double L = l_ == 0 ? X : Y;
            u[l_] = 3 * a_ * L * L * Z / Ep + nup * a_ * Z * Z * Z / Ep - G2 * (a_ * Z * Z * Z + bb * Z);
            u[1 - l_] = 0;
            u[2] = -3 * nup * a_ * L * Z * Z / Ep - a_ * L * L * L / Ep;
        } else if (cs_ == "bend_x") {
            u[0] = kappa_ * X * Z, u[1] = -nu_ * kappa_ * Y * Z;
            u[2] = -0.5 * kappa_ * (X * X + nu_ * (Z * Z - Y * Y));
        } else if (cs_ == "bend_y") {
            u[1] = kappa_ * Y * Z, u[0] = -nu_ * kappa_ * X * Z;
            u[2] = -0.5 * kappa_ * (Y * Y + nu_ * (Z * Z - X * X));
        } else {
            u[0] = 1e-4 * X + 2e-4 * Y - 1e-4 * Z, u[1] = -3e-4 * Y + 1e-4 * Z, u[2] = 2e-4 * X + 1e-4 * Z;
        }
    }

    std::array<double, 6> stress(const double* p) const
    {
        std::array<double, 6> s {0, 0, 0, 0, 0, 0};
        const double Z = p[2] - x0_[2];
        if (cs_ == "gauss") {
            const double x[3] = {p[0] - src_[0], p[1] - src_[1], p[2] - src_[2]};
            double gr[3], h[6];
            gauss_potential(x, aw_.data(), gr, h);
            const double g = shape(p);
            // 2 mu (grad grad psi - lap psi I), psi = Af phi; h is xx, yy, zz, xy, yz, xz
            for (int k = 0; k < 6; ++k)
                s[k] = 2 * mu_ * Af_ * (h[k] - (k < 3 ? g : 0.0));
        } else if (cs_ == "bend_x" || cs_ == "bend_y") {
            s[cs_ == "bend_y" ? 1 : 0] = E_ * kappa_ * Z;
        } else if (cs_ == "flex_x" || cs_ == "flex_y") {
            const double L = p[l_] - x0_[l_];
            s[l_] = 6 * a_ * L * Z;
            s[1 - l_] = nu_ * s[l_];
            s[l_ == 0 ? 5 : 4] = 3 * a_ * (half_ * half_ - Z * Z);
        } else {
            const double e[6] = {1e-4, -3e-4, 1e-4, 2e-4, 1e-4, 1e-4}; // engineering shears
            for (int k = 0; k < 3; ++k)
                s[k] = lam_ * (e[0] + e[1] + e[2]) + 2 * mu_ * e[k];
            for (int k = 3; k < 6; ++k)
                s[k] = mu_ * e[k];
        }
        return s;
    }

private:
    std::string cs_;
    double E_, nu_;
    std::array<double, 3> x0_ {}, src_, aw_;
    double e0_, half_ = 0, kappa_ = 0, a_ = 0, mu_ = 0, lam_ = 0, Af_ = 0;
    int l_ = 0;
};

} // namespace Opm::AnalyticMech

#endif
