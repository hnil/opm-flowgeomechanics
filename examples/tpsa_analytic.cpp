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

// TPSA on the analytic cases of mech_standalone: exact displacement on every boundary face, the
// eigenstrain of case=gauss as a solid-pressure source. The stress error is printed after the first
// time step. The deck must be water-only with MECH and MECHSOLV TPSA, and uniform YMODULE/PRATIO.

#include "config.h"

#include <opm/models/blackoil/blackoilconvectivemixingmodule.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/blackoil/blackoilonephaseindices.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>
#include <opm/simulators/flow/BlackoilModelProperties.hpp>
#include <opm/simulators/flow/Main.hpp>
#include <opm/simulators/flow/TTagFlowProblemTPSA.hpp>

#include <opm/common/utility/VoigtArray.hpp>

#include "AnalyticMechFields.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Parameters
{
struct AnalyticCase { static constexpr auto value = "bend_x"; };
struct AnalyticSigma { static constexpr auto value = "1e7"; };
struct AnalyticGaussWidths { static constexpr auto value = "200,200,20"; };
struct AnalyticGaussE0 { static constexpr auto value = "1e-3"; };
struct AnalyticSourceXyz { static constexpr auto value = ""; };
struct AnalyticSourceCell { static constexpr auto value = ""; };
struct AnalyticOutput { static constexpr auto value = ""; };
} // namespace Opm::Parameters

namespace Opm
{
template <class TypeTag>
class TpsaAnalyticProblem : public FlowProblemTPSA<TypeTag>
{
    using Parent = FlowProblemTPSA<TypeTag>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Evaluation = GetPropType<TypeTag, Properties::EvaluationTPSA>;
    using IndicesTPSA = GetPropType<TypeTag, Properties::IndicesTPSA>;
    static constexpr int numEq = getPropValue<TypeTag, Properties::NumEqTPSA>();
    using EvalDimVector = Dune::FieldVector<Evaluation, 3>;

public:
    using MechBCData = typename Parent::MechBCData;

    explicit TpsaAnalyticProblem(Simulator& simulator)
        : Parent(simulator)
    {
    }

    static void registerParameters()
    {
        Parent::registerParameters();
        Parameters::Register<Parameters::AnalyticCase>("bend_x, bend_y, flex_x, flex_y, linear or gauss");
        Parameters::Register<Parameters::AnalyticSigma>("Peak stress (Pa) of the bending and flexure cases");
        Parameters::Register<Parameters::AnalyticGaussWidths>("Widths ax,ay,az (m) of the gauss eigenstrain");
        Parameters::Register<Parameters::AnalyticGaussE0>("Peak eigenstrain of case gauss");
        Parameters::Register<Parameters::AnalyticSourceXyz>("Centre x,y,z of case gauss; empty = model centre");
        Parameters::Register<Parameters::AnalyticSourceCell>("Centre of case gauss at the centroid of cell i,j,k "
                                                             "(1-based); overrides the x,y,z centre");
        Parameters::Register<Parameters::AnalyticOutput>("File for cell, centroid, TPSA and exact stress");
    }

    MechBCData mechBoundaryCondition(const unsigned int cell, const int dir)
    {
        init_();
        const auto it = faceCentre_.find(6 * std::size_t(cell) + dir);
        if (it == faceCentre_.end()) {
            throw std::logic_error("tpsa_analytic: no boundary face for cell " + std::to_string(cell));
        }
        double u[3];
        field_->displacement(it->second.data(), u);
        return {BCMECHType::FIXED, EvalDimVector {u[0], u[1], u[2]}, 0.0, 0.0};
    }

    void tpsaSource(Dune::FieldVector<Evaluation, numEq>& sourceTerm, unsigned cell, unsigned timeIdx)
    {
        Parent::tpsaSource(sourceTerm, cell, timeIdx);
        init_();
        sourceTerm[IndicesTPSA::contiSolidPresEqIdx] += -load_[cell] / this->lame(cell);
    }

    void endTimeStep() override
    {
        Parent::endTimeStep();
        if (!reported_) {
            report_();
            reported_ = true;
        }
    }

private:
    void init_()
    {
        if (field_) {
            return;
        }
        const auto& grid = this->simulator().vanguard().grid();
        const auto& gv = this->gridView();
        const auto& mapper = this->elementMapper();
        std::array<double, 3> lo {1e300, 1e300, 1e300}, hi {-1e300, -1e300, -1e300};
        for (const auto& v : vertices(gv)) {
            const auto x = v.geometry().corner(0);
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], x[d]);
                hi[d] = std::max(hi[d], x[d]);
            }
        }
        const double mu = this->shearModulus(0), lam = this->lame(0);
        E_ = mu * (3 * lam + 2 * mu) / (lam + mu);
        nu_ = lam / (2 * (lam + mu));

        std::array<double, 3> src, aw;
        const std::string sxyz = Parameters::Get<Parameters::AnalyticSourceXyz>();
        if (sxyz.empty()) {
            for (int d = 0; d < 3; ++d)
                src[d] = 0.5 * (lo[d] + hi[d]);
        } else {
            std::sscanf(sxyz.c_str(), "%lf,%lf,%lf", &src[0], &src[1], &src[2]);
        }
        const std::string scell = Parameters::Get<Parameters::AnalyticSourceCell>();
        if (!scell.empty()) {
            int si = 0, sj = 0, sk = 0;
            std::sscanf(scell.c_str(), "%d,%d,%d", &si, &sj, &sk);
            const auto dims = grid.logicalCartesianSize();
            const int gsrc = (si - 1) + dims[0] * ((sj - 1) + dims[1] * (sk - 1));
            bool found = false;
            for (const auto& e : elements(gv)) {
                if (grid.globalCell()[mapper.index(e)] == gsrc) {
                    const auto cc = e.geometry().center();
                    src = {cc[0], cc[1], cc[2]};
                    found = true;
                }
            }
            if (!found) {
                throw std::runtime_error("tpsa_analytic: source cell " + scell + " is not active");
            }
        }
        std::sscanf(Parameters::Get<Parameters::AnalyticGaussWidths>().c_str(), "%lf,%lf,%lf", &aw[0], &aw[1],
                    &aw[2]);
        case_ = Parameters::Get<Parameters::AnalyticCase>();
        sigma_ = std::stod(Parameters::Get<Parameters::AnalyticSigma>());
        field_ = std::make_unique<AnalyticMech::Field>(case_, E_, nu_, sigma_, lo, hi, src, aw,
                                                       std::stod(Parameters::Get<Parameters::AnalyticGaussE0>()));

        const std::size_t nc = gv.size(0);
        load_.assign(nc, 0.0);
        exact_.assign(nc, {0, 0, 0, 0, 0, 0});
        std::vector<std::array<double, 3>> qp;
        std::vector<double> qw;
        for (const auto& e : elements(gv)) {
            const unsigned c = mapper.index(e);
            for (const auto& is : intersections(gv, e)) {
                if (is.boundary()) {
                    // TPSA asks for one value per cell side; use the area-weighted centre of its sub-faces
                    const auto x = is.geometry().center();
                    const double a = is.geometry().volume();
                    auto& fc = faceCentre_[6 * std::size_t(c) + is.indexInInside()];
                    auto& fa = faceArea_[6 * std::size_t(c) + is.indexInInside()];
                    for (int d = 0; d < 3; ++d) {
                        fc[d] = (fa * fc[d] + a * x[d]) / (fa + a);
                    }
                    fa += a;
                    ++faceCount_[6 * std::size_t(c) + is.indexInInside()];
                }
            }
            const auto cc = e.geometry().center();
            const double xc[3] = {cc[0], cc[1], cc[2]};
            load_[c] = field_->field(xc);
            if (!field_->gauss()) {
                exact_[c] = field_->stress(xc);
                continue;
            }
            // cell average of the exact stress, as in mech_standalone
            std::array<Dune::FieldVector<double, 3>, 8> X;
            for (int k = 0; k < 8; ++k)
                X[k] = grid.vertexPosition(gv.indexSet().subIndex(e, k, 3));
            AnalyticMech::hex_quadrature(X, qp, qw);
            double vol = 0;
            std::array<double, 6> sav {0, 0, 0, 0, 0, 0};
            for (std::size_t q = 0; q < qp.size(); ++q) {
                const auto s = field_->stress(qp[q].data());
                vol += qw[q];
                for (int k = 0; k < 6; ++k)
                    sav[k] += qw[q] * s[k];
            }
            for (int k = 0; k < 6; ++k)
                exact_[c][k] = sav[k] / vol;
        }
    }

    void report_()
    {
        init_();
        const auto& gv = this->gridView();
        const auto& mapper = this->elementMapper();
        const auto& mech = this->geoMechModel();
        // TPSA Voigt order xx, yy, zz, yz, xz, xy to xx, yy, zz, xy, yz, xz
        const VoigtIndex vi[6] = {VoigtIndex::XX, VoigtIndex::YY, VoigtIndex::ZZ,
                                  VoigtIndex::XY, VoigtIndex::YZ, VoigtIndex::XZ};
        double smax = 0;
        for (const auto& s : exact_)
            for (double v : s)
                smax = std::max(smax, std::abs(v));
        if (!field_->gauss())
            smax = std::max(smax, sigma_);
        // both signs, since the reconstruction's sign convention is not part of the test
        double num[2] = {0, 0}, den = 0, numn[2] = {0, 0}, denn = 0, emax[2] = {0, 0};
        double unum = 0, uden = 0;
        std::vector<std::array<double, 6>> sim(exact_.size());
        for (const auto& e : elements(gv)) {
            const unsigned c = mapper.index(e);
            const auto st = mech.stress(c, false);
            for (int k = 0; k < 6; ++k)
                sim[c][k] = st[vi[k]];
            const auto cc = e.geometry().center();
            const double vol = e.geometry().volume();
            const double xc[3] = {cc[0], cc[1], cc[2]};
            const bool near = !field_->gauss() || field_->shape(xc) > std::exp(-4.0);
            for (int k = 0; k < 6; ++k) {
                den += vol * exact_[c][k] * exact_[c][k];
                denn += near ? vol * exact_[c][k] * exact_[c][k] : 0.0;
                for (int sg = 0; sg < 2; ++sg) {
                    const double d = (sg == 0 ? 1.0 : -1.0) * sim[c][k] - exact_[c][k];
                    num[sg] += vol * d * d;
                    numn[sg] += near ? vol * d * d : 0.0;
                    emax[sg] = std::max(emax[sg], std::abs(d));
                }
            }
            double u[3];
            field_->displacement(xc, u);
            const auto& ms = mech.materialState(c, /*timeIdx=*/0);
            for (int d = 0; d < 3; ++d) {
                const double du = decay<Scalar>(ms.displacement(d)) - u[d];
                unum += vol * du * du;
                uden += vol * u[d] * u[d];
            }
        }
        const int sg = num[0] <= num[1] ? 0 : 1;
        std::size_t multi = 0;
        for (const auto& [k, n] : faceCount_) {
            multi += n > 1;
        }
        std::printf("tpsa_analytic: %zu boundary cell sides with more than one sub-face\n", multi);
        std::printf("tpsa_analytic case %s cells %zu E %.4g nu %.4g: stress rel L2 %.4e (%s: %.4e), "
                    "max err / max stress %.4e (max stress %.4g MPa), stress sign %+d (other sign rel L2 %.3e), "
                    "disp rel L2 %.4e, source %.2f %.2f %.2f\n",
                    case_.c_str(), exact_.size(), E_, nu_, std::sqrt(num[sg] / den),
                    field_->gauss() ? "within 2a" : "all", std::sqrt(numn[sg] / std::max(denn, 1e-300)),
                    emax[sg] / smax, smax / 1e6, sg == 0 ? 1 : -1, std::sqrt(num[1 - sg] / den),
                    std::sqrt(unum / std::max(uden, 1e-300)), field_->source()[0], field_->source()[1],
                    field_->source()[2]);
        const std::string out = Parameters::Get<Parameters::AnalyticOutput>();
        if (!out.empty()) {
            std::FILE* fp = std::fopen(out.c_str(), "w");
            for (const auto& e : elements(gv)) {
                const unsigned c = mapper.index(e);
                const auto cc = e.geometry().center();
                std::fprintf(fp, "%d %.6f %.6f %.6f", this->simulator().vanguard().grid().globalCell()[c], cc[0],
                             cc[1], cc[2]);
                for (int k = 0; k < 6; ++k)
                    std::fprintf(fp, " %.6e", (sg == 0 ? 1.0 : -1.0) * sim[c][k]);
                for (int k = 0; k < 6; ++k)
                    std::fprintf(fp, " %.6e", exact_[c][k]);
                std::fprintf(fp, "\n");
            }
            std::fclose(fp);
        }
    }

    std::unique_ptr<AnalyticMech::Field> field_;
    std::map<std::size_t, std::array<double, 3>> faceCentre_;
    std::map<std::size_t, double> faceArea_;
    std::map<std::size_t, int> faceCount_;
    std::vector<double> load_;
    std::vector<std::array<double, 6>> exact_;
    std::string case_;
    double E_ = 0, nu_ = 0, sigma_ = 0;
    bool reported_ = false;
};
} // namespace Opm

namespace Opm::Properties
{
namespace TTag
{
struct TpsaAnalytic {
    using InheritsFrom = std::tuple<FlowProblem, FlowProblemTpsa>;
};
} // namespace TTag

template <class TypeTag>
struct Linearizer<TypeTag, TTag::TpsaAnalytic> {
    using type = TpfaLinearizer<TypeTag>;
};

template <class TypeTag>
struct LocalResidual<TypeTag, TTag::TpsaAnalytic> {
    using type = BlackOilLocalResidualTPFA<TypeTag>;
};

template <class TypeTag>
struct EnableDiffusion<TypeTag, TTag::TpsaAnalytic> {
    static constexpr bool value = false;
};

template <class TypeTag>
struct Indices<TypeTag, TTag::TpsaAnalytic> {
private:
    using BaseTypeTag = TTag::FlowProblem;
    using FluidSystem = GetPropType<BaseTypeTag, Properties::FluidSystem>;

public:
    using type = BlackOilOnePhaseIndices<getPropValue<TypeTag, Properties::EnableSolvent>(),
                                         getPropValue<TypeTag, Properties::EnableExtbo>(),
                                         getPropValue<TypeTag, Properties::EnablePolymer>(),
                                         /*numEnergyVars=*/0,
                                         getPropValue<TypeTag, Properties::EnableFoam>(),
                                         getPropValue<TypeTag, Properties::EnableBrine>(),
                                         /*PVOffset=*/0,
                                         /*enabledCompIdx=*/FluidSystem::waterCompIdx,
                                         getPropValue<TypeTag, Properties::EnableBioeffects>()>;
};

template <class TypeTag>
struct EnableMech<TypeTag, TTag::TpsaAnalytic> {
    static constexpr bool value = true;
};

template <class TypeTag>
struct Problem<TypeTag, TTag::TpsaAnalytic> {
    using type = TpsaAnalyticProblem<TypeTag>;
};

template <class TypeTag>
struct NonlinearSystem<TypeTag, TTag::TpsaAnalytic> {
    using type = NonlinearSystemBlackOilReservoirTPSA<TypeTag>;
};
} // namespace Opm::Properties

int
main(int argc, char** argv)
{
    using TypeTag = Opm::Properties::TTag::TpsaAnalytic;
    auto mainObject = std::make_unique<Opm::Main>(argc, argv);
    const int ret = mainObject->runStatic<TypeTag>();
    mainObject.reset(); // calls MPI_Finalize
    return ret;
}
