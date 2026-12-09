// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 SINTEF Digital

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 * \copydoc Opm::SaturationPressure
 */
#ifndef OPM_SATURATION_PRESSURE_HPP
#define OPM_SATURATION_PRESSURE_HPP

#include <opm/material/eos/CubicEOS.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <utility>

namespace Opm {

/*!
 * \brief Computes the saturation pressure of a mixture at a given temperature
 *        from the cubic equation of state.
 *
 * The bubble-point (dew-point) pressure of a liquid (vapour) with composition
 * \f$z\f$ is the pressure where an infinitesimal vapour (liquid) phase is in
 * equilibrium with it. Equilibrium requires equal component fugacities,
 * \f[
 *     x_i\,\phi_i^L(T,p,x) = y_i\,\phi_i^V(T,p,y),
 *     \qquad
 *     K_i = \frac{y_i}{x_i} = \frac{\phi_i^L}{\phi_i^V}.
 * \f]
 * With \f$x=z\f$ at a bubble point and \f$y=z\f$ at a dew point, the incipient
 * mole fractions \f$K_iz_i\f$ or \f$z_i/K_i\f$ must sum to one:
 * \f[
 *     S_b(p) = \sum_i K_i(p)z_i = 1
 *     \quad\hbox{or}\quad
 *     S_d(p) = \sum_i \frac{z_i}{K_i(p)} = 1.
 * \f]
 *
 * The search has four parts:
 * -# solve_() scans one branch in \f$\ln p\f$. At each pressure
 *    stationaryTrial_() solves fugacity equality for the incipient phase,
 *    and PressureSearch drives \f$F=\ln S\f$ to zero.
 * -# isBranchRoot_() rejects the trivial solution \f$K_i=1\f$ and a root on
 *    the other branch of the same envelope; knownPhaseStability_() rejects a
 *    root where the known phase is unstable.
 * -# traceEnvelope_() follows a two-phase interval in \f$\ln p\f$ from one
 *    certified boundary to the other.
 * -# dewPoint_() tries the upper (retrograde) dew point first and falls back
 *    on the lower dew point, the bubble point, and tracing the envelope from
 *    either.
 *
 * A finite scan can miss a two-phase interval narrower than its step, so a
 * failed search does not establish that no saturation pressure exists. In
 * single precision a near-critical dew search can also return the opposite
 * boundary of the same envelope.
 *
 * Input compositions must contain finite, non-negative mole fractions with a
 * positive total. They are rescaled to sum to one, so they need not do so on
 * entry.
 */
template <class Scalar, class FluidSystem>
class SaturationPressure
{
    static constexpr int numComponents = FluidSystem::numComponents;
    static constexpr int oilPhaseIdx = FluidSystem::oilPhaseIdx;
    static constexpr int gasPhaseIdx = FluidSystem::gasPhaseIdx;

    using FluidState = CompositionalFluidState<Scalar, FluidSystem>;
    using ParameterCache = typename FluidSystem::template ParameterCache<Scalar>;
    using Vector = Dune::FieldVector<Scalar, numComponents>;
    using Matrix = Dune::FieldMatrix<Scalar, numComponents, numComponents>;

public:
    using CompVec = std::array<Scalar, numComponents>;

    /// Computes the bubble-point pressure of a liquid with composition \p liquid at
    /// temperature \p temp, along with the equilibrium \p vapor composition.
    /// On failure, \p press and \p vapor are both unchanged.
    /// \return whether the calculation converged
    [[nodiscard]] static bool bubblePressure(const CompVec& liquid,
                                             const Scalar temp,
                                             const unsigned eosRegionIdx,
                                             Scalar& press,
                                             CompVec& vapor)
    {
        return publish_(solve_(normalized_(liquid), temp, eosRegionIdx, Mode::Bubble),
                        press, vapor);
    }

    /// Computes the dew-point pressure of a vapour with composition \p vapor at
    /// temperature \p temp, along with the equilibrium \p liquid composition.
    /// The upper (retrograde) dew point is preferred. If its initial search
    /// fails, trace the envelope from a lower dew point or a bubble point.
    /// Return the lower point only for a pure fluid or when a bubble point
    /// establishes the other boundary of the connected vapour/liquid envelope.
    /// On failure, \p press and \p liquid are both unchanged.
    /// \return whether the calculation converged
    [[nodiscard]] static bool dewPressure(const CompVec& vapor,
                                          const Scalar temp,
                                          const unsigned eosRegionIdx,
                                          Scalar& press,
                                          CompVec& liquid)
    {
        return publish_(dewPoint_(normalized_(vapor), temp, eosRegionIdx), press, liquid);
    }

private:
    // A saturation pressure and the composition of the incipient phase there.
    struct SaturationPoint
    {
        Scalar pressure;
        CompVec incipient;
    };

    static bool publish_(const std::optional<SaturationPoint>& point,
                         Scalar& press,
                         CompVec& incipient)
    {
        if (!point) {
            return false;
        }
        press = point->pressure;
        incipient = point->incipient;
        return true;
    }

    /// The dew-point search of dewPressure() for an already normalised \p z.
    static std::optional<SaturationPoint> dewPoint_(const CompVec& z,
                                                    const Scalar temp,
                                                    const unsigned eosRegionIdx)
    {
        if (auto upper = solve_(z, temp, eosRegionIdx, Mode::DewUpper)) {
            return upper;
        }

        // A pure fluid has the same bubble and dew pressure.
        const auto lower = solve_(z, temp, eosRegionIdx, Mode::DewLower);
        if (lower && std::ranges::count_if(z, [](const Scalar zi) { return zi > 0.0; }) == 1) {
            return lower;
        }

        // An independently located bubble boundary identifies an ordinary
        // envelope without needing to trace it from the lower dew point.
        const auto bubble = solve_(z, temp, eosRegionIdx, Mode::Bubble);
        if (lower && bubble && bubble->pressure >= lower->pressure) {
            return lower;
        }

        // A lower root alone is a seed, not a fallback answer: follow the
        // envelope up to its upper dew or bubble boundary. When both dew scans
        // miss a narrow envelope, trace down from its bubble boundary instead.
        if (lower) {
            return traceEnvelope_(z, temp, eosRegionIdx, *lower, /*fromBubble=*/false);
        }
        if (bubble) {
            return traceEnvelope_(z, temp, eosRegionIdx, *bubble, /*fromBubble=*/true);
        }
        return std::nullopt;
    }

    // The saturation-pressure branch being searched.  The bubble point and the
    // upper (retrograde) dew point are approached from the high-pressure side,
    // the lower dew point from the low-pressure side.
    enum class Mode { Bubble, DewUpper, DewLower };

    enum class Stability { Stable, Unstable, Indeterminate };

    // Floor a tolerance at a hundred machine epsilons so that Scalar can meet
    // it. In single precision every tolerance below sits at this floor.
    static constexpr Scalar precisionTolerance_(const Scalar minimum)
    {
        return std::max(minimum,
                        Scalar{100} * std::numeric_limits<Scalar>::epsilon());
    }

    static constexpr Scalar nonlinearTolerance_ = precisionTolerance_(Scalar{1.0e-12});
    static constexpr Scalar stabilityTolerance_ = precisionTolerance_(Scalar{1.0e-8});
    static constexpr Scalar boundaryResidualTolerance_ = precisionTolerance_(Scalar{1.0e-10});
    static constexpr Scalar boundaryPressureTolerance_ = precisionTolerance_(Scalar{1.0e-8});
    static constexpr Scalar rootVolumeTolerance_ = precisionTolerance_(Scalar{1.0e-9});
    static constexpr Scalar directionTolerance_ = precisionTolerance_(Scalar{1.0e-6});

    // Minimum L1 distance used to distinguish the incipient composition from
    // the feed; distinct EOS roots provide an independent check.
    static constexpr Scalar distinctCompositionDistance_ = 1.0e-3;
    // Maximum |ln K_i| of a trivial trial.
    static constexpr Scalar trivialKDistance_ = 1.0e-5;
    // Substitution passes between acceleration attempts.
    static constexpr int accelerationInterval_ = 4;
    // Substitution passes of an incipient-phase or stability trial before
    // Newton steps finish it.
    static constexpr int maxSubstitutions_ = 500;
    // Upper bound for the acceleration eigenvalue ratio. Keeping it below one
    // bounds r / (1 - r), the extrapolation factor.
    static constexpr Scalar maxAccelerationRatio_ = 0.98;
    // Step in ln Y used to finite-difference the Jacobian; this perturbs Y
    // relatively rather than by a fixed absolute amount.
    static constexpr Scalar jacobianStep_ = 1.0e-5;

    // Rescale a composition to sum to one. The boundary test compares S with
    // one, which a composition summing to 1 + d cannot meet once |d| exceeds
    // the tolerance.
    static CompVec normalized_(const CompVec& z)
    {
        const Scalar sum = std::accumulate(z.begin(), z.end(), Scalar{0});
        if (!positiveFinite_(sum)) {
            return z;
        }

        CompVec out{};
        std::ranges::transform(z, out.begin(),
                               [sum](const Scalar zi) { return zi / sum; });
        return out;
    }

    static bool positiveFinite_(const Scalar value)
    {
        return std::isnormal(value) && !std::signbit(value);
    }

    // Limit a logarithmic step to a factor-of-two change.
    static constexpr Scalar limitLogStep_(const Scalar step)
    {
        return std::clamp(step, -std::numbers::ln2_v<Scalar>, std::numbers::ln2_v<Scalar>);
    }

    // A state at temperature temp with both phases at composition z.
    static FluidState feedState_(const CompVec& z, const Scalar temp, const unsigned eosRegionIdx)
    {
        FluidState fs;
        fs.setEosRegionIndex(eosRegionIdx);
        fs.setTemperature(temp);
        for (int c = 0; c < numComponents; ++c) {
            fs.setMoleFraction(oilPhaseIdx, c, z[c]);
            fs.setMoleFraction(gasPhaseIdx, c, z[c]);
        }
        return fs;
    }

    static void setPressure_(FluidState& fs, const Scalar p)
    {
        fs.setPressure(oilPhaseIdx, p);
        fs.setPressure(gasPhaseIdx, p);
    }

    // Unnormalised trial amounts from equilibrium ratios: K z for a
    // vapour-like trial and z / K for a liquid-like one.
    static CompVec trialAmounts_(const CompVec& K, const CompVec& z, const bool vapourLike)
    {
        CompVec Y;
        for (int c = 0; c < numComponents; ++c) {
            Y[c] = vapourLike ? K[c] * z[c] : z[c] / K[c];
        }
        return Y;
    }

    // Every equilibrium ratio, Y_i / z_i or its inverse, lies within
    // trivialKDistance_ of one in log terms.
    static bool isTrivial_(const CompVec& Y, const CompVec& z)
    {
        for (int c = 0; c < numComponents; ++c) {
            if (z[c] > 0.0 && !(std::abs(std::log(Y[c] / z[c])) < trivialKDistance_)) {
                return false;
            }
        }
        return true;
    }

    static Scalar compositionDistance_(const CompVec& w, const CompVec& z)
    {
        Scalar distance = 0.0;
        for (int c = 0; c < numComponents; ++c) {
            distance += std::abs(w[c] - z[c]);
        }
        return distance;
    }

    // Whether w is vapour-like relative to z, from its enrichment along the
    // Wilson volatility direction D = sum_i (w_i - z_i) ln K_i: the incipient
    // phase of a bubble point has D > 0 and that of a dew point D < 0. No
    // answer when |D| is below directionTolerance_.
    static std::optional<bool> isVapourLike_(const CompVec& w,
                                             const CompVec& z,
                                             const CompVec& wilsonK)
    {
        Scalar direction = 0.0;
        for (int c = 0; c < numComponents; ++c) {
            direction += (w[c] - z[c]) * std::log(wilsonK[c]);
        }
        if (std::abs(direction) < directionTolerance_) {
            return std::nullopt;
        }
        return direction > 0.0;
    }

    // Both molar volumes are finite and clear of the EOS floor, so neither
    // root is pinned to the clamp.
    static bool physicalRoots_(const Scalar vmL, const Scalar vmV)
    {
        return positiveFinite_(vmL) && positiveFinite_(vmV)
            && std::min(vmL, vmV) > 2.0 * CubicEOS<Scalar, FluidSystem>::minMolarVolume;
    }

    // Whether the EOS has two physical roots at one composition, with molar
    // volumes more than rootVolumeTolerance_ apart relative to the larger.
    // At a pure-fluid or azeotropic boundary the phase compositions are
    // equal, and distinct roots are the only sign of a nontrivial solution.
    // Both roots are taken at the same composition so that a small
    // composition difference cannot pass for a second root.
    static bool rootsDistinctAtComposition_(
        const FluidState& fs,
        const CompVec& composition)
    {
        auto rootState = fs;
        for (int c = 0; c < numComponents; ++c) {
            rootState.setMoleFraction(oilPhaseIdx, c, composition[c]);
            rootState.setMoleFraction(gasPhaseIdx, c, composition[c]);
        }

        ParameterCache rootCache(fs.eosRegionIndex());
        rootCache.updatePhase(rootState, oilPhaseIdx);
        rootCache.updatePhase(rootState, gasPhaseIdx);
        const Scalar vmL = rootCache.molarVolume(oilPhaseIdx);
        const Scalar vmV = rootCache.molarVolume(gasPhaseIdx);
        return physicalRoots_(vmL, vmV)
            && std::abs(vmL - vmV) > rootVolumeTolerance_ * std::max(vmL, vmV);
    }

    /*!
     * \brief Evaluate the pressure-independent numerator of the Wilson
     *        equilibrium-ratio estimate.
     *
     * The Wilson correlation is
     * \f[
     *     K_i^W(T,p) = \frac{p_{c,i}}{p}
     *       \exp\!\left[5.373(1+\omega_i)
     *       \left(1-\frac{T_{c,i}}{T}\right)\right]
     *       = \frac{Kp_i(T)}{p}.
     * \f]
     * This function returns \f$Kp_i(T)\f$; callers divide by pressure. Wilson
     * values initialise phase-composition iterations and the pressure scan.
     *
     * \param[in] temp Absolute temperature \f$T\f$.
     * \param[in] eosRegion Reservoir EOS region of the component properties.
     */
    static CompVec wilsonKp_(const Scalar temp, const typename FluidSystem::EosRegion& eosRegion)
    {
        CompVec Kp;
        for (int c = 0; c < numComponents; ++c) {
            Kp[c] = eosRegion.criticalPressure(c) *
                    std::exp(5.373 * (1.0 + eosRegion.acentricFactor(c)) *
                             (1.0 - eosRegion.criticalTemperature(c) / temp));
        }
        return Kp;
    }

    // The Wilson equilibrium ratios K_i^W = Kp_i / p.
    static CompVec wilsonK_(const CompVec& Kp, const Scalar p)
    {
        CompVec K;
        std::ranges::transform(Kp, K.begin(), [p](const Scalar Kpi) { return Kpi / p; });
        return K;
    }

    enum class TrialStatus { Converged, Unconverged, Failed };

    // A tangent-plane trial: its unnormalised amounts Y and their sum S_Y.
    struct StationaryTrial
    {
        TrialStatus status;
        CompVec Y;
        Scalar sum;
    };

    // The residual R(u) of stationaryTrial_() at log trial amounts u.
    class TrialResidual
    {
    public:
        TrialResidual(const FluidState& fs,
                      const CompVec& z,
                      const unsigned knownPhase,
                      const unsigned trialPhase)
            : z_(z)
            , trial_(fs)
            , trialPhase_(trialPhase)
            , cache_(fs.eosRegionIndex())
            , target_(0.0)
        {
            cache_.updatePhase(fs, knownPhase);
            for (int c = 0; c < numComponents; ++c) {
                if (z[c] > 0.0) {
                    target_[c] = std::log(z[c])
                        + std::log(FluidSystem::fugacityCoefficient(fs, cache_, knownPhase, c));
                }
            }
        }

        // False when an amount, their sum or a residual is not finite.
        bool operator()(const Vector& u, Vector& r)
        {
            CompVec amounts{};
            Scalar total = 0.0;
            for (int c = 0; c < numComponents; ++c) {
                amounts[c] = z_[c] > 0.0 ? std::exp(u[c]) : Scalar{0};
                if (z_[c] > 0.0 && !positiveFinite_(amounts[c])) {
                    return false;
                }
                total += amounts[c];
            }
            if (!positiveFinite_(total)) {
                return false;
            }
            for (int c = 0; c < numComponents; ++c) {
                trial_.setMoleFraction(trialPhase_, c, amounts[c] / total);
            }
            const int unchanged = cacheInitialized_
                ? ParameterCache::Temperature | ParameterCache::Pressure : ParameterCache::None;
            cache_.updatePhase(trial_, trialPhase_, unchanged);
            cacheInitialized_ = true;
            for (int c = 0; c < numComponents; ++c) {
                r[c] = z_[c] > 0.0
                    ? u[c] + std::log(FluidSystem::fugacityCoefficient(trial_, cache_, trialPhase_, c))
                        - target_[c]
                    : u[c];
                if (!std::isfinite(r[c])) {
                    return false;
                }
            }
            return true;
        }

    private:
        const CompVec& z_;
        FluidState trial_;
        unsigned trialPhase_;
        ParameterCache cache_;
        // ln z_i + ln phi_i^known(z)
        Vector target_;
        bool cacheInitialized_ = false;
    };

    static StationaryTrial trialAt_(const TrialStatus status, const CompVec& z, const Vector& u)
    {
        StationaryTrial out{status, {}, Scalar{0}};
        for (int c = 0; c < numComponents; ++c) {
            out.Y[c] = z[c] > 0.0 ? std::exp(u[c]) : Scalar{0};
            out.sum += out.Y[c];
        }
        return out;
    }

    /*!
     * \brief Apply bounded dominant-eigenvalue extrapolation to a fixed-point
     *        iterate in logarithmic variables.
     *
     * Let \f$d^n=u^{n+1}-u^n\f$ be the current update and \f$d^{n-1}\f$ the
     * previous one. The dominant contraction factor and the remaining
     * geometric-series correction are estimated as
     * \f[
     *     r = \frac{d^n\mathbin{\cdot}d^{n-1}}
     *              {d^{n-1}\mathbin{\cdot}d^{n-1}},
     *     \qquad
     *     \Delta u_i = \frac{r}{1-r}d_i^n.
     * \f]
     * Only aligned updates (\f$r>0\f$) are accelerated. The estimate is capped
     * at maxAccelerationRatio_ and each correction at \f$\ln 2\f$, so one
     * extrapolation changes an amount by at most a factor of two.
     */
    static void accelerate_(Vector& u, const Vector& d, const Vector& dPrev)
    {
        const Scalar num = d.dot(dPrev);
        const Scalar den = dPrev.dot(dPrev);
        if (!positiveFinite_(den) || !positiveFinite_(num)) {
            return;
        }
        const Scalar ratio = std::min(num / den, maxAccelerationRatio_);
        const Scalar remaining = ratio / (1.0 - ratio);
        for (int c = 0; c < numComponents; ++c) {
            u[c] += limitLogStep_(remaining * d[c]);
        }
    }

    // Successive substitution u <- u - R(u), extrapolated by accelerate_()
    // every accelerationInterval_ passes. If the last pass leaves the region
    // where R is finite, u falls back to the iterate before it.
    static TrialStatus substitute_(TrialResidual& residual, Vector& u, const int passes)
    {
        Vector r;
        Vector dPrev(0.0);
        Vector evaluated = u;
        for (int iter = 0; iter < passes; ++iter) {
            if (!residual(u, r)) {
                return TrialStatus::Failed;
            }
            if (r.infinity_norm() < nonlinearTolerance_) {
                return TrialStatus::Converged;
            }
            evaluated = u;
            Vector d = r;
            d *= -1.0;
            u += d;
            if (iter % accelerationInterval_ == accelerationInterval_ - 1) {
                accelerate_(u, d, dPrev);
            }
            dPrev = d;
        }
        if (!residual(u, r)) {
            u = evaluated;
        }
        return TrialStatus::Unconverged;
    }

    // Forward-difference Jacobian of R at u, where R(u) = r. False when a
    // perturbed residual is not finite.
    static bool jacobian_(TrialResidual& residual, const Vector& u, const Vector& r, Matrix& jac)
    {
        for (int c = 0; c < numComponents; ++c) {
            Vector v = u;
            v[c] += jacobianStep_;
            Vector perturbed;
            if (!residual(v, perturbed)) {
                return false;
            }
            for (int row = 0; row < numComponents; ++row) {
                jac[row][c] = (perturbed[row] - r[row]) / jacobianStep_;
            }
        }
        return true;
    }

    // Move u along the Newton step, capped at two in the log variables and
    // halved until it reduces |R|_inf. False, with u unchanged, when no step
    // does or the Jacobian is singular.
    static bool dampedNewtonStep_(TrialResidual& residual,
                                  const Matrix& jac,
                                  const Vector& r,
                                  Vector& u)
    {
        Vector step;
        try {
            jac.solve(step, r);
        }
        catch (const Dune::FMatrixError&) {
            return false;
        }
        constexpr int maxBacktracks = 10;
        const Scalar norm = r.infinity_norm();
        const Scalar stepNorm = step.infinity_norm();
        Scalar damping = (stepNorm > 0.0) ? std::min(Scalar{1}, Scalar{2} / stepNorm) : Scalar{1};
        for (int backtrack = 0; backtrack < maxBacktracks; ++backtrack) {
            Vector v = u;
            v.axpy(-damping, step);
            Vector next;
            if (residual(v, next) && next.infinity_norm() < norm) {
                u = v;
                return true;
            }
            damping *= 0.5;
        }
        return false;
    }

    // Newton iterations on R(u) = 0. Where no damped step reduces |R|_inf, a
    // substitution step limited to ln 2 per component is taken instead.
    // Returns whether u converged; stops at a non-finite residual or Jacobian.
    static bool newton_(TrialResidual& residual, Vector& u)
    {
        constexpr int maxNewtonIterations = 100;
        Vector r;
        for (int iter = 0; iter < maxNewtonIterations; ++iter) {
            if (!residual(u, r)) {
                return false;
            }
            if (r.infinity_norm() < nonlinearTolerance_) {
                return true;
            }
            Matrix jac(0.0);
            if (!jacobian_(residual, u, r, jac)) {
                return false;
            }
            if (!dampedNewtonStep_(residual, jac, r, u)) {
                for (int c = 0; c < numComponents; ++c) {
                    u[c] -= limitLogStep_(r[c]);
                }
            }
        }
        return false;
    }

    /*!
     * \brief Converge one tangent-plane stationary trial at fixed temperature
     *        and pressure.
     *
     * The unknowns are logarithmic trial amounts \f$u_i=\ln Y_i\f$, which keep
     * all present components positive. With \f$S_Y=\sum_j\exp(u_j)\f$ and
     * \f$w_i=\exp(u_i)/S_Y\f$, the nonlinear residual is
     * \f[
     *     R_i(u) = u_i + \ln\phi_i^{trial}(T,p,w)
     *              - \ln z_i - \ln\phi_i^{known}(T,p,z).
     * \f]
     * Thus \f$R_i=0\f$ is the stationary equation
     * \f$Y_i=z_i\phi_i^{known}(z)/\phi_i^{trial}(w)\f$. An incipient phase
     * takes the other EOS root than the known phase; a stability trial takes
     * the same one.
     *
     * Successive substitution \f$u\leftarrow u-R\f$ runs first and is
     * extrapolated every accelerationInterval_ passes. If it has not
     * converged after \p substitutions passes, damped Newton steps with a
     * finite-difference Jacobian in \f$u\f$ finish the trial. A Newton step
     * is accepted only when it reduces \f$\lVert R\rVert_\infty\f$; otherwise
     * a substitution step limited to \f$\ln 2\f$ per component is taken.
     *
     * \param[in] fs State at the trial temperature and pressure with the known
     *               phase at \p z.
     * \param[in] z Composition of the known phase.
     * \param[in] knownPhase EOS root used to evaluate \f$\phi_i(T,p,z)\f$.
     * \param[in] trialPhase EOS root used to evaluate \f$\phi_i(T,p,w)\f$.
     * \param[in] start Initial trial amounts, positive for every present
     *                  component.
     * \param[in] substitutions Substitution passes before Newton steps.
     * \return Failed if substitution reaches a non-finite value; otherwise the
     *         last iterate, Converged once
     *         \f$\lVert R\rVert_\infty<\f$ nonlinearTolerance_. An unconverged
     *         trial returns where substitution stopped.
     */
    static StationaryTrial stationaryTrial_(const FluidState& fs,
                                            const CompVec& z,
                                            const unsigned knownPhase,
                                            const unsigned trialPhase,
                                            const CompVec& start,
                                            const int substitutions)
    {
        const StationaryTrial failed{TrialStatus::Failed, start, Scalar{0}};
        TrialResidual residual(fs, z, knownPhase, trialPhase);
        Vector u(0.0);
        for (int c = 0; c < numComponents; ++c) {
            if (z[c] > 0.0) {
                if (!positiveFinite_(start[c])) {
                    return failed;
                }
                u[c] = std::log(start[c]);
            }
        }

        switch (substitute_(residual, u, substitutions)) {
        case TrialStatus::Failed:
            return failed;
        case TrialStatus::Converged:
            return trialAt_(TrialStatus::Converged, z, u);
        case TrialStatus::Unconverged:
            break;
        }
        const Vector substituted = u;
        return newton_(residual, u) ? trialAt_(TrialStatus::Converged, z, u)
                                    : trialAt_(TrialStatus::Unconverged, z, substituted);
    }

    /*!
     * \brief Test a candidate known phase in the omitted tangent-plane trial
     *        direction.
     *
     * A Wilson-initialised trial on the same EOS root as the known phase
     * covers the direction the saturation iteration leaves out: a liquid is
     * tested against a heavier liquid, a vapour against a lighter vapour. At
     * a stationary point with \f$w_i=Y_i/\sum_jY_j\f$, the tangent-plane
     * distance is
     * \f[
     *     \operatorname{TPD}(w)
     *       = \sum_iw_i\ln\!\frac{w_i\phi_i(T,p,w)}{z_i\phi_i(T,p,z)}
     *       = -\ln\sum_iY_i,
     * \f]
     * so \f$\sum_iY_i>1\f$ proves that \f$z\f$ is unstable. A sum at or below
     * one passes this trial within tolerance. A trial that does not converge
     * gives Stability::Indeterminate rather than a stability claim.
     *
     * \param[in] fs Fluid state containing \f$T\f$, \f$p\f$, \f$z\f$, and the EOS region.
     * \param[in] z Composition of the phase being tested.
     * \param[in] knownPhaseIdx EOS phase/root used by the known phase and trial.
     * \param[in] wilsonK Wilson equilibrium-ratio estimate at the trial pressure.
     * \param[in] knownIsLiquid Selects the heavy or light Wilson trial direction.
     */
    static Stability knownPhaseStability_(const FluidState& fs,
                                          const CompVec& z,
                                          const unsigned knownPhaseIdx,
                                          const CompVec& wilsonK,
                                          const bool knownIsLiquid)
    {
        const auto trial = stationaryTrial_(fs, z, knownPhaseIdx, knownPhaseIdx,
                                            trialAmounts_(wilsonK, z, !knownIsLiquid),
                                            maxSubstitutions_);
        if (trial.status != TrialStatus::Converged) {
            return Stability::Indeterminate;
        }
        return trial.sum > 1.0 + stabilityTolerance_ ? Stability::Unstable : Stability::Stable;
    }

    // The fixed inputs of an envelope trace: the feed state with both phases
    // at z, z itself, and the Wilson numerators Kp_i(T).
    struct EnvelopeTrace
    {
        FluidState feed;
        CompVec z;
        CompVec Kp;
    };

    // A converged point of the trace: q = ln p, the residual F there, and
    // the trial amounts Y of the largest residual, with sum_i Y_i = exp(F).
    struct TracePoint
    {
        Scalar lnp;
        Scalar f;
        CompVec Y;
    };

    // A certified boundary of the traced envelope, and its kind.
    struct EnvelopeBoundary
    {
        SaturationPoint point;
        bool bubble;
    };

    // The phase whose EOS root has the lower molar Gibbs energy for z, from
    // the sign of sum_i z_i ln(phi_i^L / phi_i^V).
    static std::optional<unsigned> lowerGibbsPhase_(const FluidState& fs, const CompVec& z)
    {
        ParameterCache cache(fs.eosRegionIndex());
        cache.updatePhase(fs, oilPhaseIdx);
        cache.updatePhase(fs, gasPhaseIdx);
        Scalar gibbsDifference = 0.0;
        for (int c = 0; c < numComponents; ++c) {
            if (z[c] > 0.0) {
                gibbsDifference += z[c] * std::log(
                    FluidSystem::fugacityCoefficient(fs, cache, oilPhaseIdx, c)
                    / FluidSystem::fugacityCoefficient(fs, cache, gasPhaseIdx, c));
            }
        }
        if (!std::isfinite(gibbsDifference)) {
            return std::nullopt;
        }
        return gibbsDifference < 0.0 ? oilPhaseIdx : gasPhaseIdx;
    }

    /*!
     * \brief Evaluate the residual of the envelope trace at \f$q=\ln p\f$.
     *
     * The feed takes the EOS root of lower Gibbs energy. Both liquid-like and
     * vapour-like stationary trials are solved from the continued amounts
     * \p Y and from fresh Wilson estimates. Among nontrivial trials, the
     * residual is the largest converged value
     * \f[
     *     F(q)=\max_k\ln\!\left(\sum_iY_i^{(k)}(q)\right).
     * \f]
     * A positive value proves that the pressure lies inside the two-phase
     * interval. A residual \f$F\leq0\f$ is only returned when both trial
     * phases converged from at least one start.
     */
    static std::optional<TracePoint> envelopeResidual_(const EnvelopeTrace& trace,
                                                       const Scalar lnp,
                                                       const CompVec& Y)
    {
        const auto& z = trace.z;
        const Scalar p = std::exp(lnp);
        if (!positiveFinite_(p)) {
            return std::nullopt;
        }
        auto fs = trace.feed;
        setPressure_(fs, p);
        const auto knownPhase = lowerGibbsPhase_(fs, z);
        if (!knownPhase) {
            return std::nullopt;
        }
        // Neighbouring pressures supply close starting amounts, so Newton
        // steps take over early.
        constexpr int traceSubstitutions = 8;
        Scalar best = -std::numeric_limits<Scalar>::infinity();
        CompVec bestY{};
        bool complete = true;
        for (const unsigned trialPhase : {oilPhaseIdx, gasPhaseIdx}) {
            bool converged = false;
            for (const bool wilsonStart : {false, true}) {
                CompVec candidate = Y;
                if (wilsonStart) {
                    candidate = trialAmounts_(wilsonK_(trace.Kp, p), z, trialPhase == gasPhaseIdx);
                }
                const auto trial = stationaryTrial_(fs, z, *knownPhase, trialPhase, candidate,
                                                    traceSubstitutions);
                if (trial.status != TrialStatus::Converged) {
                    continue;
                }
                converged = true;
                // The trivial zero is not a sign for root bracketing.
                if (compositionDistance_(normalized_(trial.Y), z) > distinctCompositionDistance_
                    && std::log(trial.sum) > best) {
                    best = std::log(trial.sum);
                    bestY = trial.Y;
                }
            }
            complete = complete && converged;
        }
        if (!std::isfinite(best) || (best <= 0.0 && !complete)) {
            return std::nullopt;
        }
        return TracePoint{lnp, best, bestY};
    }

    /*!
     * \brief Certify the end of an envelope trace as a boundary of z.
     *
     * A vapour-like incipient phase (isVapourLike_()) makes the end a bubble
     * point, a liquid-like one a dew point. Fugacity equality on the liquid
     * and vapour roots this implies, physical EOS roots, and known-phase
     * stability are checked before returning the boundary. The roots are not
     * required to be distinct: they coincide at a critical endpoint, which is
     * one of the boundaries the trace exists to reach.
     */
    static std::optional<EnvelopeBoundary> certifyEnvelopeBoundary_(const EnvelopeTrace& trace,
                                                                    const TracePoint& end)
    {
        const auto& z = trace.z;
        const Scalar p = std::exp(end.lnp);
        const CompVec K = wilsonK_(trace.Kp, p);
        CompVec w = end.Y;
        for (int c = 0; c < numComponents; ++c) {
            w[c] /= std::exp(end.f);
        }
        const auto vapourLike = isVapourLike_(w, z, K);
        if (!vapourLike) {
            return std::nullopt;
        }
        const bool bubble = *vapourLike;
        const unsigned knownPhase = bubble ? oilPhaseIdx : gasPhaseIdx;
        const unsigned trialPhase = bubble ? gasPhaseIdx : oilPhaseIdx;
        auto fs = trace.feed;
        setPressure_(fs, p);
        for (int c = 0; c < numComponents; ++c) {
            fs.setMoleFraction(knownPhase, c, z[c]);
            fs.setMoleFraction(trialPhase, c, w[c]);
        }
        ParameterCache cache(fs.eosRegionIndex());
        cache.updatePhase(fs, oilPhaseIdx);
        cache.updatePhase(fs, gasPhaseIdx);
        if (!physicalRoots_(cache.molarVolume(oilPhaseIdx), cache.molarVolume(gasPhaseIdx))) {
            return std::nullopt;
        }
        for (int c = 0; c < numComponents; ++c) {
            if (z[c] > 0.0) {
                const Scalar a = z[c] * FluidSystem::fugacityCoefficient(fs, cache, knownPhase, c);
                const Scalar b = w[c] * FluidSystem::fugacityCoefficient(fs, cache, trialPhase, c);
                if (!positiveFinite_(a) || !positiveFinite_(b)
                    || std::abs(std::log(a / b)) > stabilityTolerance_) {
                    return std::nullopt;
                }
            }
        }
        if (knownPhaseStability_(fs, z, knownPhase, K, bubble) != Stability::Stable) {
            return std::nullopt;
        }
        return EnvelopeBoundary{SaturationPoint{p, w}, bubble};
    }

    // A fixed-pressure trial can fail over a finite interval even though the
    // stationary branch converges on both sides. Probe up to 2 in ln(p) past
    // the last inside point and return the first converged residual.
    static std::optional<TracePoint> probePastGap_(const EnvelopeTrace& trace,
                                                   const TracePoint& inside,
                                                   const Scalar dir)
    {
        constexpr Scalar gapProbeSpacing = 0.1;
        constexpr int maxGapProbes = 20;
        for (int probe = 1; probe <= maxGapProbes; ++probe) {
            if (auto point = envelopeResidual_(trace, inside.lnp + dir * gapProbeSpacing * probe,
                                               inside.Y)) {
                return point;
            }
        }
        return std::nullopt;
    }

    // The residual at the given fraction of a bracket, started from trial
    // amounts interpolated in log space, which keeps them positive.
    static std::optional<TracePoint> bracketResidual_(const EnvelopeTrace& trace,
                                                      const TracePoint& inside,
                                                      const TracePoint& outside,
                                                      const Scalar fraction)
    {
        CompVec Y{};
        for (int c = 0; c < numComponents; ++c) {
            if (trace.z[c] > 0.0) {
                Y[c] = std::exp((1.0 - fraction) * std::log(inside.Y[c])
                               + fraction * std::log(outside.Y[c]));
            }
        }
        return envelopeResidual_(trace, inside.lnp + fraction * (outside.lnp - inside.lnp), Y);
    }

    /*!
     * \brief Contract a bracket of the trace residual onto \f$F=0\f$.
     *
     * A safeguarded secant step keeps every trial between 10 and 90 % of the
     * bracket, so even a flat residual contracts it. If the trial there
     * fails, dyadic points down to 1/16 of the bracket are tried before
     * giving up.
     *
     * \return the first point within the pressure and residual tolerances.
     */
    static std::optional<TracePoint> refineBracket_(const EnvelopeTrace& trace,
                                                    TracePoint inside,
                                                    TracePoint outside)
    {
        constexpr Scalar minSecantFraction = 0.1;
        constexpr Scalar maxSecantFraction = 0.9;
        constexpr int maxAlternateLevels = 4;
        constexpr int maxBoundarySteps = 80;
        for (int iter = 0; iter < maxBoundarySteps; ++iter) {
            const Scalar secant = std::clamp(inside.f / (inside.f - outside.f),
                                             minSecantFraction, maxSecantFraction);
            auto mid = bracketResidual_(trace, inside, outside, secant);
            for (int level = 1; !mid && level <= maxAlternateLevels; ++level) {
                for (int numerator = 1; !mid && numerator < (1 << level); numerator += 2) {
                    mid = bracketResidual_(trace, inside, outside,
                                           std::ldexp(static_cast<Scalar>(numerator), -level));
                }
            }
            if (!mid) {
                return std::nullopt;
            }
            if (std::abs(outside.lnp - inside.lnp) < boundaryPressureTolerance_
                && std::abs(mid->f) < boundaryResidualTolerance_) {
                return mid;
            }
            if (mid->f > 0.0) {
                inside = *mid;
            }
            else {
                outside = *mid;
            }
        }
        return std::nullopt;
    }

    // All trace steps are in ln(p). A small initial offset helps the first
    // trial remain inside the envelope, and limiting the stride reduces the
    // chance of skipping a narrow boundary as the step doubles.
    static constexpr Scalar initialWalkStep_ = 0.01;
    static constexpr Scalar maxWalkStride_ = 0.1;

    // The first point inside the envelope, step away from the seed in
    // direction dir. The step is halved until a trial lands inside.
    static std::optional<TracePoint> enterEnvelope_(const EnvelopeTrace& trace,
                                                    const SaturationPoint& seed,
                                                    const Scalar dir,
                                                    Scalar& step)
    {
        constexpr int maxSeedRefinements = 20;
        const Scalar lnpSeed = std::log(seed.pressure);
        for (int refine = 0; refine < maxSeedRefinements; ++refine) {
            auto entry = envelopeResidual_(trace, lnpSeed + dir * step, seed.incipient);
            if (entry && entry->f > boundaryResidualTolerance_) {
                return entry;
            }
            step *= 0.5;
        }
        return std::nullopt;
    }

    // Walk from inside in direction dir, doubling the step up to
    // maxWalkStride_ after each inside point and halving it after a failed
    // trial, and return the first point outside. Returns nothing when the
    // step falls below boundaryPressureTolerance_, with the walk stalled at
    // inside, or when budget runs out.
    static std::optional<TracePoint> walk_(const EnvelopeTrace& trace,
                                           const Scalar dir,
                                           int& budget,
                                           TracePoint& inside,
                                           Scalar& step)
    {
        while (budget > 0) {
            --budget;
            const auto next = envelopeResidual_(trace, inside.lnp + dir * step, inside.Y);
            if (!next) {
                step *= 0.5;
                if (step < boundaryPressureTolerance_) {
                    return std::nullopt;
                }
                continue;
            }
            if (next->f <= 0.0) {
                return next;
            }
            inside = *next;
            step = std::min(maxWalkStride_, Scalar{2} * step);
        }
        return std::nullopt;
    }

    /*!
     * \brief Follow a connected two-phase interval from one known boundary to
     *        the other.
     *
     * Starting a small distance inside the seed boundary, the trace walks in
     * \f$q=\ln p\f$, carries the trial amounts between pressures, and grows
     * the step until envelopeResidual_() brackets the other boundary with
     * \f$F\leq0\f$. refineBracket_() then solves \f$F=0\f$. If the walk
     * stalls, probePastGap_() looks for the next evaluable point while
     * keeping the last inside point.
     *
     * A nontrivial branch need not change sign before it ends. Where the
     * interval closes at a critical point the incipient phase merges with the
     * known one and the trial ceases to exist, so no step ever lands outside.
     * The walk then contracts onto the boundary instead of bracketing it, and
     * a residual already within tolerance is certified where it stands.
     *
     * From a lower dew seed the trace walks upward: an upper dew point is
     * returned, whereas a bubble boundary confirms that the seed was the only
     * dew point. From a bubble seed it walks downward and accepts only a dew
     * boundary.
     *
     * \param[in] z Composition whose saturation pressure is sought.
     * \param[in] temp Absolute temperature.
     * \param[in] eosRegionIdx Reservoir EOS region of the equation of state.
     * \param[in] seed The known boundary and its equilibrium composition.
     * \param[in] fromBubble Whether the seed is a bubble rather than dew point.
     * \return the dew point with its incipient liquid, if continuation found
     *         and certified one.
     */
    static std::optional<SaturationPoint> traceEnvelope_(const CompVec& z,
                                                         const Scalar temp,
                                                         const unsigned eosRegionIdx,
                                                         const SaturationPoint& seed,
                                                         const bool fromBubble)
    {
        const EnvelopeTrace trace{feedState_(z, temp, eosRegionIdx), z,
                                  wilsonKp_(temp, FluidSystem::eosRegion(eosRegionIdx))};
        // The dew point to report when the trace ends at a certified boundary.
        const auto dewPointAt = [&trace, &seed, fromBubble](const TracePoint& end)
            -> std::optional<SaturationPoint> {
            const auto boundary = certifyEnvelopeBoundary_(trace, end);
            if (!boundary || (boundary->bubble && fromBubble)) {
                return std::nullopt;
            }
            return boundary->bubble ? seed : boundary->point;
        };

        const Scalar dir = fromBubble ? Scalar{-1} : Scalar{1};
        Scalar step = initialWalkStep_;
        const auto entry = enterEnvelope_(trace, seed, dir, step);
        if (!entry) {
            return std::nullopt;
        }

        // With the 0.1 maximum step, 400 steps can span 40 units in ln(p),
        // including a high-pressure seed and a sub-bar dew point.
        int budget = 400;
        TracePoint inside = *entry;
        auto outside = walk_(trace, dir, budget, inside, step);
        while (!outside && step < boundaryPressureTolerance_) {
            if (std::abs(inside.f) < boundaryResidualTolerance_) {
                if (auto point = dewPointAt(inside)) {
                    return point;
                }
            }
            const auto next = probePastGap_(trace, inside, dir);
            if (!next) {
                return std::nullopt;
            }
            if (next->f <= 0.0) {
                outside = next;
            }
            else {
                inside = *next;
                step = initialWalkStep_;
                outside = walk_(trace, dir, budget, inside, step);
            }
        }
        if (!outside) {
            return std::nullopt;
        }
        const auto end = refineBracket_(trace, inside, *outside);
        return end ? dewPointAt(*end) : std::nullopt;
    }

    /*!
     * \brief The pressure iteration of a branch search, in \f$q=\ln p\f$.
     *
     * It keeps the latest trials on either side of the boundary, where
     * \f$F=\ln S\f$ is positive inside the two-phase region. A trivial or
     * rejected trial is outside without a usable \f$F\f$. Within a bracket
     * whose ends both carry \f$F\f$ the next pressure follows the Illinois
     * regula-falsi formula
     * \f[
     *     q_{n+1}=q_{out}-F_{out}
     *       \frac{q_{in}-q_{out}}{F_{in}-F_{out}}.
     * \f]
     * Before that it uses a secant through the previous trial while the slope
     * has the sign the branch implies, and otherwise the fixed-point step
     * \f$q_{n+1}=q_n\mathbin{\pm}F_n\f$. Steps are capped at a factor of two in
     * pressure and kept inside the bracket.
     */
    class PressureSearch
    {
    public:
        explicit PressureSearch(const bool fromAbove)
            : fromAbove_(fromAbove)
        {}

        void markInside(const Scalar p, const Scalar f)
        {
            // Illinois: replacing the same end twice in a row halves the
            // value kept at the other end, so regula falsi cannot stall
            // against it.
            if (haveIn_ && lastSide_ > 0 && haveFOut_) {
                fOut_ *= 0.5;
            }
            pIn_ = p;
            fIn_ = f;
            haveIn_ = true;
            lastSide_ = 1;
        }

        void markOutside(const Scalar p, const Scalar f)
        {
            if (haveOut_ && haveFOut_ && lastSide_ < 0 && haveIn_) {
                fIn_ *= 0.5;
            }
            pOut_ = p;
            fOut_ = f;
            haveOut_ = true;
            haveFOut_ = true;
            lastSide_ = -1;
        }

        // A trivial or rejected trial moves the outside end without a residual.
        void markOutside(const Scalar p)
        {
            pOut_ = p;
            haveOut_ = true;
            haveFOut_ = false;
            lastSide_ = 0;
        }

        // After a trial that marked p outside without a residual: bisect the
        // bracket if there is one, otherwise continue the scan.
        Scalar bisectOrScan(const Scalar p) const
        {
            return haveIn_ ? std::sqrt(pOut_ * pIn_)
                           : p * (fromAbove_ ? scanStep_ : Scalar{1} / scanStep_);
        }

        // The fixed-point step p S towards the root that K ~ 1/p implies.
        Scalar fixedPointStep(const Scalar p, const Scalar f) const
        {
            const Scalar lnp = std::log(p);
            return limited_(p, lnp, lnp + (fromAbove_ ? f : -f));
        }

        // The next pressure after a classified trial (p, f).
        Scalar next(const Scalar p, const Scalar f)
        {
            const Scalar lnp = std::log(p);
            Scalar lnpNext{};
            if (!regulaFalsi_(lnpNext) && !secant_(lnp, f, lnpNext)) {
                lnpNext = lnp + (fromAbove_ ? f : -f);
            }
            lnpPrev_ = lnp;
            fPrev_ = f;
            havePrev_ = true;
            return limited_(p, lnp, lnpNext);
        }

    private:
        // This scan step can skip a narrow envelope; dewPressure() tries
        // continuation from another boundary if the scan fails.
        static constexpr Scalar scanStep_ = 0.9;

        bool regulaFalsi_(Scalar& lnpNext) const
        {
            if (!haveIn_ || !haveOut_ || !haveFOut_ || fIn_ == fOut_) {
                return false;
            }
            const Scalar lnpIn = std::log(pIn_);
            const Scalar lnpOut = std::log(pOut_);
            lnpNext = lnpOut - fOut_ * (lnpIn - lnpOut) / (fIn_ - fOut_);
            return true;
        }

        // S grows towards the root: as pressure falls from above, or rises
        // from below. Only a slope of that sign gives a secant step.
        bool secant_(const Scalar lnp, const Scalar f, Scalar& lnpNext) const
        {
            if (!havePrev_ || lnp == lnpPrev_) {
                return false;
            }
            const Scalar slope = (f - fPrev_) / (lnp - lnpPrev_);
            const bool slopeOk = fromAbove_ ? (slope < -nonlinearTolerance_)
                                            : (slope > nonlinearTolerance_);
            if (slopeOk) {
                lnpNext = lnp - f / slope;
            }
            return slopeOk;
        }

        // Limit the step from lnp to a factor of two, then move a proposal
        // outside the bracket back inside it without changing either end.
        Scalar limited_(const Scalar p, const Scalar lnp, const Scalar lnpNext) const
        {
            Scalar pNext = std::exp(lnp + limitLogStep_(lnpNext - lnp));
            if (haveIn_ && haveOut_) {
                const Scalar lo = std::min(pIn_, pOut_);
                const Scalar hi = std::max(pIn_, pOut_);
                if (!(pNext > lo && pNext < hi)) {
                    pNext = std::sqrt(lo * hi);
                }
            }
            else if (haveOut_ && ((fromAbove_ && pNext >= pOut_) ||
                                  (!fromAbove_ && pNext <= pOut_)))
            {
                pNext = std::sqrt(p * pOut_);
            }
            return pNext;
        }

        bool fromAbove_;
        // The latest inside trial, where F > 0.
        bool haveIn_ = false;
        Scalar pIn_{};
        Scalar fIn_{};
        // The latest outside trial. It carries F only after a nontrivial
        // converged trial.
        bool haveOut_ = false;
        bool haveFOut_ = false;
        Scalar pOut_{};
        Scalar fOut_{};
        // The end the latest valued trial replaced: 1 inside, -1 outside.
        int lastSide_ = 0;
        // The previous classified trial, for the secant step.
        bool havePrev_ = false;
        Scalar lnpPrev_{};
        Scalar fPrev_{};
    };

    /*!
     * \brief The pressure at which Wilson's \f$K_i^W=Kp_i/p\f$ has a
     *        saturation sum of one:
     * \f[
     *     p_0^b=\sum_i z_iKp_i,
     *     \qquad
     *     p_0^d=\left(\sum_i\frac{z_i}{Kp_i}\right)^{-1}.
     * \f]
     */
    static Scalar wilsonPressure_(const CompVec& z, const CompVec& Kp, const bool dew)
    {
        Scalar p = 0.0;
        if (dew) {
            for (int c = 0; c < numComponents; ++c) {
                p += z[c] / Kp[c];
            }
            return 1.0 / p;
        }
        for (int c = 0; c < numComponents; ++c) {
            p += z[c] * Kp[c];
        }
        return p;
    }

    /*!
     * \brief Whether a converged \f$S=1\f$ state of a branch search is a root
     *        of the searched branch.
     *
     * Fugacity equality also admits stationary points inside the two-phase
     * region, including nearly identical compositions on different EOS roots,
     * and a direct dew iteration can converge to the bubble boundary of z
     * (and vice versa). The incipient composition \p w therefore qualifies
     * only when it differs from z or the EOS roots are distinct, and when it
     * lies on the searched branch's side of the Wilson volatility direction.
     * Without a decisive direction only distinct roots, a pure-fluid or
     * azeotropic boundary, qualify. The caller still checks that the known
     * phase is stable.
     */
    static bool isBranchRoot_(const CompVec& z,
                              const CompVec& w,
                              const CompVec& wilsonK,
                              const bool bubble,
                              const bool rootsDistinct)
    {
        const auto vapourLike = isVapourLike_(w, z, wilsonK);
        const bool branchMatches = vapourLike ? *vapourLike == bubble : rootsDistinct;
        const bool distinct = compositionDistance_(w, z) > distinctCompositionDistance_
            || rootsDistinct;
        return distinct && branchMatches;
    }

    /*!
     * \brief Search one bubble- or dew-pressure branch.
     *
     * Bubble and upper-dew searches move down from wilsonPressure_()'s
     * bubble estimate; the lower-dew search moves upward from its dew
     * estimate.
     *
     * At each pressure stationaryTrial_() solves fugacity equality for the
     * incipient amounts \f$Y_i\f$, \f$K_iz_i\f$ or \f$z_i/K_i\f$. Once it
     * converges, \f$F=\ln\sum_iY_i\f$ classifies the pressure and drives the
     * PressureSearch: \f$F>0\f$ is inside the two-phase region, \f$F<0\f$ and
     * a trivial trial outside. A state with \f$F=0\f$ is returned once
     * isBranchRoot_() and knownPhaseStability_() accept it.
     *
     * A finite scan can miss a narrow phase interval, so exhausting the search
     * returns no point and never claims that the branch has no root.
     *
     * \param[in] z Known liquid composition for bubble mode, or known vapour
     *              composition for either dew mode.
     * \param[in] temp Absolute temperature.
     * \param[in] eosRegionIdx Reservoir EOS region of the equation of state.
     * \param[in] mode Branch and scan direction.
     * \return the certified boundary with the equilibrium composition of its
     *         incipient phase, if the search found one.
     */
    static std::optional<SaturationPoint> solve_(const CompVec& z,
                                                 const Scalar temp,
                                                 const unsigned eosRegionIdx,
                                                 const Mode mode)
    {
        if (!positiveFinite_(temp)) {
            return std::nullopt;
        }
        const CompVec wilsonKp = wilsonKp_(temp, FluidSystem::eosRegion(eosRegionIdx));
        const bool bubble = (mode == Mode::Bubble);
        const bool fromAbove = (mode != Mode::DewLower);

        Scalar p = wilsonPressure_(z, wilsonKp, mode == Mode::DewLower);
        const auto knownPhaseIdx = bubble ? oilPhaseIdx : gasPhaseIdx;
        const auto incipientPhaseIdx = bubble ? gasPhaseIdx : oilPhaseIdx;
        // The incipient amounts carry over to the next pressure.
        CompVec Y = trialAmounts_(wilsonK_(wilsonKp, p), z, bubble);
        auto fs = feedState_(z, temp, eosRegionIdx);
        PressureSearch search(fromAbove);
        // A trivial trial and a rejected root are outside without a residual.
        const auto rejectPressure = [&] {
            search.markOutside(p);
            p = search.bisectOrScan(p);
            Y = trialAmounts_(wilsonK_(wilsonKp, p), z, bubble);
        };
        constexpr int maxPressureIterations = 200;
        for (int outer = 0; outer < maxPressureIterations; ++outer) {
            if (!positiveFinite_(p)) {
                return std::nullopt;
            }
            setPressure_(fs, p);
            const auto trial = stationaryTrial_(fs, z, knownPhaseIdx, incipientPhaseIdx, Y,
                                                maxSubstitutions_);
            if (trial.status == TrialStatus::Failed) {
                return std::nullopt;
            }
            Y = trial.Y;
            const bool converged = trial.status == TrialStatus::Converged;
            const bool rootsDistinct = converged && rootsDistinctAtComposition_(fs, z);

            if (converged && isTrivial_(Y, z) && !rootsDistinct) {
                rejectPressure();
                continue;
            }

            const Scalar sum = trial.sum;
            if (!positiveFinite_(sum)) {
                return std::nullopt;
            }
            // S = 1 marks a saturation point only at fugacity equality.
            if (converged && std::abs(sum - 1.0) < boundaryResidualTolerance_) {
                CompVec incipient;
                for (int c = 0; c < numComponents; ++c) {
                    incipient[c] = Y[c] / sum;
                }
                const CompVec wilsonK = wilsonK_(wilsonKp, p);
                if (isBranchRoot_(z, incipient, wilsonK, bubble, rootsDistinct)) {
                    switch (knownPhaseStability_(fs, z, knownPhaseIdx, wilsonK, bubble)) {
                    case Stability::Stable:
                        return SaturationPoint{p, incipient};
                    case Stability::Indeterminate:
                        return std::nullopt;
                    case Stability::Unstable:
                        break;
                    }
                }
                rejectPressure();
                continue;
            }

            const Scalar f = std::log(sum);
            if (!converged) {
                // An unconverged trial steers the next pressure but leaves the
                // bracket alone.
                p = search.fixedPointStep(p, f);
                continue;
            }
            if (f > 0) {
                search.markInside(p, f);
            }
            else {
                search.markOutside(p, f);
            }
            p = search.next(p, f);
        }
        return std::nullopt;
    }
};

} // namespace Opm

#endif // OPM_SATURATION_PRESSURE_HPP
