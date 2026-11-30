/*
 * Copyright (c) 2019 - 2026 Geode-solutions
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 *
 */
#pragma once

#include <vector>

#include <absl/types/span.h>

#include <geode/stochastic/common.hpp>

/*!
 * ABC shadow: approximate Bayesian computation of the parameters theta of a
 * Gibbs model U(x) = -sum_i theta_i s_i(x), from statistics t_obs observed on
 * a pattern (Stoica et al., 2017).
 *
 * The outer chain simulates a pattern y at the current theta, computes its
 * statistics t_y, and moves theta by a shadow chain: a Metropolis chain on
 * theta whose acceptance ratio
 *     f( x_obs | theta' ) f( y | theta ) / ( f( x_obs | theta ) f( y | theta' )
 * ) = exp( < theta' - theta, t_obs - t_y > ) needs no normalizing constant. The
 * shadow chain only approximates the ideal chain: see calibrate_deltas for the
 * choice of its step.
 */

namespace geode
{
    class RandomEngine;
} // namespace geode

namespace geode
{
    /// How the shadow chain perturbs theta at each proposal.
    enum struct ShadowProposal
    {
        /// one coordinate drawn uniformly, the others unchanged
        one_coordinate,
        /// all the coordinates at once
        all_coordinates
    };

    /// Uniform prior box and step of one parameter of the shadow chain.
    struct ShadowParameter
    {
        /// lower bound of the box, included (may be -infinity)
        double theta_min;
        /// upper bound of the box, included (may be +infinity)
        double theta_max;
        /// width of the uniform step: theta_i + delta * ( U - 1/2 )
        double delta;
    };

    /// Counts of a shadow chain, per coordinate.
    struct ShadowStepResult
    {
        /// proposals that moved this coordinate
        std::vector< index_t > nb_proposals;
        /// accepted among them
        std::vector< index_t > nb_accepted;
    };

    /*!
     * Runs the shadow chain: nb_proposals Metropolis proposals on thetas
     * (updated in place), whether accepted or not.
     * A proposal theta' = theta + delta * ( U - 1/2 ), on one coordinate or on
     * all of them (see ShadowProposal), is refused outside the box (uniform
     * prior, bounds included), and otherwise accepted if
     *     log U < < theta' - theta, statistic_differences >
     * computed in log, never as a product of exponentials.
     * @param[in,out] thetas the parameters, inside their boxes
     * @param[in] statistic_differences t_obs - t_y, one per parameter
     * @param[in] parameters box and step of each parameter
     * @param[in] proposal one or all coordinates per proposal
     * @param[in] nb_proposals number of proposals, not of acceptances
     * @param[in] engine the only source of randomness: a chain is replayed
     * with the same seed
     * @return the proposals and acceptances of each coordinate (in
     * all_coordinates mode, each proposal counts for every coordinate)
     * @exception OpenGeodeException (data) if the sizes differ
     */
    [[nodiscard]] ShadowStepResult opengeode_stochastic_stochastic_api
        shadow_step( absl::Span< double > thetas,
            absl::Span< const double > statistic_differences,
            absl::Span< const ShadowParameter > parameters,
            ShadowProposal proposal,
            index_t nb_proposals,
            RandomEngine& engine );
    /// Steps of the shadow chain calibrated by calibrate_deltas.
    struct DeltaCalibrationResult
    {
        /// one step per parameter
        std::vector< double > deltas;
        /// step_scale divided by the Gershgorin bound of the correlations
        double effective_step_scale{ 0 };
    };

    /*!
     * Steps of the shadow chain from the covariance of the statistics.
     *
     * t_y is frozen during the shadow chain: over m proposals of step delta
     * on a coordinate, theta drifts on average by ( h / 2 ) ( t_obs - t_y )
     * with h = m delta^2 / 12, plus a noise of variance h. As
     * t_obs - t_y ~ -P ( theta - theta* ), P ~ Cov( t ) the Fisher information,
     * the outer chain is an unadjusted Langevin chain: stable only if h.P < 4,
     * and close to the posterior for h.P ~ 0.1 - 0.2 (variance inflated by
     * ( 1 + hP / 4 ) / ( 1 - hP / 4 ), to first order only: 1.57 measured
     * against 1.73 predicted at h.P = 2). This holds if delta |t_obs - t_y| is
     * small (shadow acceptance close to 1, not a Metropolis target such as
     * 0.3) and if the outer simulations decorrelate t_y.
     *
     * delta_i = sqrt( 12 s_eff / ( m_i Cov_ii ) ), with m_i = m / K (as a
     * double) in one_coordinate mode, m in all_coordinates mode, and
     * s_eff = step_scale / max_i sum_j |Corr_ij|, a Gershgorin bound on the
     * largest eigenvalue of the correlation matrix (1 without correlation,
     * 1 + |rho| for two statistics): the most informative direction keeps
     * h.P <= step_scale. The least informative one mixes slowly when the
     * statistics are strongly correlated.
     * @param[in] covariance Cov( t ), K x K, row-major (Cov( t_i, t_j ) at
     * i * K + j)
     * @param[in] shadow_steps m, the number of proposals of a shadow chain
     * @param[in] proposal one or all coordinates per proposal
     * @param[in] step_scale h.P aimed at, e.g. 0.2
     * @exception OpenGeodeException (data) if the covariance is not square,
     * a variance is not positive, step_scale is not positive or m is zero
     */
    [[nodiscard]] DeltaCalibrationResult opengeode_stochastic_stochastic_api
        calibrate_deltas( absl::Span< const double > covariance,
            index_t shadow_steps,
            ShadowProposal proposal,
            double step_scale );
} // namespace geode
