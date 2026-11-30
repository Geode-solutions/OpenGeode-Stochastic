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
} // namespace geode
