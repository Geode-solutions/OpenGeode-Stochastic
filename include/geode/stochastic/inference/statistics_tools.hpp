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

#include <absl/container/flat_hash_map.h>
#include <absl/types/span.h>

#include <geode/basic/range.hpp>

#include <geode/stochastic/inference/statistics_tracker.hpp>
#include <geode/stochastic/inference/target_statistics.hpp>

namespace geode::statistics
{
    /// Means and covariance of samples of K values each.
    struct SampleMoments
    {
        /// K means
        std::vector< double > means;
        /// unbiased covariance (divided by the number of samples minus 1),
        /// K x K row-major
        std::vector< double > covariance;
    };

    /*!
     * Means and covariance of samples already in memory (e.g. the thetas or
     * the statistics of an AbcTrace). To follow the statistics of the model
     * terms during a simulation without storing them, use StatisticsTracker
     * instead (means and variances only).
     * @param[in] samples at least two samples of the same size K
     * @exception OpenGeodeException (data) if there are fewer than 2 samples
     */
    inline SampleMoments sample_moments(
        absl::Span< const std::vector< double > > samples )
    {
        const auto nb_samples = samples.size();
        OpenGeodeStochasticStochasticException::check_exception(
            nb_samples >= 2, nullptr, OpenGeodeException::TYPE::data,
            "[Statistics] Moments need at least 2 samples, not ", nb_samples,
            "." );
        const auto nb_values = samples.front().size();
        SampleMoments moments;
        moments.means.assign( nb_values, 0. );
        for( const auto& sample : samples )
        {
            for( const auto value : Range{ nb_values } )
            {
                moments.means[value] += sample[value];
            }
        }
        for( auto& mean : moments.means )
        {
            mean /= static_cast< double >( nb_samples );
        }
        moments.covariance.assign( nb_values * nb_values, 0. );
        for( const auto& sample : samples )
        {
            for( const auto row : Range{ nb_values } )
            {
                const auto deviation = sample[row] - moments.means[row];
                for( const auto column : Range{ nb_values } )
                {
                    moments.covariance[row * nb_values + column] +=
                        deviation * ( sample[column] - moments.means[column] );
                }
            }
        }
        for( auto& value : moments.covariance )
        {
            value /= static_cast< double >( nb_samples - 1 );
        }
        return moments;
    }

    template < typename ObjectType >
    void validate( const StatisticsTracker< ObjectType >& tracker,
        const TargetStatistics< ObjectType >& targets )
    {
        const auto& model = targets.model();

        for( const auto& term_uuid : targets.active_terms() )
        {
            const auto mean = tracker.mean( term_uuid );
            const auto target = targets.target( term_uuid );

            const auto rel_error =
                std::fabs( mean - target )
                / ( std::fabs( target ) + geode::GLOBAL_EPSILON );

            OpenGeodeStochasticStochasticException::check_exception(
                rel_error < targets.tolerance( term_uuid ), nullptr,
                OpenGeodeException::TYPE::result,
                "[StatisticsValidator] Failure \n --> term ",
                model.term_name( term_uuid ), "\n  mean    = ", mean,
                "\n  target  = ", target, "\n  error   = ", rel_error,
                "\n  tol     = ", targets.tolerance( term_uuid ) );
        }
    }
} // namespace geode::statistics
