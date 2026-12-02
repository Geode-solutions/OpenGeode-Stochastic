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
#include <geode/stochastic/inference/abc_shadow.hpp>

#include <algorithm>
#include <cmath>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/stochastic/inference/statistics_tools.hpp>
#include <geode/stochastic/sampling/distributions.hpp>
#include <geode/stochastic/sampling/random_engine.hpp>

namespace
{
    double sample_step( double delta, geode::RandomEngine& engine )
    {
        geode::UniformClosedOpen< double > uniform;
        uniform.min_value = -0.5;
        uniform.max_value = 0.5;
        return delta * engine.sample_uniform( uniform );
    }

    bool is_in_box( double theta, const geode::ShadowParameter& parameter )
    {
        return theta >= parameter.theta_min && theta <= parameter.theta_max;
    }

    /// m_i: the proposals that move one coordinate during a shadow chain of
    /// shadow_steps proposals, m / K (as a double) in one_coordinate mode
    double proposals_per_coordinate( geode::index_t shadow_steps,
        geode::ShadowProposal proposal,
        geode::index_t nb_parameters )
    {
        const auto proposals = static_cast< double >( shadow_steps );
        return proposal == geode::ShadowProposal::one_coordinate
                   ? proposals / static_cast< double >( nb_parameters )
                   : proposals;
    }

    /// One proposal on a coordinate drawn uniformly.
    void propose_one_coordinate( absl::Span< double > thetas,
        absl::Span< const double > statistic_differences,
        absl::Span< const geode::ShadowParameter > parameters,
        const geode::UniformClosedOpen< geode::index_t >& coordinate_law,
        geode::RandomEngine& engine,
        geode::ShadowStepResult& result )
    {
        const auto coordinate = engine.sample_uniform( coordinate_law );
        const auto step = sample_step( parameters[coordinate].delta, engine );
        result.nb_proposals[coordinate]++;
        const auto proposed = thetas[coordinate] + step;
        if( !is_in_box( proposed, parameters[coordinate] ) )
        {
            return;
        }
        const auto log_ratio = step * statistic_differences[coordinate];
        if( engine.sample_log() < log_ratio )
        {
            thetas[coordinate] = proposed;
            result.nb_accepted[coordinate]++;
        }
    }

    /// One proposal on all the coordinates at once, accepted or refused as a
    /// whole.
    void propose_all_coordinates( absl::Span< double > thetas,
        absl::Span< const double > statistic_differences,
        absl::Span< const geode::ShadowParameter > parameters,
        std::vector< double >& steps,
        geode::RandomEngine& engine,
        geode::ShadowStepResult& result )
    {
        bool in_box{ true };
        double log_ratio{ 0. };
        for( const auto coordinate : geode::Range{ thetas.size() } )
        {
            steps[coordinate] =
                sample_step( parameters[coordinate].delta, engine );
            result.nb_proposals[coordinate]++;
            in_box = in_box
                     && is_in_box( thetas[coordinate] + steps[coordinate],
                         parameters[coordinate] );
            log_ratio += steps[coordinate] * statistic_differences[coordinate];
        }
        if( !in_box || !( engine.sample_log() < log_ratio ) )
        {
            return;
        }
        for( const auto coordinate : geode::Range{ thetas.size() } )
        {
            thetas[coordinate] += steps[coordinate];
            result.nb_accepted[coordinate]++;
        }
    }
} // namespace

namespace geode
{
    ShadowStepResult shadow_step( absl::Span< double > thetas,
        absl::Span< const double > statistic_differences,
        absl::Span< const ShadowParameter > parameters,
        ShadowProposal proposal,
        index_t nb_proposals,
        RandomEngine& engine )
    {
        const auto nb_parameters = thetas.size();
        OpenGeodeStochasticStochasticException::check_exception(
            statistic_differences.size() == nb_parameters
                && parameters.size() == nb_parameters && nb_parameters > 0,
            nullptr, OpenGeodeException::TYPE::data, "[ABCShadow] ",
            nb_parameters, " parameters, ", statistic_differences.size(),
            " statistic differences and ", parameters.size(),
            " boxes: the sizes should be equal and non zero." );
        ShadowStepResult result;
        result.nb_proposals.assign( nb_parameters, 0 );
        result.nb_accepted.assign( nb_parameters, 0 );
        if( proposal == ShadowProposal::one_coordinate )
        {
            UniformClosedOpen< index_t > coordinate_law;
            coordinate_law.min_value = 0;
            coordinate_law.max_value = static_cast< index_t >( nb_parameters );
            for( const auto step : Range{ nb_proposals } )
            {
                geode_unused( step );
                propose_one_coordinate( thetas, statistic_differences,
                    parameters, coordinate_law, engine, result );
            }
            return result;
        }
        std::vector< double > steps( nb_parameters, 0. );
        for( const auto step : Range{ nb_proposals } )
        {
            geode_unused( step );
            propose_all_coordinates( thetas, statistic_differences, parameters,
                steps, engine, result );
        }
        return result;
    }

    DeltaCalibrationResult calibrate_deltas(
        absl::Span< const double > covariance,
        index_t shadow_steps,
        ShadowProposal proposal,
        double step_scale )
    {
        const auto nb_parameters = static_cast< index_t >( std::lround(
            std::sqrt( static_cast< double >( covariance.size() ) ) ) );
        OpenGeodeStochasticStochasticException::check_exception(
            nb_parameters > 0
                && nb_parameters * nb_parameters == covariance.size(),
            nullptr, OpenGeodeException::TYPE::data,
            "[ABCShadow] A covariance of ", covariance.size(),
            " values is not a square matrix." );
        OpenGeodeStochasticStochasticException::check_exception(
            shadow_steps > 0 && step_scale > 0. && std::isfinite( step_scale ),
            nullptr, OpenGeodeException::TYPE::data,
            "[ABCShadow] The number of shadow steps (", shadow_steps,
            ") and the step scale (", step_scale, ") should be positive." );
        for( const auto row : Range{ nb_parameters } )
        {
            const auto variance = covariance[row * nb_parameters + row];
            OpenGeodeStochasticStochasticException::check_exception(
                variance > 0. && std::isfinite( variance ), nullptr,
                OpenGeodeException::TYPE::data, "[ABCShadow] The statistic ",
                row, " has the variance ", variance,
                ": it does not vary, its step cannot be calibrated (give the "
                "steps by hand)." );
        }
        double largest_row_sum{ 0. };
        for( const auto row : Range{ nb_parameters } )
        {
            // the correlation of a statistic with itself is exactly 1
            double row_sum{ 1. };
            for( const auto column : Range{ nb_parameters } )
            {
                if( column == row )
                {
                    continue;
                }
                row_sum +=
                    std::fabs( covariance[row * nb_parameters + column] )
                    / ( std::sqrt( covariance[row * nb_parameters + row] )
                        * std::sqrt(
                            covariance[column * nb_parameters + column] ) );
            }
            largest_row_sum = std::max( largest_row_sum, row_sum );
        }
        DeltaCalibrationResult result;
        result.effective_step_scale = step_scale / largest_row_sum;
        const auto proposals =
            proposals_per_coordinate( shadow_steps, proposal, nb_parameters );
        result.deltas.reserve( nb_parameters );
        for( const auto row : Range{ nb_parameters } )
        {
            // NOLINTNEXTLINE(*-magic-numbers)
            result.deltas.push_back( std::sqrt(
                12. * result.effective_step_scale
                / ( proposals * covariance[row * nb_parameters + row] ) ) );
        }
        for( const auto parameter : Range{ nb_parameters } )
        {
            OpenGeodeStochasticStochasticException::check_exception(
                result.deltas[parameter] > 0.
                    && std::isfinite( result.deltas[parameter] ),
                nullptr, OpenGeodeException::TYPE::data,
                "[ABCShadow] The statistic ", parameter,
                " has a variance too small or too large (",
                covariance[parameter * nb_parameters + parameter],
                ") for a finite non zero step: give the steps by hand." );
        }
        return result;
    }

    namespace detail
    {
        void calibration_moments(
            const std::vector< std::vector< double > >& samples,
            AbcTrace& trace )
        {
            const auto moments = statistics::sample_moments( samples );
            const auto nb_statistics = moments.means.size();
            trace.statistic_covariance = moments.covariance;
            trace.statistic_lag_correlations.assign( nb_statistics, 0. );
            for( const auto row : Range{ nb_statistics } )
            {
                const auto mean = moments.means[row];
                double lag_sum{ 0. };
                for( const auto sample : Range{ samples.size() - 1 } )
                {
                    lag_sum += ( samples[sample][row] - mean )
                               * ( samples[sample + 1][row] - mean );
                }
                const auto squares =
                    moments.covariance[row * nb_statistics + row]
                    * static_cast< double >( samples.size() - 1 );
                auto& correlation = trace.statistic_lag_correlations[row];
                correlation = squares > 0. ? lag_sum / squares : 0.;
                // NOLINTNEXTLINE(*-magic-numbers)
                if( correlation > 0.5 )
                {
                    Logger::warning( "[ABCShadow] Statistic '",
                        trace.term_names[row], "': lag 1 correlation ",
                        correlation,
                        " between successive simulations: increase mh_steps "
                        "(the shadow chain assumes decorrelated t_y)." );
                }
            }
        }

        void estimate_step_scales(
            index_t shadow_steps, ShadowProposal proposal, AbcTrace& trace )
        {
            // NOLINTBEGIN(*-magic-numbers)
            constexpr double TOO_LARGE{ 1. };
            constexpr double TOO_SMALL{ 0.02 };
            // NOLINTEND(*-magic-numbers)
            const auto nb_parameters = trace.deltas.size();
            trace.estimated_step_scales.assign( nb_parameters, 0. );
            if( trace.statistics.size() < 2 )
            {
                return;
            }
            const auto proposals = proposals_per_coordinate(
                shadow_steps, proposal, nb_parameters );
            const auto moments = statistics::sample_moments( trace.statistics );
            for( const auto parameter : Range{ nb_parameters } )
            {
                // P ~ Var( t_y ) / 2 over the trace (see AbcTrace)
                const auto fisher =
                    moments.covariance[parameter * nb_parameters + parameter]
                    / 2.;
                const auto delta = trace.deltas[parameter];
                // NOLINTNEXTLINE(*-magic-numbers)
                const auto scale = proposals * delta * delta / 12. * fisher;
                trace.estimated_step_scales[parameter] = scale;
                if( scale > TOO_LARGE )
                {
                    Logger::warning( "[ABCShadow] Term '",
                        trace.term_names[parameter],
                        "': estimated h.P = ", scale, " > ", TOO_LARGE,
                        ": delta is too large, the posterior is inflated. "
                        "Rerun (the steps are recalibrated at the last theta) "
                        "or give smaller deltas." );
                }
                else if( scale < TOO_SMALL )
                {
                    Logger::warning( "[ABCShadow] Term '",
                        trace.term_names[parameter],
                        "': estimated h.P = ", scale, " < ", TOO_SMALL,
                        ": delta is too small, the chain mixes slowly. Rerun "
                        "(the steps are recalibrated at the last theta) or "
                        "give larger deltas." );
                }
            }
        }
    } // namespace detail
} // namespace geode
