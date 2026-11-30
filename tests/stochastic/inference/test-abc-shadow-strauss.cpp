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
#include <chrono>
#include <cmath>
#include <vector>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/point.hpp>

#include <geode/stochastic/applications/strauss_process.hpp>
#include <geode/stochastic/inference/abc_shadow.hpp>
#include <geode/stochastic/sampling/random_engine.hpp>

// Validation of the inference on a Strauss process (option A: the model is
// simulated on the extended domain, and the statistics are compared in the
// domain on both sides). A pattern simulated with known parameters gives
// t_obs; the ABC shadow, started elsewhere, must find the parameters back,
// with a posterior spread consistent with the Fisher information.
namespace
{
    constexpr double TRUE_LAMBDA{ 0.5 };
    constexpr double TRUE_GAMMA{ 0.3 };
    constexpr double DISTANCE{ 1. };

    geode::SimulationContext< geode::Point2D > strauss_context(
        double lambda, double gamma )
    {
        geode::SpatialDomainConfig< 2 > domain;
        // NOLINTBEGIN(*-magic-numbers)
        domain.min_point = geode::Point2D{ { 0., 0. } };
        domain.max_point = geode::Point2D{ { 20., 20. } };
        domain.buffer_size = 1.;
        // NOLINTEND(*-magic-numbers)
        geode::StraussProcessBuilder< geode::Point2D > strauss;
        strauss.set_domain( domain );
        auto& set = strauss.add_set( "A", lambda );
        geode_unused( set );
        strauss.add_interaction( { "A" }, gamma, DISTANCE, std::nullopt );
        return strauss.build_simulation_context();
    }

    struct Reference
    {
        std::vector< double > observed;
        // sqrt( diag( Cov( t )^-1 ) ): the posterior standard deviations of
        // an exponential family with a flat prior, to first order
        std::vector< double > sigmas;
        double correlation;
    };

    Reference reference_statistics()
    {
        auto context = strauss_context( TRUE_LAMBDA, TRUE_GAMMA );
        geode::RandomEngine engine;
        engine.set_seed( "@abc-shadow-strauss-data@" );
        // NOLINTBEGIN(*-magic-numbers)
        context.mh_sampler->walk( *context.object_sets, engine, 200'000 );
        Reference reference;
        reference.observed =
            context.model->observed_statistics( *context.object_sets );
        constexpr geode::index_t nb_realizations{ 200 };
        std::vector< std::vector< double > > samples;
        for( const auto realization : geode::Range{ nb_realizations } )
        {
            geode_unused( realization );
            context.mh_sampler->walk( *context.object_sets, engine, 3000 );
            samples.push_back(
                context.model->observed_statistics( *context.object_sets ) );
        }
        // NOLINTEND(*-magic-numbers)
        double mean0{ 0. };
        double mean1{ 0. };
        for( const auto& sample : samples )
        {
            mean0 += sample[0];
            mean1 += sample[1];
        }
        mean0 /= nb_realizations;
        mean1 /= nb_realizations;
        double c00{ 0. };
        double c01{ 0. };
        double c11{ 0. };
        for( const auto& sample : samples )
        {
            c00 += ( sample[0] - mean0 ) * ( sample[0] - mean0 );
            c01 += ( sample[0] - mean0 ) * ( sample[1] - mean1 );
            c11 += ( sample[1] - mean1 ) * ( sample[1] - mean1 );
        }
        const auto determinant = c00 * c11 - c01 * c01;
        // diagonal of the inverse of the 2 x 2 covariance, with the
        // normalization nb_realizations - 1
        const auto scale = static_cast< double >( nb_realizations - 1 );
        reference.sigmas = { std::sqrt( c11 / determinant * scale ),
            std::sqrt( c00 / determinant * scale ) };
        reference.correlation = c01 / std::sqrt( c00 * c11 );
        return reference;
    }

    // Integrated autocorrelation time, summed while the autocorrelation stays
    // above 0.05.
    double effective_sample_size( const std::vector< double >& values )
    {
        const auto nb = values.size();
        double mean{ 0. };
        for( const auto value : values )
        {
            mean += value;
        }
        mean /= static_cast< double >( nb );
        double variance{ 0. };
        for( const auto value : values )
        {
            variance += ( value - mean ) * ( value - mean );
        }
        double time{ 1. };
        for( const auto lag : geode::Range{ 1, nb / 2 } )
        {
            double covariance{ 0. };
            for( const auto index : geode::Range{ nb - lag } )
            {
                covariance +=
                    ( values[index] - mean ) * ( values[index + lag] - mean );
            }
            const auto correlation = covariance / variance;
            // NOLINTNEXTLINE(*-magic-numbers)
            if( correlation < 0.05 )
            {
                break;
            }
            time += 2. * correlation;
        }
        return static_cast< double >( nb ) / time;
    }

    void check_mode(
        const Reference& reference, geode::ShadowProposal proposal )
    {
        const auto mode_name = proposal == geode::ShadowProposal::one_coordinate
                                   ? "one_coordinate"
                                   : "all_coordinates";
        geode::Logger::info( "Mode ", mode_name );
        const auto start = std::chrono::steady_clock::now();
        // started away from the truth: lambda 1, gamma 0.6
        auto context = strauss_context( 1., 0.6 ); // NOLINT(*-magic-numbers)
        const auto names = context.model->term_names();
        geode::AbcShadowConfig config;
        for( const auto term : geode::Range{ 2 } )
        {
            geode::AbcParameterConfig parameter;
            parameter.term_name = names[term];
            parameter.observed_statistic = reference.observed[term];
            config.parameters.push_back( parameter );
        }
        // NOLINTBEGIN(*-magic-numbers)
        config.shadow_steps = 100;
        config.mh_steps = 3000;
        config.burn_in_steps = 200'000;
        config.proposal = proposal;
        geode::RandomEngine engine;
        engine.set_seed( "@abc-shadow-strauss-inference@" );
        // first call: outer burn-in, discarded; the second one continues the
        // chain and recalibrates the steps near the posterior
        config.outer_iterations = 500;
        const auto burn_in = geode::run_abc_shadow( context, config, engine );
        geode_unused( burn_in );
        config.burn_in_steps = 0;
        config.outer_iterations = 2000;
        const auto trace = geode::run_abc_shadow( context, config, engine );
        // NOLINTEND(*-magic-numbers)
        const std::vector< double > truth{ std::log( TRUE_LAMBDA ),
            std::log( TRUE_GAMMA ) };
        double acceptance{ 0. };
        for( const auto rate : trace.acceptance_rates )
        {
            acceptance += rate;
        }
        acceptance /= static_cast< double >( trace.acceptance_rates.size() );
        const auto covariance = trace.statistic_covariance;
        const auto correlation =
            covariance[1] / std::sqrt( covariance[0] * covariance[3] );
        std::vector< double > posterior_means;
        for( const auto term : geode::Range{ 2 } )
        {
            std::vector< double > values;
            for( const auto& thetas : trace.thetas )
            {
                values.push_back( thetas[term] );
            }
            double mean{ 0. };
            for( const auto value : values )
            {
                mean += value;
            }
            mean /= static_cast< double >( values.size() );
            double squares{ 0. };
            for( const auto value : values )
            {
                squares += ( value - mean ) * ( value - mean );
            }
            const auto deviation = std::sqrt(
                squares / static_cast< double >( values.size() - 1 ) );
            posterior_means.push_back( mean );
            geode::Logger::info( "  ", names[term], ": theta true ",
                truth[term], ", mean ", mean, ", standard deviation ",
                deviation, ", sigma_ref ", reference.sigmas[term], ", delta ",
                trace.deltas[term], ", ESS ", effective_sample_size( values ) );
            // NOLINTBEGIN(*-magic-numbers)
            geode::OpenGeodeStochasticStochasticException::test(
                std::fabs( mean - truth[term] ) < 3. * deviation,
                "[ABCShadow] Strauss, ", mode_name, ": theta of ", names[term],
                " not recovered." );
            geode::OpenGeodeStochasticStochasticException::test(
                deviation > reference.sigmas[term] / 2.
                    && deviation < 2. * reference.sigmas[term],
                "[ABCShadow] Strauss, ", mode_name,
                ": the posterior spread of ", names[term],
                " is not consistent with the Fisher information." );
            // NOLINTEND(*-magic-numbers)
        }
        // The goal of the inference: at the posterior mean, the model gives on
        // average the observed statistics (for an exponential family with a
        // flat prior, the posterior concentrates where E_theta[ t ] = t_obs).
        // This does not depend on the noise of the data. A shift of theta by
        // one posterior standard deviation moves E[ t ] by about one standard
        // deviation of t; the posterior mean is known to sigma / sqrt( ESS ~
        // 50 ) ~ 0.14 sd( t ) and the mean over 200 realizations to ~ 0.1
        // sd( t ): tolerance 0.5 sd( t ).
        for( const auto term : geode::Range{ 2 } )
        {
            context.model->set_theta( term, posterior_means[term] );
        }
        // NOLINTBEGIN(*-magic-numbers)
        context.mh_sampler->walk( *context.object_sets, engine, 50'000 );
        std::vector< double > sums( 2, 0. );
        std::vector< double > squares( 2, 0. );
        constexpr geode::index_t nb_realizations{ 200 };
        for( const auto realization : geode::Range{ nb_realizations } )
        {
            geode_unused( realization );
            context.mh_sampler->walk( *context.object_sets, engine, 3000 );
            const auto statistics =
                context.model->observed_statistics( *context.object_sets );
            for( const auto term : geode::Range{ 2 } )
            {
                sums[term] += statistics[term];
                squares[term] += statistics[term] * statistics[term];
            }
        }
        for( const auto term : geode::Range{ 2 } )
        {
            const auto mean = sums[term] / nb_realizations;
            const auto deviation =
                std::sqrt( ( squares[term] - nb_realizations * mean * mean )
                           / ( nb_realizations - 1 ) );
            geode::Logger::info( "  ", names[term],
                ": mean statistic at the posterior mean ", mean, ", observed ",
                reference.observed[term], ", standard deviation ", deviation );
            geode::OpenGeodeStochasticStochasticException::test(
                std::fabs( mean - reference.observed[term] ) < 0.5 * deviation,
                "[ABCShadow] Strauss, ", mode_name,
                ": at the posterior mean, "
                "the model does not give the observed statistic of ",
                names[term], " on average." );
        }
        // NOLINTEND(*-magic-numbers)
        const auto seconds = std::chrono::duration< double >(
            std::chrono::steady_clock::now() - start )
                                 .count();
        geode::Logger::info( "  correlation of the statistics ", correlation,
            " (reference ", reference.correlation, "), s_eff ",
            trace.effective_step_scale, ", shadow acceptance ", acceptance,
            ", ", seconds, " s" );
    }

    void test_strauss_recovery()
    {
        geode::Logger::info( "TEST - ABC SHADOW STRAUSS RECOVERY" );
        const auto reference = reference_statistics();
        geode::Logger::info( "Observed statistics ", reference.observed[0], " ",
            reference.observed[1] );
        check_mode( reference, geode::ShadowProposal::all_coordinates );
        check_mode( reference, geode::ShadowProposal::one_coordinate );
        geode::Logger::info( "--> SUCCESS!" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        test_strauss_recovery();
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
