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
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <vector>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/point.hpp>

#include <geode/stochastic/applications/poisson_process.hpp>
#include <geode/stochastic/applications/strauss_process.hpp>
#include <geode/stochastic/inference/abc_shadow.hpp>
#include <geode/stochastic/sampling/random_engine.hpp>

// ABC shadow on a simulation context: the posterior of a Poisson process is
// known, and every rule of the configuration is checked before any
// simulation.
namespace
{
    constexpr double AREA{ 100. };
    constexpr double OBSERVED_COUNT{ 50. };

    geode::SpatialDomainConfig< 2 > domain_10x10()
    {
        geode::SpatialDomainConfig< 2 > domain;
        // NOLINTBEGIN(*-magic-numbers)
        domain.min_point = geode::Point2D{ { 0., 0. } };
        domain.max_point = geode::Point2D{ { 10., 10. } };
        domain.buffer_size = 1.;
        // NOLINTEND(*-magic-numbers)
        return domain;
    }

    geode::SimulationContext< geode::Point2D > poisson_context(
        double lambda, bool with_fixed_object = false )
    {
        geode::PoissonProcessBuilder< geode::Point2D > poisson;
        poisson.set_domain( domain_10x10() );
        auto& set = poisson.add_set( "A", lambda );
        if( with_fixed_object )
        {
            // NOLINTNEXTLINE(*-magic-numbers)
            set.fixed_objects = { geode::Point2D{ { 5., 5. } } };
        }
        return poisson.build_simulation_context();
    }

    // Strauss: terms "A_density" then the interaction, a hard-core
    // (gamma = 0) or a repulsion without hard-core (its attraction is not
    // integrable)
    geode::SimulationContext< geode::Point2D > strauss_context( double gamma )
    {
        geode::StraussProcessBuilder< geode::Point2D > strauss;
        strauss.set_domain( domain_10x10() );
        // NOLINTBEGIN(*-magic-numbers)
        auto& set = strauss.add_set( "A", 0.5 );
        geode_unused( set );
        strauss.add_interaction( { "A" }, gamma, 0.5, std::nullopt );
        // NOLINTEND(*-magic-numbers)
        return strauss.build_simulation_context();
    }

    geode::AbcShadowConfig density_config()
    {
        geode::AbcShadowConfig config;
        geode::AbcParameterConfig density;
        density.term_name = "A_density";
        density.observed_statistic = OBSERVED_COUNT;
        config.parameters = { density };
        // NOLINTBEGIN(*-magic-numbers)
        config.outer_iterations = 10;
        config.shadow_steps = 100;
        config.mh_steps = 200;
        config.burn_in_steps = 2000;
        config.calibration.iterations = 30;
        // NOLINTEND(*-magic-numbers)
        return config;
    }

    // Digamma and trigamma of an integer n
    double digamma( geode::index_t n )
    {
        constexpr double EULER_GAMMA{ 0.57721566490153286 };
        double sum{ -EULER_GAMMA };
        for( const auto k : geode::Range{ 1, n } )
        {
            sum += 1. / static_cast< double >( k );
        }
        return sum;
    }

    double trigamma( geode::index_t n )
    {
        double sum{ M_PI * M_PI / 6. };
        for( const auto k : geode::Range{ 1, n } )
        {
            sum -=
                1.
                / ( static_cast< double >( k ) * static_cast< double >( k ) );
        }
        return sum;
    }

    // With a flat prior on theta = log lambda and n points in D, the
    // posterior is proportional to exp( theta n - |D| e^theta ): lambda
    // follows a Gamma( n, |D| ), so E[theta] = digamma( n ) - log |D| and
    // Var[theta] = trigamma( n ). For a Poisson process the count in D is
    // exactly the sufficient statistic of its restriction to D: the
    // comparison of the statistics in D (option A) is exact here.
    void test_poisson_posterior()
    {
        geode::Logger::info( "TEST - ABC SHADOW POISSON POSTERIOR" );
        auto context = poisson_context( 0.5 ); // NOLINT(*-magic-numbers)
        auto config = density_config();
        // NOLINTBEGIN(*-magic-numbers)
        config.outer_iterations = 4000;
        config.mh_steps = 2000;
        config.burn_in_steps = 20000;
        config.calibration.iterations = 100;
        // NOLINTEND(*-magic-numbers)
        geode::RandomEngine engine;
        engine.set_seed( "@abc-shadow-poisson@" );
        const auto trace = geode::run_abc_shadow( context, config, engine );
        double sum{ 0. };
        for( const auto& thetas : trace.thetas )
        {
            sum += thetas[0];
        }
        const auto nb = static_cast< double >( trace.thetas.size() );
        const auto mean = sum / nb;
        double squares{ 0. };
        for( const auto& thetas : trace.thetas )
        {
            squares += ( thetas[0] - mean ) * ( thetas[0] - mean );
        }
        const auto deviation = std::sqrt( squares / ( nb - 1. ) );
        const auto n = static_cast< geode::index_t >( OBSERVED_COUNT );
        const auto expected_mean = digamma( n ) - std::log( AREA );
        const auto sigma = std::sqrt( trigamma( n ) );
        geode::Logger::info( "Poisson posterior: mean ", mean, " (expected ",
            expected_mean, "), standard deviation ", deviation, " (expected ",
            sigma, "), delta ", trace.deltas[0], ", variance of the count ",
            trace.statistic_covariance[0], ", lag 1 correlation ",
            trace.statistic_lag_correlations[0] );
        // The variance of the count at lambda ~ 0.5 is P ~ 50, as in the
        // synthetic Gaussian test of test-abc-shadow-step: h.P ~ 0.2,
        // autocorrelation ~ 0.9, effective sample size ~ 210, standard
        // error of the mean ~ 0.07 sigma, standard deviation inflated by
        // ~ 5 to 10 %.
        // NOLINTBEGIN(*-magic-numbers)
        geode::OpenGeodeStochasticStochasticException::test(
            std::fabs( mean - expected_mean ) < 0.25 * sigma
                && std::fabs( deviation / sigma - 1. ) < 0.2,
            "[ABCShadow] The Poisson posterior is not recovered." );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_trace_shape()
    {
        geode::Logger::info( "TEST - ABC SHADOW TRACE SHAPE" );
        auto context = poisson_context( 0.5 ); // NOLINT(*-magic-numbers)
        const auto config = density_config();
        geode::RandomEngine engine;
        engine.set_seed( "@abc-shadow-trace@" );
        const auto trace = geode::run_abc_shadow( context, config, engine );
        geode::OpenGeodeStochasticStochasticException::test(
            trace.term_names == std::vector< std::string >{ "A_density" }
                && trace.thetas.size() == config.outer_iterations
                && trace.statistics.size() == config.outer_iterations
                && trace.acceptance_rates.size() == config.outer_iterations
                && trace.thetas[0].size() == 1
                && trace.statistics[0].size() == 1,
            "[ABCShadow] Wrong sizes of the trace." );
        geode::OpenGeodeStochasticStochasticException::test(
            trace.deltas.size() == 1 && trace.deltas[0] > 0.
                && trace.statistic_covariance.size() == 1
                && trace.statistic_covariance[0] > 0.
                && trace.effective_step_scale > 0.
                && trace.effective_step_scale <= 0.2 // NOLINT
                && trace.statistic_lag_correlations.size() == 1,
            "[ABCShadow] Wrong calibration in the trace." );
        geode::OpenGeodeStochasticStochasticException::test(
            context.model->thetas()[0] == trace.thetas.back()[0],
            "[ABCShadow] The model should carry the last theta of the "
            "trace." );
        // delta is frozen after the calibration
        auto longer_context = poisson_context( 0.5 ); // NOLINT
        auto longer = config;
        longer.outer_iterations = 50; // NOLINT(*-magic-numbers)
        geode::RandomEngine same_engine;
        same_engine.set_seed( "@abc-shadow-trace@" );
        const auto longer_trace =
            geode::run_abc_shadow( longer_context, longer, same_engine );
        geode::OpenGeodeStochasticStochasticException::test(
            longer_trace.deltas == trace.deltas
                && longer_trace.thetas[0] == trace.thetas[0],
            "[ABCShadow] The calibrated delta should not depend on the "
            "number of iterations." );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_given_deltas()
    {
        geode::Logger::info( "TEST - ABC SHADOW GIVEN DELTAS" );
        auto context = poisson_context( 0.5 ); // NOLINT(*-magic-numbers)
        auto config = density_config();
        config.parameters[0].delta = 0.02; // NOLINT(*-magic-numbers)
        geode::RandomEngine engine;
        engine.set_seed( "@abc-shadow-given@" );
        const auto trace = geode::run_abc_shadow( context, config, engine );
        geode::OpenGeodeStochasticStochasticException::test(
            trace.statistic_covariance.empty()
                && trace.statistic_lag_correlations.empty()
                && trace.effective_step_scale == 0.
                && trace.deltas == std::vector< double >{ 0.02 },
            "[ABCShadow] Given deltas should be used without calibration." );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_continue_chain()
    {
        geode::Logger::info( "TEST - ABC SHADOW CONTINUE A CHAIN" );
        auto context = poisson_context( 0.5 ); // NOLINT(*-magic-numbers)
        auto config = density_config();
        config.outer_iterations = 50; // NOLINT(*-magic-numbers)
        geode::RandomEngine engine;
        engine.set_seed( "@abc-shadow-continue@" );
        const auto first = geode::run_abc_shadow( context, config, engine );
        geode::OpenGeodeStochasticStochasticException::test(
            context.model->thetas()[0] == first.thetas.back()[0],
            "[ABCShadow] A second call should start from the last theta." );
        const auto second = geode::run_abc_shadow( context, config, engine );
        geode::OpenGeodeStochasticStochasticException::test(
            second.thetas.size() == config.outer_iterations,
            "[ABCShadow] Wrong size of the continued trace." );
        geode::Logger::info( "--> SUCCESS!" );
    }

    // The trace estimates h.P = m delta^2 / 12 . P, with P ~ Var( t_y ) / 2
    // over the trace, to detect a badly calibrated delta: close to 0.2 when
    // calibrated, far above 1 with a much too large delta, far below 0.02 with
    // a much too small one (a warning is logged in both cases).
    void test_estimated_step_scales()
    {
        geode::Logger::info( "TEST - ABC SHADOW ESTIMATED STEP SCALES" );
        // NOLINTBEGIN(*-magic-numbers)
        const auto scale = [&]( std::optional< double > delta ) {
            auto context = poisson_context( 0.5 );
            auto config = density_config();
            config.outer_iterations = 400;
            config.mh_steps = 1000;
            config.parameters[0].delta = delta;
            geode::RandomEngine engine;
            engine.set_seed( "@abc-shadow-step-scales@" );
            const auto trace = geode::run_abc_shadow( context, config, engine );
            geode::Logger::info( "delta ", trace.deltas[0], ": estimated h.P ",
                trace.estimated_step_scales[0] );
            return trace.estimated_step_scales[0];
        };
        const auto calibrated = scale( std::nullopt );
        geode::OpenGeodeStochasticStochasticException::test(
            calibrated > 0.05 && calibrated < 0.5,
            "[ABCShadow] The calibrated delta should give h.P ~ 0.2, not ",
            calibrated );
        const auto large = scale( 0.5 );
        geode::OpenGeodeStochasticStochasticException::test( large > 1.,
            "[ABCShadow] A much too large delta should give h.P > 1, not ",
            large );
        const auto small = scale( 0.001 );
        geode::OpenGeodeStochasticStochasticException::test( small < 0.02,
            "[ABCShadow] A much too small delta should give h.P < 0.02, not ",
            small );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    bool refused( geode::SimulationContext< geode::Point2D >& context,
        const geode::AbcShadowConfig& config,
        std::string_view expected_message )
    {
        geode::RandomEngine engine;
        try
        {
            const auto trace = geode::run_abc_shadow( context, config, engine );
            geode_unused( trace );
        }
        catch( const geode::OpenGeodeException& exception )
        {
            const std::string message{ exception.what() };
            if( message.find( expected_message ) == std::string::npos )
            {
                geode::Logger::error( "Unexpected message: ", message );
                return false;
            }
            return true;
        }
        return false;
    }

    void check_refused( geode::SimulationContext< geode::Point2D >& context,
        const std::function< void( geode::AbcShadowConfig& ) >& change,
        std::string_view expected_message,
        std::string_view rule )
    {
        auto config = density_config();
        change( config );
        geode::OpenGeodeStochasticStochasticException::test(
            refused( context, config, expected_message ),
            "[ABCShadow] Should be refused: ", rule );
    }

    void test_config_errors()
    {
        geode::Logger::info( "TEST - ABC SHADOW CONFIGURATION ERRORS" );
        constexpr auto infinity = std::numeric_limits< double >::infinity();
        auto context = poisson_context( 0.5 ); // NOLINT(*-magic-numbers)
        // NOLINTBEGIN(*-magic-numbers)
        check_refused(
            context,
            []( auto& config ) {
                config.parameters.clear();
            },
            "no parameter", "no parameter" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].term_name = "nope";
            },
            "Unknown term", "unknown term" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters.push_back( config.parameters[0] );
            },
            "twice", "term named twice" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].theta_min = 0.;
            },
            "theta_min", "theta_min above the start" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].theta_min = 1.;
                config.parameters[0].theta_max = 0.;
            },
            "theta_min", "theta_min >= theta_max" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].theta_max = -infinity;
            },
            "theta_max", "theta_max = -inf" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].theta_max = -1.;
            },
            "outside", "start outside the box" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].observed_statistic = -1.;
            },
            "negative", "negative observed statistic" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].observed_statistic = 0.;
            },
            "hard-core", "observed statistic 0 without theta_min" );
        check_refused(
            context,
            []( auto& config ) {
                config.parameters[0].delta = 0.;
            },
            "delta", "zero delta" );
        check_refused(
            context,
            []( auto& config ) {
                config.outer_iterations = 0;
            },
            "iterations", "no outer iteration" );
        check_refused(
            context,
            []( auto& config ) {
                config.shadow_steps = 0;
            },
            "shadow steps", "no shadow step" );
        check_refused(
            context,
            []( auto& config ) {
                config.mh_steps = 0;
            },
            "Metropolis-Hastings steps", "no MH step" );
        check_refused(
            context,
            []( auto& config ) {
                config.calibration.iterations = 29;
            },
            "calibration", "too few calibration iterations" );
        check_refused(
            context,
            []( auto& config ) {
                config.calibration.step_scale = 0.;
            },
            "step scale", "zero step scale" );
        // an observed statistic of 0 is accepted with a finite lower bound
        {
            auto config = density_config();
            config.parameters[0].observed_statistic = 0.;
            config.parameters[0].theta_min = -10.;
            geode::RandomEngine engine;
            const auto trace = geode::run_abc_shadow( context, config, engine );
            geode::OpenGeodeStochasticStochasticException::test(
                trace.thetas.back()[0] >= -10.,
                "[ABCShadow] The lower bound should hold." );
        }

        // the integrability bound of a repulsion, and a hard-core
        auto strauss = strauss_context( 0.5 );
        const auto repulsion = strauss.model->term_names()[1];
        check_refused(
            strauss,
            [&repulsion]( auto& config ) {
                config.parameters[0].term_name = repulsion;
                config.parameters[0].theta_max = 0.5;
            },
            "integrable", "attraction on a repulsion" );
        auto hard_core_context = strauss_context( 0. );
        const auto hard_core = hard_core_context.model->term_names()[1];
        check_refused(
            hard_core_context,
            [&hard_core]( auto& config ) {
                config.parameters[0].term_name = hard_core;
            },
            "hard-core", "hard-core term" );
        // a part of the deltas only
        check_refused(
            strauss,
            [&repulsion]( auto& config ) {
                auto second = config.parameters[0];
                second.term_name = repulsion;
                second.delta = 0.1;
                config.parameters.push_back( second );
            },
            "all the parameters or none", "a part of the deltas" );

        // fixed objects
        auto fixed = poisson_context( 0.5, true );
        check_refused(
            fixed, []( auto& ) {}, "fixed objects", "fixed objects" );

        // a statistic that does not vary during the calibration: no point
        auto empty = poisson_context( 1e-12 );
        check_refused(
            empty,
            []( auto& config ) {
                config.parameters[0].observed_statistic = 5.;
                config.parameters[0].theta_min = -40.;
            },
            "does not vary", "constant statistic" );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        test_config_errors();
        test_given_deltas();
        test_trace_shape();
        test_continue_chain();
        test_estimated_step_scales();
        test_poisson_posterior();
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
