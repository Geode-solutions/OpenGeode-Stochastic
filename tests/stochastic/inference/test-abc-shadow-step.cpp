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
#include <limits>
#include <vector>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/stochastic/inference/abc_shadow.hpp>
#include <geode/stochastic/sampling/distributions.hpp>
#include <geode/stochastic/sampling/random_engine.hpp>

namespace
{
    // Mean and variance of the law proportional to exp( c theta ) on [a, b]
    // (truncated exponential): the stationary law of the shadow chain with
    // t_obs - t_y = c fixed.
    struct Moments
    {
        double mean;
        double variance;
    };

    Moments truncated_exponential( double c, double a, double b )
    {
        const auto ea = std::exp( c * a );
        const auto eb = std::exp( c * b );
        const auto mean = ( b * eb - a * ea ) / ( eb - ea ) - 1. / c;
        const auto second =
            ( b * b * eb - a * a * ea ) / ( eb - ea ) - 2. * mean / c;
        return { mean, second - mean * mean };
    }

    Moments sample_moments( const std::vector< double >& values )
    {
        double sum{ 0. };
        for( const auto value : values )
        {
            sum += value;
        }
        const auto mean = sum / static_cast< double >( values.size() );
        double squares{ 0. };
        for( const auto value : values )
        {
            squares += ( value - mean ) * ( value - mean );
        }
        return { mean, squares / static_cast< double >( values.size() - 1 ) };
    }

    // 1e6 states recorded after each proposal. Tolerances: 4 standard errors
    // with an effective sample size 1e6 / tau, tau <= 50 (the step 0.5 crosses
    // the box of width 2 in a few tens of proposals): 4 * 0.42 / sqrt( 2e4 )
    // ~ 0.012 on the mean; the variance has a smaller standard error.
    constexpr geode::index_t NB_RECORDS{ 1'000'000 };
    constexpr double MEAN_TOLERANCE{ 0.012 };
    constexpr double VARIANCE_TOLERANCE{ 0.01 };

    std::vector< std::vector< double > > record_chain(
        std::vector< double > thetas,
        const std::vector< double >& differences,
        const std::vector< geode::ShadowParameter >& parameters,
        geode::ShadowProposal proposal,
        geode::RandomEngine& engine )
    {
        std::vector< std::vector< double > > records(
            thetas.size(), std::vector< double >( NB_RECORDS ) );
        for( const auto record : geode::Range{ NB_RECORDS } )
        {
            const auto result = geode::shadow_step( absl::MakeSpan( thetas ),
                differences, parameters, proposal, 1, engine );
            geode_unused( result );
            for( const auto coordinate : geode::Range{ thetas.size() } )
            {
                records[coordinate][record] = thetas[coordinate];
            }
        }
        return records;
    }

    void check_moments( const std::vector< double >& records,
        const Moments& expected,
        std::string_view name )
    {
        const auto moments = sample_moments( records );
        geode::Logger::info( name, ": mean ", moments.mean, " (expected ",
            expected.mean, "), variance ", moments.variance, " (expected ",
            expected.variance, ")" );
        geode::OpenGeodeStochasticStochasticException::test(
            std::fabs( moments.mean - expected.mean ) < MEAN_TOLERANCE
                && std::fabs( moments.variance - expected.variance )
                       < VARIANCE_TOLERANCE,
            "[ABCShadow] ", name,
            ": the shadow chain does not sample the truncated exponential "
            "law." );
    }

    void test_stationary_law_1d()
    {
        geode::Logger::info( "TEST - SHADOW STEP STATIONARY LAW 1D" );
        geode::RandomEngine engine;
        engine.set_seed( 1 );
        // NOLINTBEGIN(*-magic-numbers)
        const auto records = record_chain( { 0. }, { 2. }, { { -1., 1., 0.5 } },
            geode::ShadowProposal::one_coordinate, engine );
        check_moments( records[0], truncated_exponential( 2., -1., 1. ), "1D" );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_all_coordinates_2d()
    {
        geode::Logger::info( "TEST - SHADOW STEP ALL COORDINATES 2D" );
        geode::RandomEngine engine;
        engine.set_seed( 2 );
        // NOLINTBEGIN(*-magic-numbers)
        const auto records = record_chain( { 0., 0. }, { 1., -1. },
            { { -1., 1., 0.5 }, { -1., 1., 0.5 } },
            geode::ShadowProposal::all_coordinates, engine );
        check_moments( records[0], truncated_exponential( 1., -1., 1. ),
            "2D first coordinate" );
        check_moments( records[1], truncated_exponential( -1., -1., 1. ),
            "2D second coordinate" );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_counts()
    {
        geode::Logger::info( "TEST - SHADOW STEP COUNTS" );
        geode::RandomEngine engine;
        engine.set_seed( 3 );
        // NOLINTBEGIN(*-magic-numbers)
        const std::vector< geode::ShadowParameter > parameters{
            { -1., 1., 0.5 }, { -1., 1., 0.5 }, { -1., 1., 0.5 }
        };
        std::vector< double > thetas{ 0., 0., 0. };
        const std::vector< double > differences{ 1., 0., -1. };
        const auto one = geode::shadow_step( absl::MakeSpan( thetas ),
            differences, parameters, geode::ShadowProposal::one_coordinate,
            1000, engine );
        geode::index_t total{ 0 };
        for( const auto coordinate : geode::Range{ 3 } )
        {
            total += one.nb_proposals[coordinate];
            geode::OpenGeodeStochasticStochasticException::test(
                one.nb_accepted[coordinate] <= one.nb_proposals[coordinate]
                    && one.nb_proposals[coordinate] > 0,
                "[ABCShadow] Wrong counts of a coordinate." );
        }
        geode::OpenGeodeStochasticStochasticException::test( total == 1000,
            "[ABCShadow] One coordinate mode: the proposals should sum to the "
            "number of proposals, not ",
            total );
        const auto all = geode::shadow_step( absl::MakeSpan( thetas ),
            differences, parameters, geode::ShadowProposal::all_coordinates,
            1000, engine );
        for( const auto coordinate : geode::Range{ 3 } )
        {
            geode::OpenGeodeStochasticStochasticException::test(
                all.nb_proposals[coordinate] == 1000
                    && all.nb_accepted[coordinate] == all.nb_accepted[0],
                "[ABCShadow] All coordinates mode: each coordinate is "
                "proposed, and accepted, with the others." );
        }
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_stays_in_box()
    {
        geode::Logger::info( "TEST - SHADOW STEP STAYS IN THE BOX" );
        geode::RandomEngine engine;
        engine.set_seed( 4 );
        // NOLINTBEGIN(*-magic-numbers)
        std::vector< double > thetas{ 0.5 };
        geode::index_t accepted{ 0 };
        for( const auto step : geode::Range{ 10'000 } )
        {
            geode_unused( step );
            const auto result = geode::shadow_step( absl::MakeSpan( thetas ),
                { 0. }, { { 0., 1., 10. } },
                geode::ShadowProposal::one_coordinate, 1, engine );
            accepted += result.nb_accepted[0];
            geode::OpenGeodeStochasticStochasticException::test(
                thetas[0] >= 0. && thetas[0] <= 1.,
                "[ABCShadow] The chain left the box: ", thetas[0] );
        }
        geode::OpenGeodeStochasticStochasticException::test( accepted < 2'000,
            "[ABCShadow] Too many accepted proposals with "
            "a step much larger than the box: ",
            accepted );
        // an infinite box with a zero difference accepts every proposal
        constexpr auto infinity = std::numeric_limits< double >::infinity();
        const auto result = geode::shadow_step( absl::MakeSpan( thetas ),
            { 0. }, { { -infinity, infinity, 1. } },
            geode::ShadowProposal::one_coordinate, 1000, engine );
        geode::OpenGeodeStochasticStochasticException::test(
            result.nb_accepted[0] == 1000 && std::isfinite( thetas[0] ),
            "[ABCShadow] An infinite box should accept every proposal with a "
            "zero difference." );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_replay()
    {
        geode::Logger::info( "TEST - SHADOW STEP REPLAY" );
        // NOLINTBEGIN(*-magic-numbers)
        const std::vector< geode::ShadowParameter > parameters{
            { -2., 2., 0.3 }, { -2., 2., 0.7 }
        };
        const std::vector< double > differences{ 0.5, -2. };
        std::vector< double > first{ 0.1, -0.1 };
        std::vector< double > second{ 0.1, -0.1 };
        geode::RandomEngine engine_a;
        engine_a.set_seed( 5 );
        geode::RandomEngine engine_b;
        engine_b.set_seed( 5 );
        geode_unused( geode::shadow_step( absl::MakeSpan( first ), differences,
            parameters, geode::ShadowProposal::one_coordinate, 10'000,
            engine_a ) );
        geode_unused( geode::shadow_step( absl::MakeSpan( second ), differences,
            parameters, geode::ShadowProposal::one_coordinate, 10'000,
            engine_b ) );
        // NOLINTEND(*-magic-numbers)
        geode::OpenGeodeStochasticStochasticException::test( first == second,
            "[ABCShadow] Two engines with the same seed should give the same "
            "chain." );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_size_mismatch()
    {
        geode::Logger::info( "TEST - SHADOW STEP SIZE MISMATCH" );
        geode::RandomEngine engine;
        std::vector< double > thetas{ 0., 0. };
        bool refused{ false };
        try
        {
            // NOLINTNEXTLINE(*-magic-numbers)
            geode_unused( geode::shadow_step( absl::MakeSpan( thetas ), { 1. },
                { { -1., 1., 0.5 } }, geode::ShadowProposal::one_coordinate, 10,
                engine ) );
        }
        catch( const geode::OpenGeodeException& )
        {
            refused = true;
        }
        geode::OpenGeodeStochasticStochasticException::test( refused,
            "[ABCShadow] Vectors of different sizes should be refused." );
        geode::Logger::info( "--> SUCCESS!" );
    }

    bool is_close( double value, double expected )
    {
        constexpr double relative_tolerance{ 1e-12 };
        return std::fabs( value - expected )
               <= relative_tolerance * std::fabs( expected );
    }

    bool calibration_refused( const std::vector< double >& covariance,
        geode::index_t shadow_steps,
        double step_scale )
    {
        try
        {
            const auto result =
                geode::calibrate_deltas( covariance, shadow_steps,
                    geode::ShadowProposal::all_coordinates, step_scale );
            geode_unused( result );
            return false;
        }
        catch( const geode::OpenGeodeException& )
        {
            return true;
        }
    }

    void test_calibrate_values()
    {
        geode::Logger::info( "TEST - CALIBRATE DELTAS VALUES" );
        // NOLINTBEGIN(*-magic-numbers)
        const auto one = geode::calibrate_deltas(
            { 50. }, 100, geode::ShadowProposal::all_coordinates, 0.2 );
        geode::OpenGeodeStochasticStochasticException::test(
            one.deltas.size() == 1
                && is_close( one.deltas[0], std::sqrt( 2.4 / 5000. ) )
                && is_close( one.effective_step_scale, 0.2 ),
            "[ABCShadow] Wrong calibrated delta: ", one.deltas[0] );
        const auto uncorrelated = geode::calibrate_deltas( { 50., 0., 0., 50. },
            100, geode::ShadowProposal::one_coordinate, 0.2 );
        geode::OpenGeodeStochasticStochasticException::test(
            is_close( uncorrelated.deltas[0],
                std::sqrt( 2.4 / 5000. ) * std::sqrt( 2. ) )
                && is_close( uncorrelated.deltas[1], uncorrelated.deltas[0] ),
            "[ABCShadow] One coordinate mode: each coordinate gets m / K "
            "proposals." );
        // rho = 0.9: Gershgorin bound 1.9 on the largest eigenvalue
        const auto correlated = geode::calibrate_deltas( { 50., 45., 45., 50. },
            100, geode::ShadowProposal::all_coordinates, 0.2 );
        geode::OpenGeodeStochasticStochasticException::test(
            is_close( correlated.effective_step_scale, 0.2 / 1.9 )
                && is_close( correlated.deltas[0],
                    std::sqrt( 12. * 0.2 / 1.9 / ( 100. * 50. ) ) ),
            "[ABCShadow] Wrong effective step scale with correlated "
            "statistics: ",
            correlated.effective_step_scale );
        // m / K is not an integer division
        const auto odd = geode::calibrate_deltas( { 50., 0., 0., 50. }, 3,
            geode::ShadowProposal::one_coordinate, 0.2 );
        geode::OpenGeodeStochasticStochasticException::test(
            is_close( odd.deltas[0], std::sqrt( 12. * 0.2 / ( 1.5 * 50. ) ) ),
            "[ABCShadow] m / K should be computed in double." );
        geode::OpenGeodeStochasticStochasticException::test(
            calibration_refused( { 0. }, 100, 0.2 )
                && calibration_refused( { 50. }, 100, 0. )
                && calibration_refused( { 50., 0., 0. }, 100, 0.2 )
                && calibration_refused( { 50. }, 0, 0.2 )
                // a tiny positive variance would give an infinite step
                && calibration_refused( { 1e-320 }, 100, 0.2 ),
            "[ABCShadow] A zero variance, a zero step scale, a covariance "
            "that is not square or no proposal should be refused." );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    // Synthetic exponential family without simulation: t ~ N( P theta, P ),
    // P the Fisher information. With a flat prior, the posterior given t_obs
    // is N( t_obs / P, 1 / P ).
    constexpr double FISHER{ 50. };
    constexpr double OBSERVED{ 25. };
    constexpr geode::index_t SHADOW_STEPS{ 100 };

    Moments gaussian_chain( double delta, geode::index_t seed )
    {
        geode::RandomEngine engine;
        engine.set_seed( seed );
        // NOLINTBEGIN(*-magic-numbers)
        const std::vector< geode::ShadowParameter > parameters{ { -5., 5.,
            delta } };
        std::vector< double > thetas{ OBSERVED / FISHER };
        std::vector< double > records;
        constexpr geode::index_t burn_in{ 200 };
        constexpr geode::index_t iterations{ 4000 };
        for( const auto iteration : geode::Range{ burn_in + iterations } )
        {
            geode::Gaussian statistic_law;
            statistic_law.mean = FISHER * thetas[0];
            statistic_law.standard_deviation = std::sqrt( FISHER );
            const auto statistic = engine.sample_gaussian( statistic_law );
            const auto result = geode::shadow_step( absl::MakeSpan( thetas ),
                { OBSERVED - statistic }, parameters,
                geode::ShadowProposal::all_coordinates, SHADOW_STEPS, engine );
            geode_unused( result );
            if( iteration >= burn_in )
            {
                records.push_back( thetas[0] );
            }
        }
        // NOLINTEND(*-magic-numbers)
        return sample_moments( records );
    }

    void test_calibrated_gaussian_posterior()
    {
        geode::Logger::info( "TEST - CALIBRATED DELTA GAUSSIAN POSTERIOR" );
        // NOLINTBEGIN(*-magic-numbers)
        const auto calibration = geode::calibrate_deltas( { FISHER },
            SHADOW_STEPS, geode::ShadowProposal::all_coordinates, 0.2 );
        const auto delta = calibration.deltas[0];
        const auto mean = OBSERVED / FISHER;
        const auto sigma = 1. / std::sqrt( FISHER );
        // h.P = 0.2: autocorrelation 1 - hP / 2 = 0.9, effective sample size
        // ~ 4000 * 0.1 / 1.9 ~ 210, standard error of the mean ~ 0.07 sigma;
        // standard deviation inflated to first order by
        // sqrt( ( 1 + hP / 4 ) / ( 1 - hP / 4 ) ) ~ 1.05 (1.07 measured on 30
        // seeds, from 1.02 to 1.16).
        const auto calibrated = gaussian_chain( delta, 6 );
        const auto ratio = std::sqrt( calibrated.variance ) / sigma;
        geode::Logger::info( "calibrated delta ", delta, ": mean ",
            calibrated.mean, " (posterior ", mean, "), sd / sigma ", ratio );
        geode::OpenGeodeStochasticStochasticException::test(
            std::fabs( calibrated.mean - mean ) < 0.25 * sigma
                && std::fabs( ratio - 1. ) < 0.2,
            "[ABCShadow] The calibrated delta should sample the posterior." );
        // h.P = 2: the inflation of the standard deviation shows (1.57
        // measured, 1.73 to first order)
        const auto inflated = gaussian_chain( delta * std::sqrt( 10. ), 7 );
        const auto inflated_ratio = std::sqrt( inflated.variance ) / sigma;
        geode::Logger::info(
            "delta x sqrt( 10 ): sd / sigma ", inflated_ratio );
        geode::OpenGeodeStochasticStochasticException::test(
            inflated_ratio > 1.3, "[ABCShadow] With h.P = 2, the standard "
                                  "deviation should be inflated." );
        // delta x 25: the drift saturates at m delta / 8 and the chain
        // bounces on the box
        const auto saturated = gaussian_chain( delta * 25., 8 );
        const auto saturated_ratio = std::sqrt( saturated.variance ) / sigma;
        geode::Logger::info( "delta x 25: sd / sigma ", saturated_ratio );
        geode::OpenGeodeStochasticStochasticException::test(
            saturated_ratio > 3., "[ABCShadow] With a much too large delta, "
                                  "the chain should not sample the "
                                  "posterior." );
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        test_stationary_law_1d();
        test_all_coordinates_2d();
        test_counts();
        test_stays_in_box();
        test_replay();
        test_size_mismatch();
        test_calibrate_values();
        test_calibrated_gaussian_posterior();
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
