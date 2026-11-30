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
        geode::shadow_step( absl::MakeSpan( first ), differences, parameters,
            geode::ShadowProposal::one_coordinate, 10'000, engine_a );
        geode::shadow_step( absl::MakeSpan( second ), differences, parameters,
            geode::ShadowProposal::one_coordinate, 10'000, engine_b );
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
            geode::shadow_step( absl::MakeSpan( thetas ), { 1. },
                { { -1., 1., 0.5 } }, geode::ShadowProposal::one_coordinate, 10,
                engine );
        }
        catch( const geode::OpenGeodeException& )
        {
            refused = true;
        }
        geode::OpenGeodeStochasticStochasticException::test( refused,
            "[ABCShadow] Vectors of different sizes should be refused." );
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
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
