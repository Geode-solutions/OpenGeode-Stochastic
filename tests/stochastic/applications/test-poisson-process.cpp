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
#include <geode/geometry/point.hpp>

#include <geode/stochastic/applications/poisson_process.hpp>

#include <geode/stochastic/inference/statistics_tools.hpp>

#include <geode/stochastic/sampling/mcmc/simulation_runner.hpp>

namespace
{

    void test_single_type_poisson()
    {
        geode::Logger::info( "TEST - MH SINGLE TYPE POISSON" );

        geode::RandomEngine engine;
        engine.set_seed( "@mh-test-single-POISSON@" );

        // NOLINTBEGIN(*-magic-numbers)
        std::array< double, 4 > birth_ratio{ 0.1, 0.5, 2., 4. };
        std::array< double, 4 > change_ratio{ 0., 1., 1., 0. };

        for( const auto config : geode::Range{ birth_ratio.size() } )
        {
            geode::SpatialDomainConfig< 2 > domain;
            domain.min_point = geode::Point2D{ { 0, 0 } };
            domain.max_point = geode::Point2D{ { 10, 10 } };
            domain.buffer_size = 0.;

            geode::PoissonProcessBuilder< geode::Point2D > poisson;
            poisson.set_domain( domain );

            auto& set_config = poisson.add_set( "set_A", 0.3, 30 );
            set_config.dynamics.birth_ratio = birth_ratio[config];
            set_config.dynamics.death_ratio = 1.0;
            set_config.dynamics.change_ratio = change_ratio[config];

            geode::SimulationRunner< geode::Point2D > runner{
                poisson.build_simulation_context()
            };

            // run simulation
            geode::SimulationConfigurator sim_config;
            sim_config.realizations = 2000;
            sim_config.metropolis_hastings_steps = 100;
            sim_config.burn_in_steps = 1000;

            geode::SimulationPrinterConfigurator printer_config;
            printer_config.output_folder =
                absl::StrCat( printer_config.output_folder,
                    "/sim_point_poisson_test_", config );
            sim_config.printer = printer_config;

            auto statistic_tracker = runner.run( engine, sim_config );
            geode::TargetStatistics target_stats{ runner.model(),
                poisson.expected_statistics() };
            geode::statistics::validate( statistic_tracker, target_stats );
        }
        // NOLINTEND(*-magic-numbers)

        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_poisson_with_fixed_objects()
    {
        geode::Logger::info( "TEST - MH POISSON WITH FIXED OBJECTS" );

        geode::RandomEngine engine;
        engine.set_seed( "@mh-test-POISSON-fixed@" );

        // NOLINTBEGIN(*-magic-numbers)
        geode::SpatialDomainConfig< 2 > domain;
        domain.min_point = geode::Point2D{ { 0, 0 } };
        domain.max_point = geode::Point2D{ { 10, 10 } };
        domain.buffer_size = 0.;

        // The fixed objects do not change the law of the free ones: the
        // statistic (free and fixed objects in the domain) has a mean of
        // lambda * |D| + nb_fixed.
        constexpr double lambda{ 0.3 };
        constexpr geode::index_t nb_fixed{ 20 };
        geode::PoissonProcessBuilder< geode::Point2D > poisson;
        poisson.set_domain( domain );
        auto& set_config =
            poisson.add_set( "set_A", lambda, lambda * 100. + nb_fixed );
        for( const auto i : geode::Range{ 5 } )
        {
            for( const auto j : geode::Range{ 4 } )
            {
                set_config.fixed_objects.emplace_back(
                    geode::Point2D{ { 1. + 2. * i, 1. + 2.5 * j } } );
            }
        }

        geode::SimulationRunner< geode::Point2D > runner{
            poisson.build_simulation_context()
        };

        geode::SimulationConfigurator sim_config;
        sim_config.realizations = 2000;
        sim_config.metropolis_hastings_steps = 100;
        sim_config.burn_in_steps = 1000;
        // NOLINTEND(*-magic-numbers)

        geode::SimulationPrinterConfigurator printer_config;
        printer_config.output_folder = absl::StrCat(
            printer_config.output_folder, "/sim_point_poisson_fixed_test" );
        sim_config.printer = printer_config;

        auto statistic_tracker = runner.run( engine, sim_config );
        geode::TargetStatistics target_stats{ runner.model(),
            poisson.expected_statistics() };
        for( const auto& term_uuid : target_stats.active_terms() )
        {
            geode::Logger::info(
                "Mean statistic: ", statistic_tracker.mean( term_uuid ),
                " (target: ", target_stats.target( term_uuid ), ")" );
        }
        geode::statistics::validate( statistic_tracker, target_stats );

        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_multitype_poisson()
    {
        geode::Logger::info( "TEST - MH MULTITYPE POISSON" );

        geode::RandomEngine engine;
        engine.set_seed( "@mh-test-POISSON-multi@" );

        // NOLINTBEGIN(*-magic-numbers)
        geode::SpatialDomainConfig< 2 > domain;
        domain.min_point = geode::Point2D{ { 0, 0 } };
        domain.max_point = geode::Point2D{ { 10, 10 } };
        domain.buffer_size = 0.;

        geode::PoissonProcessBuilder< geode::Point2D > poisson;
        poisson.set_domain( domain );

        auto& set_config = poisson.add_set( "set01", 0.1, 10 );
        geode_unused( set_config );

        auto& set_config_02 = poisson.add_set( "set02", 0.4, 40 );
        geode_unused( set_config_02 );

        auto& set_config_03 = poisson.add_set( "set03", 0.3, 30 );
        geode_unused( set_config_03 );

        geode::SimulationRunner< geode::Point2D > runner{
            poisson.build_simulation_context()
        };

        // run simulation
        geode::SimulationConfigurator sim_config;
        sim_config.realizations = 2000;
        sim_config.metropolis_hastings_steps = 100;
        sim_config.burn_in_steps = 1000;
        // NOLINTEND(*-magic-numbers)

        geode::SimulationPrinterConfigurator printer_config;
        printer_config.output_folder = absl::StrCat(
            printer_config.output_folder, "/sim_point_multitype_poisson_test" );
        sim_config.printer = printer_config;

        auto statistic_tracker = runner.run( engine, sim_config );
        geode::TargetStatistics target_stats{ runner.model(),
            poisson.expected_statistics() };
        geode::statistics::validate( statistic_tracker, target_stats );

        geode::Logger::info( "--> SUCCESS!" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::debug );
        test_single_type_poisson();
        test_poisson_with_fixed_objects();
        test_multitype_poisson();
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}