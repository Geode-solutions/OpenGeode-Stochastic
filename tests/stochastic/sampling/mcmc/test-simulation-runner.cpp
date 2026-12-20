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

#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/time/time.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/progress_logger.hpp>
#include <geode/basic/progress_logger_client.hpp>
#include <geode/basic/progress_logger_manager.hpp>
#include <geode/basic/progress_operation.hpp>
#include <geode/basic/uuid.hpp>

#include <geode/geometry/point.hpp>

#include <geode/stochastic/applications/poisson_process.hpp>
#include <geode/stochastic/sampling/mcmc/simulation_runner.hpp>

namespace
{
    constexpr double DOMAIN_SIZE{ 10. };
    constexpr auto TEST_OPERATION = "Test operation";
    constexpr auto SIMULATION_LOGGER = "Running stochastic simulation";

    class RecordingClient : public geode::ProgressLoggerClient
    {
    public:
        static std::vector< geode::ProgressOperation > take()
        {
            const std::lock_guard< std::mutex > locking{ mutex() };
            auto result = std::move( operations() );
            operations().clear();
            return result;
        }

        static std::vector< geode::uuid > take_failed()
        {
            const std::lock_guard< std::mutex > locking{ mutex() };
            auto result = std::move( failed_loggers() );
            failed_loggers().clear();
            return result;
        }

    private:
        static std::vector< geode::uuid >& failed_loggers()
        {
            static std::vector< geode::uuid > loggers;
            return loggers;
        }

        static std::mutex& mutex()
        {
            static std::mutex mutex;
            return mutex;
        }

        static std::vector< geode::ProgressOperation >& operations()
        {
            static std::vector< geode::ProgressOperation > operations;
            return operations;
        }

        void start( const geode::uuid& /*progress_logger_id*/,
            geode::Logger::LEVEL /*level*/,
            const std::string& /*message*/,
            geode::index_t /*nb_steps*/ ) override
        {
        }

        void update( const geode::uuid& /*progress_logger_id*/,
            geode::Logger::LEVEL /*level*/,
            geode::index_t /*current_step*/,
            geode::index_t /*nb_steps*/ ) override
        {
        }

        void completed( const geode::uuid& /*progress_logger_id*/,
            geode::Logger::LEVEL /*level*/ ) override
        {
        }

        void failed( const geode::uuid& progress_logger_id,
            geode::Logger::LEVEL /*level*/ ) override
        {
            const std::lock_guard< std::mutex > locking{ mutex() };
            failed_loggers().push_back( progress_logger_id );
        }

        void operation_update(
            const geode::ProgressOperation& operation ) override
        {
            const std::lock_guard< std::mutex > locking{ mutex() };
            operations().push_back( operation );
        }
    };

    // Sends every operation update while alive, and forgets the updates
    // recorded before it
    class EveryOperationEvent
    {
    public:
        EveryOperationEvent()
        {
            geode::ProgressLoggerManager::set_operation_refresh_interval(
                absl::ZeroDuration() );
            RecordingClient::take();
            RecordingClient::take_failed();
        }

        ~EveryOperationEvent()
        {
            geode::ProgressLoggerManager::set_operation_refresh_interval(
                absl::Seconds( 1 ) );
        }

        EveryOperationEvent( const EveryOperationEvent& ) = delete;
        EveryOperationEvent& operator=( const EveryOperationEvent& ) = delete;
        EveryOperationEvent( EveryOperationEvent&& ) = delete;
        EveryOperationEvent& operator=( EveryOperationEvent&& ) = delete;
    };

    geode::SimulationRunner< geode::Point2D > poisson_runner()
    {
        geode::SpatialDomainConfig< 2 > domain;
        domain.min_point = geode::Point2D{ { 0., 0. } };
        domain.max_point = geode::Point2D{ { DOMAIN_SIZE, DOMAIN_SIZE } };
        domain.buffer_size = 0.;
        geode::PoissonProcessBuilder< geode::Point2D > poisson;
        poisson.set_domain( domain );
        // NOLINTNEXTLINE(*-magic-numbers)
        [[maybe_unused]] auto& set = poisson.add_set( "points", 0.5, 50. );
        return geode::SimulationRunner< geode::Point2D >{
            poisson.build_simulation_context()
        };
    }

    // True if the snapshot lists the simulation logger with at least one
    // active child
    bool lists_simulation_with_child(
        const geode::ProgressOperation& operation )
    {
        const auto simulation = absl::c_find_if(
            operation.loggers, []( const geode::ProgressNode& node ) {
                return node.message == SIMULATION_LOGGER;
            } );
        if( simulation == operation.loggers.end() )
        {
            return false;
        }
        return absl::c_any_of( operation.loggers,
            [&simulation]( const geode::ProgressNode& node ) {
                return node.parent == simulation->id;
            } );
    }

    /*
     * Runs the simulation under a root opened by the test, as a host would,
     * then checks that the updates belong to this single operation, with a
     * running snapshot listing the simulation logger and one of its
     * children (when realizations are run), no failed logger and a
     * completed update with fraction 1.
     */
    void check_simulation_progress(
        const geode::SimulationConfigurator& config )
    {
        geode::RandomEngine engine;
        engine.set_seed( "@simulation-runner-progress@" );
        auto runner = poisson_runner();
        const EveryOperationEvent every_event;
        {
            geode::ProgressLogger operation{ geode::ProgressLogger::root,
                geode::Logger::LEVEL::info, TEST_OPERATION, 1 };
            [[maybe_unused]] const auto tracker = runner.run( engine, config );
            operation.increment();
        }
        const auto operations = RecordingClient::take();
        geode::OpenGeodeStochasticStochasticException::test(
            RecordingClient::take_failed().empty(),
            "[Test] Simulation should not end any logger as failed" );
        geode::OpenGeodeStochasticStochasticException::test(
            !operations.empty(), "[Test] No operation update" );
        const auto& operation_id = operations.front().id;
        geode::OpenGeodeStochasticStochasticException::test(
            absl::c_all_of( operations,
                [&operation_id]( const geode::ProgressOperation& operation ) {
                    return operation.id == operation_id;
                } ),
            "[Test] Simulation should report in the test operation only" );
        if( config.realizations > 0 )
        {
            geode::OpenGeodeStochasticStochasticException::test(
                absl::c_any_of( operations,
                    []( const geode::ProgressOperation& operation ) {
                        return operation.status
                                   == geode::PROGRESS_STATUS::running
                               && lists_simulation_with_child( operation );
                    } ),
                "[Test] Progress operation should list the simulation "
                "logger with a child" );
        }
        geode::OpenGeodeStochasticStochasticException::test(
            absl::c_any_of( operations,
                []( const geode::ProgressOperation& operation ) {
                    return operation.status == geode::PROGRESS_STATUS::completed
                           && operation.fraction == 1.;
                } ),
            "[Test] Progress operation should complete with fraction 1" );
    }

    void test_simulation_progress()
    {
        geode::Logger::info( "TEST - SIMULATION RUNNER PROGRESS" );
        geode::SimulationConfigurator config;
        // NOLINTBEGIN(*-magic-numbers)
        config.realizations = 50;
        config.metropolis_hastings_steps = 100;
        config.burn_in_steps = 100;
        // NOLINTEND(*-magic-numbers)
        check_simulation_progress( config );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_skipped_phases_progress()
    {
        geode::Logger::info( "TEST - SIMULATION RUNNER SKIPPED PHASES" );
        geode::SimulationConfigurator config;
        config.realizations = 0;
        config.burn_in_steps = 0;
        check_simulation_progress( config );
        geode::Logger::info( "--> SUCCESS!" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        geode::ProgressLoggerManager::register_client(
            std::make_unique< RecordingClient >() );
        test_simulation_progress();
        test_skipped_phases_progress();
        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
