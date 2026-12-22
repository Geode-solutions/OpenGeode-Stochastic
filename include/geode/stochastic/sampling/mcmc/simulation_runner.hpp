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

#include <geode/basic/progress_logger.hpp>

#include <geode/stochastic/common.hpp>
#include <geode/stochastic/sampling/mcmc/helpers/simulation_printer.hpp>

#include <geode/stochastic/sampling/mcmc/helpers/simulation_context.hpp>

#include <absl/strings/str_join.h>
namespace geode
{
    namespace detail
    {
        // NOLINTBEGIN(*-magic-numbers)
        constexpr index_t DEFAULT_REALIZATIONS{ 1000 };
        constexpr index_t DEFAULT_SIMULATION_STEPS{ 1000 };
        constexpr index_t DEFAULT_BURN_IN_STEPS{ 1000 };
        // NOLINTEND(*-magic-numbers)
    } // namespace detail

    /*!
     * Parameters of a simulation: after the burn-in steps, each of the
     * realizations is the state reached after the given number of
     * Metropolis-Hastings steps from the previous one.
     */
    struct SimulationConfigurator
    {
        /*!
         * Number of realizations to generate.
         */
        index_t realizations{ detail::DEFAULT_REALIZATIONS };
        /*!
         * Number of Metropolis-Hastings steps before each realization.
         */
        index_t metropolis_hastings_steps{ detail::DEFAULT_SIMULATION_STEPS };
        /*!
         * Number of burn-in steps before the first realization.
         */
        index_t burn_in_steps{ detail::DEFAULT_BURN_IN_STEPS };

        /*!
         * SimulationPrinterConfigurator of the output files, std::nullopt (the
         * default) to write nothing.
         */
        std::optional< SimulationPrinterConfigurator > printer{ std::nullopt };

        /*!
         * Return a readable description of the configuration.
         */
        [[nodiscard]] std::string string() const
        {
            auto message = absl::StrCat( "SimulationConfigurator: " );
            absl::StrAppend( &message, "\n\t --> ", realizations,
                " metropolis-hastings realizations" );
            absl::StrAppend( &message, "\n\t --> ", metropolis_hastings_steps,
                " metropolis-hastings steps" );
            absl::StrAppend(
                &message, "\n\t --> ", burn_in_steps, " burnin steps" );
            if( printer.has_value() )
            {
                absl::StrAppend( &message, "\n\t --> Simulation Printer: \n",
                    printer.value().string() );
            }
            return message;
        }
    };

    /*!
     * Metropolis-Hastings simulation of object sets, from the SimulationContext
     * given to its constructor.
     */
    template < typename ObjectType >
    class SimulationRunner
    {
        OPENGEODE_DISABLE_COPY( SimulationRunner );

    public:
        SimulationRunner() = delete;

        SimulationRunner( SimulationRunner&& ) noexcept = default;
        SimulationRunner& operator=( SimulationRunner&& ) noexcept = default;

        explicit SimulationRunner( SimulationContext< ObjectType >&& context )
            : context_( std::move( context ) )
        {
        }
        virtual ~SimulationRunner() = default;

        /*!
         * Run the given number of Metropolis-Hastings steps from the current
         * state and return the object sets, which the runner keeps (they change
         * at the next run).
         */
        [[nodiscard]] const ObjectSets< ObjectType >& run(
            RandomEngine& engine, const index_t steps )
        {
            context_.mh_sampler->walk( *context_.object_sets, engine, steps );
            return *context_.object_sets;
        }

        /*!
         * Run the simulation (burn-in, then the realizations) from the current
         * state, writing the files of config.printer if any, and return the
         * StatisticsTracker of the realizations, which refers to the model of
         * the runner.
         * @exception OpenGeodeException if config.printer prints the
         * realizations with a realisations_print_frequency of 0, or an output
         * file cannot be opened (data error)
         */
        [[nodiscard]] StatisticsTracker< ObjectType > run(
            RandomEngine& engine, const SimulationConfigurator& config )
        {
            // One step per phase: burn-in, then realizations
            ProgressLogger progress{ Logger::LEVEL::debug,
                "Running stochastic simulation", 2 };
            if( config.burn_in_steps > 0 )
            {
                context_.mh_sampler->walk(
                    *context_.object_sets, engine, config.burn_in_steps );
            }
            progress.increment();

            // Initialize monitoring
            StatisticsTracker< ObjectType > stats_monitor( *context_.model );
            std::unique_ptr< SimulationPrinter< ObjectType > > printer;

            if( config.printer.has_value() )
            {
                printer = std::make_unique< SimulationPrinter< ObjectType > >(
                    *context_.model, config.printer.value() );
            }

            {
                ProgressLogger realizations_progress{ Logger::LEVEL::trace,
                    "Simulating realizations", config.realizations };
                for( const auto realization : Range{ config.realizations } )
                {
                    context_.mh_sampler->walk( *context_.object_sets, engine,
                        config.metropolis_hastings_steps );

                    const auto stats = context_.model->observed_statistics(
                        *context_.object_sets );
                    stats_monitor.add_realization( stats );

                    if( printer )
                    {
                        printer->print_statistics( stats );
                        printer->print_object_sets(
                            *context_.object_sets, realization );
                    }
                    realizations_progress.increment();
                }
            }

            if( printer )
            {
                printer->print_statistics_summary( stats_monitor );
            }
            progress.increment();

            return stats_monitor;
        }

        /*!
         * Return the current state of the object sets (the last realization
         * after a run); it changes at the next run.
         */
        [[nodiscard]] const ObjectSets< ObjectType >& state_realization() const
        {
            return *context_.object_sets;
        }

        [[nodiscard]] const Model< ObjectType >& model() const
        {
            return *context_.model;
        }

    private:
        SimulationContext< ObjectType > context_;
    };
} // namespace geode