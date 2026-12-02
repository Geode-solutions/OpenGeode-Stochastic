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

#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include <absl/container/flat_hash_set.h>
#include <absl/types/span.h>

#include <geode/basic/range.hpp>

#include <geode/stochastic/common.hpp>
#include <geode/stochastic/sampling/mcmc/helpers/simulation_context.hpp>

/*!
 * ABC shadow: approximate Bayesian computation of the parameters theta of a
 * Gibbs model U(x) = -sum_i theta_i s_i(x), from statistics t_obs observed on
 * a pattern (Stoica et al., 2017).
 *
 * The outer chain simulates a pattern y at the current theta, computes its
 * statistics t_y, and moves theta by a shadow chain: a Metropolis chain on
 * theta whose acceptance ratio, the ratio of the likelihoods of the data and
 * of y, is exp( < theta' - theta, t_obs - t_y > ) and needs no normalizing
 * constant. The shadow chain only approximates the ideal chain: see
 * calibrate_deltas for the choice of its step.
 *
 * Stoica RS, Philippe A, Gregori P, Mateu J (2017) ABC Shadow algorithm: a
 * tool for statistical analysis of spatial patterns. Statistics and Computing
 * 27:1225-1238. https://doi.org/10.1007/s11222-016-9682-x
 * See docs/statistics.md for the statistics and the tuning.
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
    /// Steps of the shadow chain calibrated by calibrate_deltas.
    struct DeltaCalibrationResult
    {
        /// one step per parameter
        std::vector< double > deltas;
        /// step_scale divided by the Gershgorin bound of the correlations
        double effective_step_scale{ 0 };
    };

    /*!
     * Steps of the shadow chain from the covariance of the statistics.
     *
     * t_y is frozen during the shadow chain: over m proposals of step delta
     * on a coordinate, theta drifts on average by ( h / 2 ) ( t_obs - t_y )
     * with h = m delta^2 / 12, plus a noise of variance h. As
     * t_obs - t_y ~ -P ( theta - theta* ), P ~ Cov( t ) the Fisher information,
     * the outer chain is an unadjusted Langevin chain: stable only if h.P < 4,
     * and close to the posterior for h.P ~ 0.1 - 0.2 (variance inflated by
     * ( 1 + hP / 4 ) / ( 1 - hP / 4 ), to first order only: 1.57 measured
     * against 1.73 predicted at h.P = 2). This holds if delta |t_obs - t_y| is
     * small (shadow acceptance close to 1, not a Metropolis target such as
     * 0.3) and if the outer simulations decorrelate t_y.
     *
     * delta_i = sqrt( 12 s_eff / ( m_i Cov_ii ) ), with m_i = m / K (as a
     * double) in one_coordinate mode, m in all_coordinates mode, and
     * s_eff = step_scale / max_i sum_j |Corr_ij|, a Gershgorin bound on the
     * largest eigenvalue of the correlation matrix (1 without correlation,
     * 1 + |rho| for two statistics): the most informative direction keeps
     * h.P <= step_scale. The least informative one mixes slowly when the
     * statistics are strongly correlated.
     * @param[in] covariance Cov( t ), K x K, row-major (Cov( t_i, t_j ) at
     * i * K + j)
     * @param[in] shadow_steps m, the number of proposals of a shadow chain
     * @param[in] proposal one or all coordinates per proposal
     * @param[in] step_scale h.P aimed at, e.g. 0.2
     * @exception OpenGeodeException (data) if the covariance is not square,
     * a variance is not positive or too small for a finite step, step_scale
     * is not positive or m is zero
     */
    [[nodiscard]] DeltaCalibrationResult opengeode_stochastic_stochastic_api
        calibrate_deltas( absl::Span< const double > covariance,
            index_t shadow_steps,
            ShadowProposal proposal,
            double step_scale );
    /// One inferred parameter: the term, its observed statistic and,
    /// optionally, its prior box and step.
    struct AbcParameterConfig
    {
        /// name of the term in the model (e.g. "<set>_density")
        std::string term_name;
        /// t_obs: the statistic of the term measured on the data (see
        /// Model::observed_statistics), non negative
        double observed_statistic{ 0 };
        /// lower bound of the uniform prior on theta; -infinity by default (a
        /// flat prior on theta, log-uniform on gamma). Required if the
        /// observed statistic is 0: the data then push theta to -infinity
        /// (they suggest a hard-core) and only this bound regularizes.
        std::optional< double > theta_min;
        /// upper bound of the prior; by default the integrability bound of the
        /// term (Model::theta_bounds), which it cannot exceed
        std::optional< double > theta_max;
        /// step of the shadow chain; calibrated by default (see
        /// calibrate_deltas). Give all the deltas or none.
        std::optional< double > delta;
    };

    /// Calibration of the steps, used when no delta is given.
    struct DeltaCalibration
    {
        /// simulations at the starting theta to estimate Cov( t ); at least
        /// 30 (with very few, the variance can be underestimated a thousand
        /// times, and the chain made unstable)
        index_t iterations{ 100 };
        /// h.P aimed at (see calibrate_deltas)
        double step_scale{ 0.2 };
    };

    /// Configuration of run_abc_shadow.
    struct AbcShadowConfig
    {
        /// the inferred terms, at least one; the others keep their parameters
        std::vector< AbcParameterConfig > parameters;
        /// iterations of the outer chain, one trace line each
        index_t outer_iterations{ 0 };
        /// m: proposals of each shadow chain
        index_t shadow_steps{ 0 };
        /// Metropolis-Hastings steps between two outer iterations: enough to
        /// decorrelate t_y (see the lag 1 correlations of the trace)
        index_t mh_steps{ 0 };
        /// Metropolis-Hastings steps before the calibration and the chain
        index_t burn_in_steps{ 0 };
        /// one coordinate per proposal (default) or all of them
        ShadowProposal proposal{ ShadowProposal::one_coordinate };
        /// used only when no delta is given
        DeltaCalibration calibration;
    };

    /// Result of run_abc_shadow, in memory.
    struct AbcTrace
    {
        /// inferred terms, in the order of the configuration
        std::vector< std::string > term_names;
        /// theta after each outer iteration
        std::vector< std::vector< double > > thetas;
        /// t_y that guided each outer iteration
        std::vector< std::vector< double > > statistics;
        /// acceptance rate of the shadow chain of each outer iteration
        std::vector< double > acceptance_rates;
        /// steps used, given or calibrated: reusable for another run
        std::vector< double > deltas;
        /// Cov( t ) of the calibration, K x K row-major (empty without
        /// calibration)
        std::vector< double > statistic_covariance;
        /// s_eff of the calibration (0 without calibration)
        double effective_step_scale{ 0 };
        /// lag 1 correlation of t_y during the calibration, per statistic:
        /// above 0.5, mh_steps is too small (empty without calibration)
        std::vector< double > statistic_lag_correlations;
        /// h.P estimated after the run, per parameter: h = m_i delta_i^2 / 12
        /// and P ~ Var( t_y ) / 2 over the trace (t_y varies with the
        /// simulation noise, P, and with theta, about P). About 0.2 when
        /// delta is well calibrated; above 1, delta is too large (posterior
        /// inflated); below 0.02, too small (slow chain): a warning is logged,
        /// rerun (it recalibrates at the last theta) or give the deltas
        std::vector< double > estimated_step_scales;
    };

    namespace detail
    {
        struct AbcSetup
        {
            std::vector< index_t > terms;
            std::vector< ShadowParameter > parameters;
            std::vector< double > observed;
            bool calibrate{ false };
        };

        template < typename ObjectType >
        AbcSetup check_abc_config(
            const SimulationContext< ObjectType >& context,
            const AbcShadowConfig& config )
        {
            constexpr auto infinity = std::numeric_limits< double >::infinity();
            OpenGeodeStochasticStochasticException::check_exception(
                !config.parameters.empty(), nullptr,
                OpenGeodeException::TYPE::data,
                "[ABCShadow] There is no parameter to infer." );
            const auto& model = *context.model;
            const auto names = model.term_names();
            const auto bounds = model.theta_bounds();
            const auto thetas = model.thetas();
            AbcSetup setup;
            absl::flat_hash_set< index_t > seen;
            index_t nb_deltas{ 0 };
            for( const auto& parameter : config.parameters )
            {
                const auto& name = parameter.term_name;
                index_t term{ 0 };
                while( term < names.size() && names[term] != name )
                {
                    term++;
                }
                OpenGeodeStochasticStochasticException::check_exception(
                    term < names.size(), nullptr,
                    OpenGeodeException::TYPE::data,
                    "[ABCShadow] Unknown term '", name, "'." );
                OpenGeodeStochasticStochasticException::check_exception(
                    seen.insert( term ).second, nullptr,
                    OpenGeodeException::TYPE::data, "[ABCShadow] Term '", name,
                    "' is given twice." );
                OpenGeodeStochasticStochasticException::check_exception(
                    !model.terms().energy_terms()[term]->is_hard_core(),
                    nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] Term '", name,
                    "' is a hard-core: its parameter cannot be inferred." );
                const auto observed = parameter.observed_statistic;
                OpenGeodeStochasticStochasticException::check_exception(
                    observed >= 0. && std::isfinite( observed ), nullptr,
                    OpenGeodeException::TYPE::data, "[ABCShadow] Term '", name,
                    "': the observed statistic ", observed,
                    " is negative or not finite (the statistics are non "
                    "negative)." );
                const auto theta_max =
                    parameter.theta_max.value_or( bounds[term].max );
                OpenGeodeStochasticStochasticException::check_exception(
                    theta_max <= bounds[term].max, nullptr,
                    OpenGeodeException::TYPE::data, "[ABCShadow] Term '", name,
                    "': theta_max = ", theta_max, " is above the bound ",
                    bounds[term].max,
                    " of the term: an attraction that is not integrable (see "
                    "Model::theta_bounds)." );
                OpenGeodeStochasticStochasticException::check_exception(
                    observed > 0.
                        || ( parameter.theta_min
                             && std::isfinite( *parameter.theta_min ) ),
                    nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] Term '", name,
                    "': nothing observed (statistic 0): the data suggest a "
                    "hard-core and push theta to -infinity; give a finite "
                    "theta_min, the lower bound that regularizes." );
                const auto theta_min =
                    parameter.theta_min.value_or( -infinity );
                OpenGeodeStochasticStochasticException::check_exception(
                    theta_min < theta_max && theta_min < infinity
                        && theta_max > -infinity,
                    nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] Term '", name, "': theta_min = ", theta_min,
                    " should be below theta_max = ", theta_max, "." );
                OpenGeodeStochasticStochasticException::check_exception(
                    thetas[term] >= theta_min && thetas[term] <= theta_max,
                    nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] Term '", name, "': the starting theta ",
                    thetas[term],
                    " of the model is outside the box [theta_min = ", theta_min,
                    ", theta_max = ", theta_max, "]." );
                if( parameter.delta )
                {
                    nb_deltas++;
                    OpenGeodeStochasticStochasticException::check_exception(
                        *parameter.delta > 0.
                            && std::isfinite( *parameter.delta ),
                        nullptr, OpenGeodeException::TYPE::data,
                        "[ABCShadow] Term '", name,
                        "': delta = ", *parameter.delta,
                        " should be positive and finite." );
                }
                setup.terms.push_back( term );
                setup.parameters.push_back(
                    { theta_min, theta_max, parameter.delta.value_or( 0. ) } );
                setup.observed.push_back( observed );
            }
            OpenGeodeStochasticStochasticException::check_exception(
                nb_deltas == 0 || nb_deltas == config.parameters.size(),
                nullptr, OpenGeodeException::TYPE::data, "[ABCShadow] ",
                nb_deltas, " deltas given for ", config.parameters.size(),
                " parameters: give them for all the parameters or none (then "
                "they are calibrated)." );
            setup.calibrate = nb_deltas == 0;
            OpenGeodeStochasticStochasticException::check_exception(
                config.outer_iterations > 0, nullptr,
                OpenGeodeException::TYPE::data,
                "[ABCShadow] The number of outer iterations should be "
                "positive." );
            OpenGeodeStochasticStochasticException::check_exception(
                config.shadow_steps > 0, nullptr,
                OpenGeodeException::TYPE::data,
                "[ABCShadow] The number of shadow steps should be positive." );
            OpenGeodeStochasticStochasticException::check_exception(
                config.mh_steps > 0, nullptr, OpenGeodeException::TYPE::data,
                "[ABCShadow] The number of Metropolis-Hastings steps per outer "
                "iteration should be positive." );
            if( setup.calibrate )
            {
                constexpr index_t MIN_CALIBRATION_ITERATIONS{ 30 };
                OpenGeodeStochasticStochasticException::check_exception(
                    config.calibration.iterations >= MIN_CALIBRATION_ITERATIONS,
                    nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] The calibration needs at least ",
                    MIN_CALIBRATION_ITERATIONS, " iterations, not ",
                    config.calibration.iterations, "." );
                OpenGeodeStochasticStochasticException::check_exception(
                    config.calibration.step_scale > 0.
                        && std::isfinite( config.calibration.step_scale ),
                    nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] The step scale of the calibration should be "
                    "positive, not ",
                    config.calibration.step_scale, "." );
            }
            const auto& object_sets = *context.object_sets;
            for( const auto& set_name : object_sets.set_names() )
            {
                const auto nb_fixed =
                    object_sets.get_set( object_sets.get_set_uuid( set_name ) )
                        .nb_fixed_objects();
                OpenGeodeStochasticStochasticException::check_exception(
                    nb_fixed == 0, nullptr, OpenGeodeException::TYPE::data,
                    "[ABCShadow] Object set '", set_name, "' has ", nb_fixed,
                    " fixed objects: conditioning by fixed objects needs a "
                    "constant observation rate, not supported yet." );
            }
            return setup;
        }

        template < typename ObjectType >
        std::vector< double > statistics_of_terms(
            const SimulationContext< ObjectType >& context,
            absl::Span< const index_t > terms )
        {
            const auto all =
                context.model->observed_statistics( *context.object_sets );
            std::vector< double > values;
            values.reserve( terms.size() );
            for( const auto term : terms )
            {
                values.push_back( all[term] );
            }
            return values;
        }

        /// Covariance (unbiased, row-major) and lag 1 correlations of the
        /// statistics of successive simulations.
        void opengeode_stochastic_stochastic_api calibration_moments(
            const std::vector< std::vector< double > >& samples,
            AbcTrace& trace );

        /// Fills AbcTrace::estimated_step_scales and warns when delta is
        /// badly calibrated.
        void opengeode_stochastic_stochastic_api estimate_step_scales(
            index_t shadow_steps, ShadowProposal proposal, AbcTrace& trace );
    } // namespace detail

    /*!
     * Infers the parameters of the named terms of the model of a simulation
     * context by the ABC shadow algorithm (Stoica et al., 2017).
     *
     * The configuration is checked first, before any simulation (see
     * AbcParameterConfig: the default box is the integrability domain of the
     * term, and its prior is uniform; the starting theta is the current one
     * of the model). Then:
     * - burn_in_steps Metropolis-Hastings steps;
     * - if no delta is given, calibration: calibration.iterations times
     *   mh_steps steps at the starting theta, fixed, give Cov( t ) and the
     *   steps (calibrate_deltas), frozen afterwards;
     * - outer_iterations times: the model takes theta, mh_steps steps from
     *   the current state give t_y (Model::observed_statistics, in the
     *   domain), and a shadow chain of shadow_steps proposals moves theta
     *   (shadow_step). One trace line per iteration.
     * At the end, AbcTrace::estimated_step_scales checks the steps (a warning
     * if they are badly calibrated), the model carries the last theta of the
     * trace and the context its last state: a second call continues the chain,
     * and recalibrates the steps near the posterior (useful when the starting
     * theta is far from it).
     * The terms not inferred keep their parameters. Object sets with fixed
     * objects are refused until the observation rate is constant.
     * @exception OpenGeodeException (data) for an invalid configuration
     */
    template < typename ObjectType >
    [[nodiscard]] AbcTrace run_abc_shadow(
        SimulationContext< ObjectType >& context,
        const AbcShadowConfig& config,
        RandomEngine& engine )
    {
        auto setup = detail::check_abc_config( context, config );
        auto& model = *context.model;
        auto& state = *context.object_sets;
        const auto nb_parameters = setup.terms.size();
        AbcTrace trace;
        const auto names = model.term_names();
        for( const auto term : setup.terms )
        {
            trace.term_names.push_back( names[term] );
        }
        const auto all_thetas = model.thetas();
        std::vector< double > thetas;
        for( const auto term : setup.terms )
        {
            thetas.push_back( all_thetas[term] );
        }
        if( config.burn_in_steps > 0 )
        {
            context.mh_sampler->walk( state, engine, config.burn_in_steps );
        }
        if( setup.calibrate )
        {
            std::vector< std::vector< double > > samples;
            samples.reserve( config.calibration.iterations );
            for( const auto iteration : Range{ config.calibration.iterations } )
            {
                geode_unused( iteration );
                context.mh_sampler->walk( state, engine, config.mh_steps );
                samples.push_back(
                    detail::statistics_of_terms( context, setup.terms ) );
            }
            detail::calibration_moments( samples, trace );
            const auto calibration = calibrate_deltas(
                trace.statistic_covariance, config.shadow_steps,
                config.proposal, config.calibration.step_scale );
            trace.effective_step_scale = calibration.effective_step_scale;
            for( const auto parameter : Range{ nb_parameters } )
            {
                setup.parameters[parameter].delta =
                    calibration.deltas[parameter];
            }
        }
        for( const auto& parameter : setup.parameters )
        {
            trace.deltas.push_back( parameter.delta );
        }
        trace.thetas.reserve( config.outer_iterations );
        trace.statistics.reserve( config.outer_iterations );
        trace.acceptance_rates.reserve( config.outer_iterations );
        std::vector< double > differences( nb_parameters );
        for( const auto iteration : Range{ config.outer_iterations } )
        {
            geode_unused( iteration );
            for( const auto parameter : Range{ nb_parameters } )
            {
                model.set_theta( setup.terms[parameter], thetas[parameter] );
            }
            context.mh_sampler->walk( state, engine, config.mh_steps );
            auto statistics =
                detail::statistics_of_terms( context, setup.terms );
            for( const auto parameter : Range{ nb_parameters } )
            {
                differences[parameter] =
                    setup.observed[parameter] - statistics[parameter];
            }
            const auto result = shadow_step( absl::MakeSpan( thetas ),
                differences, setup.parameters, config.proposal,
                config.shadow_steps, engine );
            index_t nb_accepted{ 0 };
            index_t nb_proposed{ 0 };
            for( const auto parameter : Range{ nb_parameters } )
            {
                nb_accepted += result.nb_accepted[parameter];
                nb_proposed += result.nb_proposals[parameter];
            }
            trace.acceptance_rates.push_back(
                static_cast< double >( nb_accepted )
                / static_cast< double >( nb_proposed ) );
            trace.thetas.push_back( thetas );
            trace.statistics.push_back( std::move( statistics ) );
        }
        for( const auto parameter : Range{ nb_parameters } )
        {
            model.set_theta( setup.terms[parameter], thetas[parameter] );
        }
        detail::estimate_step_scales(
            config.shadow_steps, config.proposal, trace );
        return trace;
    }
} // namespace geode
