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

#include <geode/stochastic/applications/observed_intensity.hpp>
#include <geode/stochastic/inference/target_statistics.hpp>
#include <geode/stochastic/sampling/direct/object_set_sampler/segment_set_sampler.hpp>
#include <geode/stochastic/sampling/mcmc/helpers/simulation_context.hpp>
#include <geode/stochastic/sampling/mcmc/simulation_runner.hpp>

namespace geode
{
    using Fracture = OwnerSegment2D;
    using FractureSamplerConfig = ObjectSamplerConfig< Fracture >;
    using FractureSimulationContext = SimulationContext< Fracture >;
    using FractureSimulationRunner = SimulationRunner< Fracture >;

    /*!
     * Builder of a fracture network simulation: a 2D domain, fracture sets
     * (segments) and terms of the model (density, intensity, minimal spacing
     * and X-node interactions). Each term has a statistic, whose expected mean
     * can be given to validate the simulation (see expected_statistics).
     */
    class opengeode_stochastic_stochastic_api FractureProcessBuilder
    {
    public:
        /*!
         * Set the spatial domain (copied); it is checked when the simulation is
         * built.
         */
        void set_domain( const SpatialDomainConfig< 2 >& domain_cfg );

        /*!
         * Add a fracture set with a density term named name + "_p20" (suffixed
         * by _2, _3... if a term already has this name) and return its
         * ObjectSetDefinition, in which the sampling (sampler) and the observed
         * (fixed) fractures (fixed_objects) are set. p20 is the number per unit
         * area of the fractures whose length follows the length law of the set
         * (sampler.length). Set the length law, p20 and scope from what was
         * observed in the domain: (1) a sample of the fractures of all lengths:
         * length law and p20 of all the fractures, IntensityScope::all_objects;
         * (2) all the fractures longer than a cutoff L_obs, none shorter:
         * length law cut at L_obs (max_value = L_obs), p20 of the fractures
         * shorter than L_obs, IntensityScope::all_objects; (3) all the
         * fractures longer than L_obs and a sample of the shorter ones: same
         * settings as (2). With all_objects, the observed fractures within the
         * length law are a part of p20 and only the missing ones are simulated;
         * the observed fractures outside it (longer than L_obs) are kept on top
         * of p20; this is exact without interaction terms on the set, an
         * approximation with them. The observed fractures act on the simulated
         * ones through the interaction terms of the set. With free_objects, p20
         * is the density of the simulated fractures only, and all the observed
         * ones are added. expected_count, if given, is the expected mean of the
         * statistic of the term (the number of fractures in the domain, counted
         * by endpoints: half the number of endpoints strictly inside the
         * domain, whichever endpoint anchors a fracture): p20 times the domain
         * area, plus the statistic of the observed fractures outside the length
         * law with all_objects (of all of them with free_objects); a fracture
         * crossing the whole domain adds nothing.
         */
        [[nodiscard]] ObjectSetDefinition< Fracture >& add_fracture_set(
            std::string_view name,
            double p20,
            std::optional< double > expected_count = std::nullopt,
            IntensityScope scope = IntensityScope::free_objects );

        /*!
         * Add an intensity term named set_name + "_p21" (suffixed by _2, _3...
         * if a term already has this name; p21: fracture length per unit area)
         * on a fracture set. expected_total_length, if given, is the expected
         * mean of the statistic of the term (the total length of the fractures
         * inside the domain). The set is looked up when the simulation is
         * built. p21 > 1, which favors long fractures, needs a bounded length
         * law on the set (a finite max_value, not Gaussian): the energy weight
         * of a fracture is its whole length, so the model is not integrable
         * with an unbounded law. This is checked when the simulation is built,
         * and by Model::set_thetas afterwards.
         */
        void add_intensity( std::string_view set_name,
            double p21,
            std::optional< double > expected_total_length = std::nullopt );

        /*!
         * Add a hard-core term named set_name + "_spacing" (suffixed by _2,
         * _3... if a term already has this name): fractures of the set cannot
         * be closer than minimal_spacing (0 forbids intersections).
         * expected_count, if given, is the expected mean of the statistic of
         * the term (the number of interacting pairs in the domain). The set is
         * looked up when the simulation is built.
         */
        void add_minimal_spacing( std::string_view set_name,
            double minimal_spacing,
            std::optional< double > expected_count = std::nullopt );

        /*!
         * Add a term penalizing the intersections (X-nodes) between fractures
         * of different sets among the given ones: beta in [0, 1], 0 forbids
         * X-nodes and 1 has no effect. expected_count, if given, is the
         * expected mean of the statistic of the term (the number of
         * intersections in the domain).
         * @exception OpenGeodeException if beta is out of [0, 1] or fewer than
         * two sets are given (data error)
         */
        void add_x_node_interaction(
            const std::vector< std::string >& interacting_set_names,
            double beta,
            std::optional< double > expected_count = std::nullopt );

        /*!
         * Build the simulation context from the current definition (a copy of
         * it: the builder can still be modified).
         * @exception OpenGeodeException if the domain, a set or a term is
         * invalid (data error)
         */
        [[nodiscard]] FractureSimulationContext
            build_simulation_context() const;

        /*!
         * Return the expected statistics given with the terms, in the order the
         * terms were added, to validate the statistics of a simulation.
         */
        [[nodiscard]] const std::vector< TargetStatisticConfig >&
            expected_statistics() const;

    private:
        SimulationContextConfig< Fracture > context_cfg_;
        std::vector< TargetStatisticConfig > expected_stats_;
        // indices in sets of the sets in IntensityScope::all_objects, with
        // their p20
        std::vector< std::pair< index_t, double > > all_objects_sets_;
    };
} // namespace geode