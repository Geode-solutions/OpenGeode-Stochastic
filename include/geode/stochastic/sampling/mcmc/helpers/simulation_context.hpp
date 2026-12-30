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

#include <deque>

#include <geode/stochastic/common.hpp>

#include <geode/stochastic/spatial/object_sets.hpp>
#include <geode/stochastic/spatial/spatial_domain.hpp>

#include <geode/stochastic/inference/target_statistics.hpp>

#include <geode/stochastic/models/model.hpp>

#include <geode/stochastic/sampling/direct/object_set_sampler/object_set_sampler.hpp>
#include <geode/stochastic/sampling/direct/object_set_sampler/point_set_sampler.hpp>
#include <geode/stochastic/sampling/direct/object_set_sampler/segment_set_sampler.hpp>

#include <geode/stochastic/sampling/mcmc/proposal/classical_proposals.hpp>

#include <geode/stochastic/sampling/mcmc/metropolis_hastings_sampler.hpp>
#include <geode/stochastic/sampling/mcmc/proposal/object_set_dynamic_config.hpp>

namespace geode
{
    template < typename ObjectType >
    struct SimulationContext
    {
        [[nodiscard]] std::string string() const
        {
            auto message = std::string{ "SimulationContext: " };
            absl::StrAppend( &message, "\n\t --> ", domain->string() );
            absl::StrAppend( &message, "\n\t --> ", object_sets->string() );
            absl::StrAppend(
                &message, "\n\t --> ", set_samplers.size(), " Sets samplers " );
            absl::StrAppend( &message, "\n\t --> ", model->string() );
            // absl::StrAppend( &message, "\n\t --> ", mh_sampler_ > string() );

            return message;
        }

        std::unique_ptr< SpatialDomain< ObjectType::dim > > domain;

        std::unique_ptr< ObjectSets< ObjectType > > object_sets{
            std::make_unique< ObjectSets< ObjectType > >()
        };
        std::vector< std::unique_ptr< geode::ObjectSetSampler< ObjectType > > >
            set_samplers;
        std::unique_ptr< Model< ObjectType > > model;
        std::unique_ptr< geode::MetropolisHastings< ObjectType > > mh_sampler;
    };

    /*!
     * Definition of an object set of a simulation: its name, the sampling of
     * its objects, the relative probabilities of its moves and its fixed
     * objects.
     */
    template < typename ObjectType >
    struct ObjectSetDefinition
    {
        /*!
         * Object set name.
         */
        std::string name;
        std::vector< ObjectType > fixed_objects;

        /*!
         * Sampling configuration used to generate objects.
         */
        ObjectSamplerConfig< ObjectType > sampler;
        /*!
         * Relative probabilities of the birth / death / change moves.
         */
        ObjectSetDynamicsConfig dynamics;
    };

    template < typename ObjectType >
    struct SimulationContextConfig
    {
        ObjectSetDefinition< ObjectType >& add_set( absl::string_view name )
        {
            auto& set = sets.emplace_back();
            set.name = name;
            return set;
        }

        SpatialDomainConfig< ObjectType::dim > domain;

        // deque: references returned by add_set stay valid when adding sets
        std::deque< ObjectSetDefinition< ObjectType > > sets;

        geode::ModelConfig model;
    };

    namespace detail
    {
        /// Indices of the terms whose attraction (theta > 0) the laws of the
        /// set samplers make non integrable (rule 2 of the model
        /// integrability, see model.hpp). For segments: the length terms
        /// (SegmentLengthInsideBoxFeature) on an object set whose length law
        /// is not bounded (see is_bounded_length_law). The energy weight of a
        /// segment is its whole length: with an unbounded law, theta > 0
        /// (gamma > 1, which favors long fractures) gives a non integrable
        /// model. No term for the other object types.
        template < typename ObjectType >
        [[nodiscard]] std::vector< index_t > attraction_forbidden_by_laws(
            const SimulationContextConfig< ObjectType >& config )
        {
            geode_unused( config );
            return {};
        }

        // Segments: documented on the template above
        [[nodiscard]] opengeode_stochastic_stochastic_api std::vector< index_t >
            attraction_forbidden_by_laws(
                const SimulationContextConfig< OwnerSegment2D >& config );
    } // namespace detail

    template < typename ObjectType >
    [[nodiscard]] geode::SimulationContext< ObjectType >
        build_simulation_context(
            const SimulationContextConfig< ObjectType >& config )
    {
        geode::SimulationContext< ObjectType > context;

        // -------------------------
        // Domain
        // -------------------------
        context.domain = geode::build_spatial_domain( config.domain );

        // -------------------------
        // Sets
        // -------------------------
        auto proposal_kernel =
            std::make_unique< geode::ProposalKernel< ObjectType > >();
        for( const auto& set_def : config.sets )
        {
            auto set_id = context.object_sets->add_set( set_def.name );
            for( auto fixed_object : set_def.fixed_objects )
            {
                context.object_sets->add_object(
                    std::move( fixed_object ), set_id, true );
            }
            auto sampler =
                build_objectset_sampler( *context.domain, set_def.sampler );
            geode::add_birth_death_change_moves( *sampler, *proposal_kernel,
                set_id, set_def.dynamics.birth_ratio,
                set_def.dynamics.death_ratio, set_def.dynamics.change_ratio );
            context.set_samplers.emplace_back( std::move( sampler ) );
        }

        // -------------------------
        // Model
        // -------------------------
        context.model = geode::build_model< ObjectType >(
            config.model, *context.object_sets, *context.domain );
        for( const auto term : detail::attraction_forbidden_by_laws( config ) )
        {
            context.model->forbid_attraction( term );
        }

        // -------------------------
        // MH sampler
        // -------------------------
        context.mh_sampler =
            std::make_unique< geode::MetropolisHastings< ObjectType > >(
                *context.model, std::move( proposal_kernel ) );

        return context;
    }

} // namespace geode