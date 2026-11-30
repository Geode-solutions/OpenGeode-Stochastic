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

#include <absl/container/flat_hash_set.h>

#include <geode/basic/identifier.hpp>
#include <geode/basic/identifier_builder.hpp>

#include <geode/stochastic/common.hpp>
#include <geode/stochastic/spatial/object_sets.hpp>

#include <geode/stochastic/spatial/spatial_domain.hpp>

#include <cmath>
#include <limits>

namespace geode
{
    template < typename ObjectType >
    class Model;

    template < typename ObjectType >
    class EnergyTerm : public Identifier
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( EnergyTerm );
        // the model is the only one to change the parameter, once validated,
        // and to tell if the term may be attractive
        friend class Model< ObjectType >;

    public:
        /// gamma is the parameter of the term, in the user space: the energy
        /// is -log( gamma ) times the energy statistic. gamma = 0 makes the
        /// term a hard-core constraint: any configuration with a positive
        /// energy statistic is forbidden. Any positive gamma, however small,
        /// is an ordinary term (the parameters are in physical units).
        explicit EnergyTerm( std::string_view name,
            double gamma,
            std::vector< uuid >&& impacted_set_ids,
            const SpatialDomain< ObjectType::dim >& domain )
            : impacted_set_ids_{ std::move( impacted_set_ids ) },
              domain_( domain )
        {
            OpenGeodeStochasticStochasticException::check_exception(
                gamma >= 0., nullptr, OpenGeodeException::TYPE::data,
                "[EnergyTerm] Model parameter cannot be negative." );
            hard_core_ = gamma == 0.;
            theta_ = hard_core_ ? -std::numeric_limits< double >::infinity()
                                : std::log( gamma );
            absl::c_sort( impacted_set_ids_ );
            impacted_set_ids_.erase( std::unique( impacted_set_ids_.begin(),
                                         impacted_set_ids_.end() ),
                impacted_set_ids_.end() );
            impacted_set_ids_.shrink_to_fit();
            IdentifierBuilder builder( *this );
            builder.set_name( name );
        }

        virtual ~EnergyTerm() = default;

        /// Parameter in the canonical space: theta = log( gamma ), -infinity
        /// for a hard-core term.
        [[nodiscard]] double theta() const
        {
            return theta_;
        }

        [[nodiscard]] bool is_hard_core() const
        {
            return hard_core_;
        }

        /// True if theta may be positive (gamma > 1) and keep the model
        /// integrable. Set by the model, which knows the other terms (see
        /// detail::attraction_allowed and Model::forbid_attraction); false for
        /// a term outside a model.
        [[nodiscard]] bool attraction_allowed() const
        {
            return attraction_allowed_;
        }

        [[nodiscard]] const std::vector< uuid >& impacted_set_ids() const
        {
            return impacted_set_ids_;
        }

        /// Energy statistic of the whole configuration, over the extended
        /// domain: the statistic multiplied by the parameter in the energy.
        [[nodiscard]] virtual double energy_statistic(
            const ObjectSets< ObjectType >& state ) const = 0;

        /// Statistic observed in the domain, compared with the data.
        [[nodiscard]] virtual double observed_statistic(
            const ObjectSets< ObjectType >& state ) const = 0;

        /// Variations of the energy statistic for a birth, a death or a
        /// change of a free object.
        [[nodiscard]] virtual double delta_add(
            const ObjectSets< ObjectType >& state,
            const ObjectRef< ObjectType >& new_object ) const = 0;

        [[nodiscard]] virtual double delta_remove(
            const ObjectSets< ObjectType >& state,
            const ObjectId& object_id ) const = 0;

        [[nodiscard]] virtual double delta_change(
            const ObjectSets< ObjectType >& state,
            const ObjectId& old_object_id,
            const ObjectRef< ObjectType >& new_object ) const = 0;

        /// Energy of the term: -theta * energy statistic, +infinity for a
        /// violated hard-core. Written once for all the terms: the derived
        /// terms only give statistics.
        [[nodiscard]] double energy(
            const ObjectSets< ObjectType >& state ) const
        {
            return contribution( energy_statistic( state ) );
        }

        [[nodiscard]] double delta_energy_add(
            const ObjectSets< ObjectType >& state,
            const ObjectRef< ObjectType >& new_object ) const
        {
            return contribution( delta_add( state, new_object ) );
        }

        [[nodiscard]] double delta_energy_remove(
            const ObjectSets< ObjectType >& state,
            const ObjectId& object_id ) const
        {
            return contribution( delta_remove( state, object_id ) );
        }

        [[nodiscard]] double delta_energy_change(
            const ObjectSets< ObjectType >& state,
            const ObjectId& old_object_id,
            const ObjectRef< ObjectType >& new_object ) const
        {
            return contribution(
                delta_change( state, old_object_id, new_object ) );
        }

        [[nodiscard]] std::string string() const
        {
            auto message =
                absl::StrCat( "Term : ", name().value_or( id().string() ),
                    "; uuid: ", id().string(),
                    " parameter value: ", std::exp( theta_ ), " applied on ",
                    impacted_set_ids_.size(), " object subsets -->" );
            for( const auto& set_id : impacted_set_ids_ )
            {
                absl::StrAppend( &message, "\t", set_id.string() );
            }
            return message;
        }

    protected:
        [[nodiscard]] bool is_impacted_set( const uuid& set_id ) const
        {
            return std::binary_search(
                impacted_set_ids_.begin(), impacted_set_ids_.end(), set_id );
        }

        [[nodiscard]] const SpatialDomain< ObjectType::dim >& domain() const
        {
            return domain_;
        }

        template < typename Func >
        void for_each_object_in_sets( const ObjectSets< ObjectType >& state,
            const std::vector< uuid >& set_ids,
            Func&& do_apply ) const
        {
            for( const auto& set_id : set_ids )
            {
                for( const auto object_ids :
                    state.get_objects_in_set( set_id ) )
                {
                    std::forward< Func >( do_apply )( object_ids );
                }
            }
        }

    private:
        void set_theta( double theta )
        {
            theta_ = theta;
        }

        void allow_attraction( bool allowed )
        {
            attraction_allowed_ = allowed;
        }

        [[nodiscard]] double contribution( double statistic ) const
        {
            if( hard_core_ )
            {
                return statistic > 0 ? std::numeric_limits< double >::infinity()
                                     : 0.0;
            }
            return -theta_ * statistic;
        }

    private:
        double theta_;
        bool hard_core_;
        bool attraction_allowed_{ false };
        std::vector< uuid > impacted_set_ids_;
        const SpatialDomain< ObjectType::dim >& domain_;
    };
} // namespace geode