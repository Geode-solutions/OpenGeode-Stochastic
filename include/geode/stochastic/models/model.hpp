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

#include <absl/algorithm/container.h>
#include <absl/container/btree_map.h>
#include <absl/strings/str_join.h>

#include <geode/basic/uuid.hpp>

#include <string>
#include <variant>
#include <vector>

#include <geode/stochastic/models/energy_term_collection.hpp>
#include <geode/stochastic/models/energy_terms/energy_term_builder.hpp>
#include <geode/stochastic/models/energy_terms/energy_term_config.hpp>

#include <geode/stochastic/spatial/object_sets.hpp>
#include <geode/stochastic/spatial/spatial_domain.hpp>
namespace geode
{

    struct ModelConfig
    {
        /// Returns base_name if no term uses it yet, otherwise base_name
        /// suffixed by the first free index (base_name_2, base_name_3...).
        [[nodiscard]] std::string unique_term_name(
            std::string_view base_name ) const
        {
            std::string name{ base_name };
            for( index_t suffix = 2; has_term( name ); suffix++ )
            {
                name = absl::StrCat( base_name, "_", suffix );
            }
            return name;
        }

        [[nodiscard]] bool has_term( std::string_view name ) const
        {
            return absl::c_any_of( terms, [&name]( const auto& term ) {
                return std::visit(
                    [&name]( const auto& cfg ) {
                        if constexpr( std::is_same_v<
                                          std::decay_t< decltype( cfg ) >,
                                          std::monostate > )
                        {
                            return false;
                        }
                        else
                        {
                            return cfg.term_name == name;
                        }
                    },
                    term );
            } );
        }

        std::vector< EnergyTermConfig > terms;
    };

    template < typename ObjectType >
    class Model
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( Model );

    public:
        Model() = delete;
        ~Model() = default;

        explicit Model( EnergyTermCollection< ObjectType >&& energy_terms )
            : terms_collection_( std::move( energy_terms ) )
        {
        }

        [[nodiscard]] index_t nb_terms() const
        {
            return terms_collection_.size();
        }

        [[nodiscard]] const EnergyTermCollection< ObjectType >& terms() const
        {
            return terms_collection_;
        }

        [[nodiscard]] index_t term_index( const uuid& term_uuid ) const
        {
            return terms_collection_.get_term_index( term_uuid );
        }

        /// Energy of the configuration: sum of the term energies, in the
        /// order of the terms.
        [[nodiscard]] double energy(
            const ObjectSets< ObjectType >& state ) const
        {
            double energy = 0.0;
            for( const auto& term : terms_collection_.energy_terms() )
            {
                energy += term->energy( state );
            }
            return energy;
        }

        [[nodiscard]] double delta_energy_add(
            const ObjectSets< ObjectType >& state,
            const ObjectRef< ObjectType >& new_object ) const
        {
            double energy = 0.0;
            for( const auto& term : terms_collection_.energy_terms() )
            {
                energy += term->delta_energy_add( state, new_object );
            }
            return energy;
        }

        [[nodiscard]] double delta_energy_remove(
            const ObjectSets< ObjectType >& state,
            const ObjectId& object_id ) const
        {
            double energy = 0.0;
            for( const auto& term : terms_collection_.energy_terms() )
            {
                energy += term->delta_energy_remove( state, object_id );
            }
            return energy;
        }

        [[nodiscard]] double delta_energy_change(
            const ObjectSets< ObjectType >& state,
            const ObjectId& old_object_id,
            const ObjectRef< ObjectType >& new_object ) const
        {
            double energy = 0.0;
            for( const auto& term : terms_collection_.energy_terms() )
            {
                energy += term->delta_energy_change(
                    state, old_object_id, new_object );
            }
            return energy;
        }

        /// Statistics observed in the domain, one per term, in the order of
        /// the terms: the values compared with the data.
        [[nodiscard]] std::vector< double > observed_statistics(
            const ObjectSets< ObjectType >& state ) const
        {
            std::vector< double > statistic_values;
            statistic_values.reserve( terms_collection_.size() );
            for( const auto& term : terms_collection_.energy_terms() )
            {
                statistic_values.emplace_back(
                    term->observed_statistic( state ) );
            }
            return statistic_values;
        }

        [[nodiscard]] double observed_statistic(
            const ObjectSets< ObjectType >& state, const uuid& term_uuid ) const
        {
            return terms_collection_.get( term_uuid )
                .observed_statistic( state );
        }

        /// Energy statistics over the extended domain, one per term, in the
        /// order of the terms: the statistics multiplied by the parameters in
        /// the energy.
        [[nodiscard]] std::vector< double > energy_statistics(
            const ObjectSets< ObjectType >& state ) const
        {
            std::vector< double > statistic_values;
            statistic_values.reserve( terms_collection_.size() );
            for( const auto& term : terms_collection_.energy_terms() )
            {
                statistic_values.emplace_back(
                    term->energy_statistic( state ) );
            }
            return statistic_values;
        }

        [[nodiscard]] std::string term_name( const uuid& term_uuid ) const
        {
            const auto& term = terms_collection_.get( term_uuid );
            return term.name().value_or( "unnamed" );
        }

        [[nodiscard]] std::vector< std::string > term_names() const
        {
            std::vector< std::string > names;
            names.reserve( terms_collection_.size() );

            for( const auto& term : terms_collection_.energy_terms() )
            {
                names.emplace_back( term->name().value_or( "unnamed" ) );
            }

            return names;
        }

        [[nodiscard]] std::string string() const
        {
            return terms_collection_.string();
        }

    private:
        EnergyTermCollection< ObjectType > terms_collection_;
    };

    /// Throws if the model is not well defined (not integrable): an attractive
    /// pairwise term (gamma > 1) requires each of its object sets to have an
    /// intra-set hard-core (gamma = 0) at a strictly positive distance.
    /// Without it, the Strauss model with gamma > 1 is not integrable
    /// (Baddeley, Rubak and Turner, 2015).
    opengeode_stochastic_stochastic_api void check_model_integrability(
        const ModelConfig& config );

    template < typename ObjectType >
    std::unique_ptr< Model< ObjectType > > build_model(
        const ModelConfig& config,
        const ObjectSets< ObjectType >& object_sets,
        const SpatialDomain< ObjectType::dim >& domain )
    {
        check_model_integrability( config );

        EnergyTermCollection< ObjectType > collection;

        for( const auto& term_cfg : config.terms )
        {
            collection.add_energy_term( build_energy_term< ObjectType >(
                term_cfg, object_sets, domain ) );
        }

        return std::make_unique< Model< ObjectType > >(
            std::move( collection ) );
    }
} // namespace geode