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
#include <absl/types/span.h>

#include <geode/basic/range.hpp>
#include <geode/basic/uuid.hpp>

#include <cmath>
#include <limits>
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

    /*!
     * Integrability of the model: exp( sum theta_i s_i ) must be integrable
     * with respect to the laws of the set samplers (Moller and Waagepetersen,
     * 2004). The statistics are non negative, so theta <= 0 is always
     * integrable. The sources of non integrability and their checks:
     * 1. attractive pairwise term (theta > 0) without intra-set hard-cores
     *    (Kelly and Ripley, 1976; Baddeley, Rubak and Turner, 2015):
     *    check_attractions_have_hard_cores;
     * 2. length term with theta > 0 on an unbounded length law:
     *    build_simulation_context, which knows the sampler laws, calls
     *    Model::forbid_attraction on such a term;
     * 3. Model::set_thetas checks each new theta against both rules (see
     *    EnergyTerm::attraction_allowed).
     */

    /// Throws if an attractive pairwise term (gamma > 1) has an object set
    /// without an intra-set hard-core (gamma = 0) at a strictly positive
    /// distance (rule 1 of the model integrability above).
    opengeode_stochastic_stochastic_api void check_attractions_have_hard_cores(
        const ModelConfig& config );

    namespace detail
    {
        /// For each term of the config, true if its parameter may be greater
        /// than 1 (theta > 0) and keep the model integrable as far as the
        /// config tells: always for a single object term (rule 2, which needs
        /// the sampler laws, is applied by Model::forbid_attraction), and for
        /// a pairwise term only if all its object sets have an intra-set
        /// hard-core at a strictly positive distance (rule 1).
        [[nodiscard]] opengeode_stochastic_stochastic_api std::vector< bool >
            attraction_allowed( const ModelConfig& config );
    } // namespace detail

    /// Interval of the valid parameters theta of a term (bounds included).
    struct ThetaBounds
    {
        /// -infinity: excluded (theta must be finite), except for a
        /// hard-core, whose theta is fixed at -infinity
        double min;
        /// 0 if the attraction of the term is not integrable, +infinity
        /// otherwise, -infinity for a hard-core
        double max;
    };

    template < typename ObjectType >
    class Model
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( Model );

    public:
        Model() = delete;
        ~Model() = default;

        /// Builds the terms of the config. Throws if the model is not
        /// integrable (see check_attractions_have_hard_cores).
        Model( const ModelConfig& config,
            const ObjectSets< ObjectType >& object_sets,
            const SpatialDomain< ObjectType::dim >& domain )
        {
            check_attractions_have_hard_cores( config );
            const auto attraction = detail::attraction_allowed( config );
            for( const auto term : Indices{ config.terms } )
            {
                auto energy_term = build_energy_term< ObjectType >(
                    config.terms[term], object_sets, domain );
                energy_term->allow_attraction( attraction[term] );
                if( !energy_term->is_hard_core() )
                {
                    check_theta( *energy_term, energy_term->theta() );
                }
                terms_collection_.add_energy_term( std::move( energy_term ) );
            }
        }

        /// Parameters of the terms in the canonical space, in the order of the
        /// terms: theta = log( gamma ), -infinity for a hard-core term.
        [[nodiscard]] std::vector< double > thetas() const
        {
            return values_per_term( []( const EnergyTerm< ObjectType >& term ) {
                return term.theta();
            } );
        }

        /*!
         * Valid parameters of each term, in the order of the terms: the single
         * source of the rules of set_thetas and of the prior box of an
         * inference. A hard-core term is fixed at -infinity ({-inf, -inf});
         * any other term takes a finite theta, at most 0 if its attraction is
         * not integrable (see EnergyTerm::attraction_allowed), with no upper
         * bound otherwise. The lower bound -infinity is excluded (theta must
         * be finite).
         */
        [[nodiscard]] std::vector< ThetaBounds > theta_bounds() const
        {
            std::vector< ThetaBounds > bounds;
            bounds.reserve( nb_terms() );
            for( const auto& term : terms_collection_.energy_terms() )
            {
                bounds.push_back( term_bounds( *term ) );
            }
            return bounds;
        }

        /*!
         * Changes the parameters of all the terms, given in the order of the
         * terms (see thetas()). All of them are checked before any is
         * written: if one is refused, the model is unchanged. A hard-core term
         * keeps -infinity; any other term needs a finite theta (however
         * negative: the parameters are in physical units), at most 0 if its
         * attraction is not integrable
         * (see EnergyTerm::attraction_allowed).
         * The model is read-only during a simulation: change it between two
         * simulations, never while a sampler walks in another thread.
         */
        void set_thetas( absl::Span< const double > thetas )
        {
            OpenGeodeStochasticStochasticException::check_exception(
                thetas.size() == nb_terms(), nullptr,
                OpenGeodeException::TYPE::data, "[Model] ", thetas.size(),
                " parameters given for ", nb_terms(), " terms." );
            const auto& energy_terms = terms_collection_.energy_terms();
            for( const auto term : Range{ nb_terms() } )
            {
                check_theta( *energy_terms[term], thetas[term] );
            }
            for( const auto term : Range{ nb_terms() } )
            {
                energy_terms[term]->set_theta( thetas[term] );
            }
        }

        /*!
         * Forbids a positive theta on a term: its attraction is not
         * integrable because of the laws of the set samplers, which the model
         * config does not know (rule 2 of the model integrability: a length
         * term on an unbounded length law). build_simulation_context calls
         * it; a model built otherwise must call it itself. Throws, and leaves
         * the term unchanged, if its theta is already positive.
         */
        void forbid_attraction( index_t term )
        {
            OpenGeodeStochasticStochasticException::check_exception(
                term < nb_terms(), nullptr, OpenGeodeException::TYPE::data,
                "[Model] Unknown term index ", term, " (", nb_terms(),
                " terms)." );
            auto& energy_term = *terms_collection_.energy_terms()[term];
            if( !energy_term.is_hard_core() )
            {
                check_attraction( energy_term, energy_term.theta(), false );
            }
            energy_term.allow_attraction( false );
        }

        /// Changes the parameter of one term, with the rules of set_thetas.
        /// A hard-core term cannot be changed.
        void set_theta( index_t term, double theta )
        {
            OpenGeodeStochasticStochasticException::check_exception(
                term < nb_terms(), nullptr, OpenGeodeException::TYPE::data,
                "[Model] Unknown term index ", term, " (", nb_terms(),
                " terms)." );
            auto& energy_term = *terms_collection_.energy_terms()[term];
            OpenGeodeStochasticStochasticException::check_exception(
                !energy_term.is_hard_core(), nullptr,
                OpenGeodeException::TYPE::data, "[Model] Term '",
                energy_term.name().value_or( "unnamed" ),
                "' is a hard-core: its parameter cannot be changed." );
            check_theta( energy_term, theta );
            energy_term.set_theta( theta );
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
            return sum_over_terms(
                [&state]( const EnergyTerm< ObjectType >& term ) {
                    return term.energy( state );
                } );
        }

        [[nodiscard]] double delta_energy_add(
            const ObjectSets< ObjectType >& state,
            const ObjectRef< ObjectType >& new_object ) const
        {
            return sum_over_terms(
                [&state, &new_object]( const EnergyTerm< ObjectType >& term ) {
                    return term.delta_energy_add( state, new_object );
                } );
        }

        [[nodiscard]] double delta_energy_remove(
            const ObjectSets< ObjectType >& state,
            const ObjectId& object_id ) const
        {
            return sum_over_terms(
                [&state, &object_id]( const EnergyTerm< ObjectType >& term ) {
                    return term.delta_energy_remove( state, object_id );
                } );
        }

        [[nodiscard]] double delta_energy_change(
            const ObjectSets< ObjectType >& state,
            const ObjectId& old_object_id,
            const ObjectRef< ObjectType >& new_object ) const
        {
            return sum_over_terms( [&state, &old_object_id, &new_object](
                                       const EnergyTerm< ObjectType >& term ) {
                return term.delta_energy_change(
                    state, old_object_id, new_object );
            } );
        }

        /// Statistics observed in the domain, one per term, in the order of
        /// the terms: the values compared with the data.
        [[nodiscard]] std::vector< double > observed_statistics(
            const ObjectSets< ObjectType >& state ) const
        {
            return values_per_term(
                [&state]( const EnergyTerm< ObjectType >& term ) {
                    return term.observed_statistic( state );
                } );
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
            return values_per_term(
                [&state]( const EnergyTerm< ObjectType >& term ) {
                    return term.energy_statistic( state );
                } );
        }

        [[nodiscard]] std::string term_name( const uuid& term_uuid ) const
        {
            const auto& term = terms_collection_.get( term_uuid );
            return term.name().value_or( "unnamed" );
        }

        /*!
         * Return the names of the model terms, in the order of the terms (the
         * order of their statistics); an unnamed term is named "unnamed".
         */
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
        template < typename TermValue >
        [[nodiscard]] double sum_over_terms( const TermValue& term_value ) const
        {
            double sum = 0.0;
            for( const auto& term : terms_collection_.energy_terms() )
            {
                const auto value = term_value( *term );
                // an infinite energy (a violated hard-core, or an ordinary
                // term overflowing) forbids the configuration whatever the
                // other terms: stopping here avoids +inf - inf = NaN when
                // another term overflows to -inf
                if( value == std::numeric_limits< double >::infinity() )
                {
                    return value;
                }
                sum += value;
            }
            return sum;
        }

        template < typename TermValue >
        [[nodiscard]] std::vector< double > values_per_term(
            const TermValue& term_value ) const
        {
            std::vector< double > values;
            values.reserve( terms_collection_.size() );
            for( const auto& term : terms_collection_.energy_terms() )
            {
                values.push_back( term_value( *term ) );
            }
            return values;
        }

        static ThetaBounds term_bounds(
            const EnergyTerm< ObjectType >& energy_term )
        {
            constexpr auto infinity = std::numeric_limits< double >::infinity();
            if( energy_term.is_hard_core() )
            {
                return { -infinity, -infinity };
            }
            return { -infinity,
                energy_term.attraction_allowed() ? infinity : 0. };
        }

        static void check_theta(
            const EnergyTerm< ObjectType >& energy_term, double theta )
        {
            const auto name = energy_term.name().value_or( "unnamed" );
            if( energy_term.is_hard_core() )
            {
                OpenGeodeStochasticStochasticException::check_exception(
                    theta == -std::numeric_limits< double >::infinity(),
                    nullptr, OpenGeodeException::TYPE::data, "[Model] Term '",
                    name,
                    "' is a hard-core: its parameter must stay -inf, not ",
                    theta, "." );
                return;
            }
            OpenGeodeStochasticStochasticException::check_exception(
                std::isfinite( theta ), nullptr, OpenGeodeException::TYPE::data,
                "[Model] Term '", name,
                "': the parameter theta must be finite, not ", theta, "." );
            check_attraction(
                energy_term, theta, theta <= term_bounds( energy_term ).max );
        }

        static void check_attraction(
            const EnergyTerm< ObjectType >& energy_term,
            double theta,
            bool allowed )
        {
            OpenGeodeStochasticStochasticException::check_exception(
                theta <= 0. || allowed, nullptr, OpenGeodeException::TYPE::data,
                "[Model] Attractive term '",
                energy_term.name().value_or( "unnamed" ), "' (theta = ", theta,
                " > 0, gamma > 1) is not integrable: a pairwise term requires "
                "a hard-core interaction (gamma = 0) at a strictly positive "
                "distance on each of its object sets, a length term a bounded "
                "length law (a finite max_value, not Gaussian) on each of its "
                "object sets." );
        }

    private:
        EnergyTermCollection< ObjectType > terms_collection_;
    };

    template < typename ObjectType >
    std::unique_ptr< Model< ObjectType > > build_model(
        const ModelConfig& config,
        const ObjectSets< ObjectType >& object_sets,
        const SpatialDomain< ObjectType::dim >& domain )
    {
        return std::make_unique< Model< ObjectType > >(
            config, object_sets, domain );
    }
} // namespace geode