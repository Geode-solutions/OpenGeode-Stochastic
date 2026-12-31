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

#include <absl/strings/str_cat.h>

#include <geode/basic/range.hpp>

#include <geode/stochastic/applications/fractures.hpp>
#include <geode/stochastic/sampling/mcmc/helpers/simulation_context.hpp>

// Parameters set after construction: a model whose parameters are changed by
// set_thetas must give exactly the energies of a model built with these
// parameters, the Metropolis-Hastings sampler built before must use them, and
// invalid parameters (hard-core, integrability) must be refused without
// changing the model.
namespace
{
    constexpr double INF = std::numeric_limits< double >::infinity();

    geode::index_t random_index(
        geode::RandomEngine& engine, geode::index_t size )
    {
        geode::UniformClosedOpen< double > law;
        law.min_value = 0.;
        law.max_value = static_cast< double >( size );
        return static_cast< geode::index_t >(
            std::floor( engine.sample_uniform( law ) ) );
    }

    geode::SingleObjectTermConfig density_term(
        std::string_view name, std::string_view set, double lambda )
    {
        geode::SingleObjectTermConfig term;
        term.term_name = name;
        term.object_set_names = { std::string{ set } };
        term.lambda = lambda;
        term.object_feature = geode::ObjectCountFeatureConfig{};
        return term;
    }

    geode::PairwiseTermConfig pairwise_term( std::string_view name,
        std::string_view set1,
        std::string_view set2,
        double gamma,
        double distance )
    {
        geode::PairwiseTermConfig term;
        term.term_name = name;
        term.object_set_names_interactions = { { std::string{ set1 },
            std::string{ set2 } } };
        term.gamma = gamma;
        term.interaction_config =
            geode::EuclideanDistanceCutoffConfig{ distance };
        return term;
    }

    /// Terms: density A, hard-core (A,A), attraction (A,A), repulsion (A,B),
    /// density B. A has a hard-core: its attraction is integrable; B has none.
    constexpr geode::index_t DENSITY_A{ 0 };
    constexpr geode::index_t ATTRACTION_A{ 2 };
    constexpr geode::index_t REPULSION_AB{ 3 };
    constexpr geode::index_t DENSITY_B{ 4 };

    std::vector< double > point_gammas()
    {
        // NOLINTNEXTLINE(*-magic-numbers)
        return { 2., 0., 1.5, 0.5, 1. };
    }

    geode::SimulationContextConfig< geode::Point2D > point_config(
        const std::vector< double >& gammas )
    {
        // NOLINTBEGIN(*-magic-numbers)
        geode::SimulationContextConfig< geode::Point2D > config;
        config.domain.min_point = geode::Point2D{ { 0., 0. } };
        config.domain.max_point = geode::Point2D{ { 5., 5. } };
        config.domain.buffer_size = 1.;
        config.add_set( "A" ).fixed_objects = { geode::Point2D{ { 1., 1. } },
            geode::Point2D{ { 2.5, 1. } } };
        config.add_set( "B" ).fixed_objects = { geode::Point2D{
            { 1.2, 1.3 } } };
        config.model.terms.emplace_back(
            density_term( "density_A", "A", gammas[0] ) );
        config.model.terms.emplace_back(
            pairwise_term( "hard_core_A", "A", "A", gammas[1], 0.2 ) );
        config.model.terms.emplace_back(
            pairwise_term( "attraction_A", "A", "A", gammas[2], 0.5 ) );
        config.model.terms.emplace_back(
            pairwise_term( "repulsion_AB", "A", "B", gammas[3], 0.5 ) );
        config.model.terms.emplace_back(
            density_term( "density_B", "B", gammas[4] ) );
        // NOLINTEND(*-magic-numbers)
        return config;
    }

    std::vector< double > log_gammas( const std::vector< double >& gammas )
    {
        std::vector< double > thetas;
        for( const auto gamma : gammas )
        {
            thetas.push_back( gamma == 0. ? -INF : std::log( gamma ) );
        }
        return thetas;
    }

    template < typename Action >
    bool throws( Action&& action )
    {
        try
        {
            action();
            return false;
        }
        catch( const geode::OpenGeodeException& )
        {
            return true;
        }
    }

    template < typename ObjectType >
    std::vector< geode::ObjectId > free_objects(
        const geode::ObjectSets< ObjectType >& state,
        const geode::uuid& set_id )
    {
        std::vector< geode::ObjectId > objects;
        for( const auto& object_id : state.get_objects_in_set( set_id ) )
        {
            if( !object_id.fixed )
            {
                objects.push_back( object_id );
            }
        }
        return objects;
    }

    void test_parameters_round_trip()
    {
        geode::Logger::info( "TEST - PARAMETERS ROUND TRIP" );
        auto context =
            geode::build_simulation_context( point_config( point_gammas() ) );
        auto& model = *context.model;
        geode::OpenGeodeStochasticStochasticException::test(
            model.thetas() == log_gammas( point_gammas() ),
            "[ModelParameters] parameters are not log( gamma )" );
        // A has a hard-core, B has none
        const std::vector< bool > attraction{ true, true, true, false, true };
        for( const auto term : geode::Indices{ attraction } )
        {
            geode::OpenGeodeStochasticStochasticException::test(
                model.terms().energy_terms()[term]->attraction_allowed()
                    == attraction[term],
                "[ModelParameters] wrong attraction flag on term ", term );
        }
        const auto energy = model.energy( *context.object_sets );
        model.set_thetas( model.thetas() );
        geode::OpenGeodeStochasticStochasticException::test(
            model.thetas() == log_gammas( point_gammas() )
                && model.energy( *context.object_sets ) == energy,
            "[ModelParameters] round trip changed the model" );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_set_parameters_matches_rebuilt_model()
    {
        geode::Logger::info( "TEST - SET PARAMETERS MATCHES A REBUILT MODEL" );
        geode::RandomEngine engine;
        engine.set_seed( "@model-parameters-rebuilt@" );
        auto context =
            geode::build_simulation_context( point_config( point_gammas() ) );
        // NOLINTNEXTLINE(*-magic-numbers)
        const std::vector< double > new_gammas{ 3., 0., 1.2, 0.3, 0.7 };
        context.model->set_thetas( log_gammas( new_gammas ) );
        const auto rebuilt = geode::build_model< geode::Point2D >(
            point_config( new_gammas ).model, *context.object_sets,
            *context.domain );
        const auto& model = *context.model;
        auto& state = *context.object_sets;
        // NOLINTNEXTLINE(*-magic-numbers)
        for( const auto iteration : geode::Range{ 200 } )
        {
            geode_unused( iteration );
            // NOLINTNEXTLINE(*-magic-numbers)
            context.mh_sampler->walk( state, engine, 10 );
            geode::OpenGeodeStochasticStochasticException::test(
                model.energy( state ) == rebuilt->energy( state ),
                "[ModelParameters] energy differs from the rebuilt model" );
            const auto set_index = random_index( engine, 2 );
            const auto set_id =
                state.get_set_uuid( set_index == 0 ? "A" : "B" );
            const auto object =
                context.set_samplers[set_index]->sample( engine );
            const geode::ObjectRef< geode::Point2D > object_ref{ object,
                set_id };
            geode::OpenGeodeStochasticStochasticException::test(
                model.delta_energy_add( state, object_ref )
                    == rebuilt->delta_energy_add( state, object_ref ),
                "[ModelParameters] delta add differs from the rebuilt model" );
            const auto objects = free_objects( state, set_id );
            if( objects.empty() )
            {
                continue;
            }
            const auto& object_id =
                objects[random_index( engine, objects.size() )];
            geode::OpenGeodeStochasticStochasticException::test(
                model.delta_energy_remove( state, object_id )
                        == rebuilt->delta_energy_remove( state, object_id )
                    && model.delta_energy_change( state, object_id, object_ref )
                           == rebuilt->delta_energy_change(
                               state, object_id, object_ref ),
                "[ModelParameters] delta remove or change differs from the "
                "rebuilt model" );
        }
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_mh_sees_new_parameters()
    {
        geode::Logger::info( "TEST - MH SEES THE NEW PARAMETERS" );
        // NOLINTNEXTLINE(*-magic-numbers)
        const std::vector< double > new_gammas{ 3., 0., 1.2, 0.3, 0.7 };
        auto modified =
            geode::build_simulation_context( point_config( point_gammas() ) );
        modified.model->set_thetas( log_gammas( new_gammas ) );
        auto rebuilt =
            geode::build_simulation_context( point_config( new_gammas ) );
        geode::RandomEngine engine_modified;
        engine_modified.set_seed( "@model-parameters-mh@" );
        geode::RandomEngine engine_rebuilt;
        engine_rebuilt.set_seed( "@model-parameters-mh@" );
        // NOLINTBEGIN(*-magic-numbers)
        modified.mh_sampler->walk(
            *modified.object_sets, engine_modified, 2000 );
        rebuilt.mh_sampler->walk( *rebuilt.object_sets, engine_rebuilt, 2000 );
        // NOLINTEND(*-magic-numbers)
        geode::OpenGeodeStochasticStochasticException::test(
            modified.model->observed_statistics( *modified.object_sets )
                == rebuilt.model->observed_statistics( *rebuilt.object_sets ),
            "[ModelParameters] the MH sampler does not use the new "
            "parameters" );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_rejections()
    {
        geode::Logger::info( "TEST - INVALID PARAMETERS REJECTED" );
        auto context =
            geode::build_simulation_context( point_config( point_gammas() ) );
        auto& model = *context.model;
        const auto initial = model.thetas();
        const auto with = [&initial]( geode::index_t term, double theta ) {
            auto thetas = initial;
            thetas[term] = theta;
            return thetas;
        };
        const auto check_refused = [&model, &initial]( bool refused,
                                       std::string_view message ) {
            geode::OpenGeodeStochasticStochasticException::test(
                refused, "[ModelParameters] accepted: ", message );
            geode::OpenGeodeStochasticStochasticException::test(
                model.thetas() == initial,
                "[ModelParameters] parameters changed after refusing: ",
                message );
        };
        const auto nan = std::numeric_limits< double >::quiet_NaN();
        check_refused( throws( [&model, &initial] {
            model.set_thetas(
                absl::MakeConstSpan( initial.data(), initial.size() - 1 ) );
        } ),
            "wrong size" );
        check_refused( throws( [&model, &with] {
            model.set_thetas( with( 1, 0. ) );
        } ),
            "finite value on a hard-core" );
        check_refused( throws( [&model] {
            model.set_theta( 1, 0. );
        } ),
            "set_theta on a hard-core" );
        for( const auto theta : { nan, INF, -INF } )
        {
            check_refused( throws( [&model, &with, theta] {
                model.set_thetas( with( 0, theta ) );
            } ),
                absl::StrCat( "theta = ", theta, " on a density" ) );
            check_refused( throws( [&model, theta] {
                model.set_theta( 0, theta );
            } ),
                absl::StrCat( "set_theta theta = ", theta ) );
        }
        // NOLINTBEGIN(*-magic-numbers)
        check_refused( throws( [&model, &with] {
            model.set_thetas( with( 3, 0.1 ) );
        } ),
            "attraction between A and B, without hard-core on B" );
        check_refused( throws( [&model] {
            model.set_theta( 3, 0.1 );
        } ),
            "set_theta attraction without hard-core" );
        // valid except the last term: nothing must be written
        auto last_invalid = initial;
        last_invalid[0] = std::log( 4. );
        last_invalid[2] = std::log( 1.1 );
        last_invalid[4] = nan;
        // NOLINTEND(*-magic-numbers)
        check_refused( throws( [&model, &last_invalid] {
            model.set_thetas( last_invalid );
        } ),
            "only the last term invalid" );
        check_refused( throws( [&model] {
            model.set_theta( 5, 0. );
        } ),
            "term index out of range" );
        geode::Logger::info( "--> SUCCESS!" );
    }

    // Bounds of the parameters, the single source of the rules of set_thetas
    // and of the prior box of the inference.
    void test_theta_bounds()
    {
        geode::Logger::info( "TEST - THETA BOUNDS" );
        auto context =
            geode::build_simulation_context( point_config( point_gammas() ) );
        auto& model = *context.model;
        auto bounds = model.theta_bounds();
        constexpr geode::index_t HARD_CORE_A{ 1 };
        geode::OpenGeodeStochasticStochasticException::test(
            bounds.size() == model.nb_terms(),
            "[ModelParameters] One bound per term" );
        for( const auto term : geode::Range{ model.nb_terms() } )
        {
            geode::OpenGeodeStochasticStochasticException::test(
                bounds[term].min == -INF,
                "[ModelParameters] Wrong lower bound of term ", term );
        }
        geode::OpenGeodeStochasticStochasticException::test(
            bounds[DENSITY_A].max == INF && bounds[ATTRACTION_A].max == INF
                && bounds[DENSITY_B].max == INF,
            "[ModelParameters] A single object term, or an attraction on sets "
            "with hard-cores, has no upper bound" );
        geode::OpenGeodeStochasticStochasticException::test(
            bounds[REPULSION_AB].max == 0.,
            "[ModelParameters] A pairwise term on a set without hard-core is "
            "bounded by 0" );
        geode::OpenGeodeStochasticStochasticException::test(
            bounds[HARD_CORE_A].max == -INF,
            "[ModelParameters] A hard-core is fixed at -inf" );
        model.forbid_attraction( DENSITY_B );
        bounds = model.theta_bounds();
        geode::OpenGeodeStochasticStochasticException::test(
            bounds[DENSITY_B].max == 0.,
            "[ModelParameters] A term whose attraction is forbidden is bounded "
            "by 0" );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_accepted()
    {
        geode::Logger::info( "TEST - VALID PARAMETERS ACCEPTED" );
        auto context =
            geode::build_simulation_context( point_config( point_gammas() ) );
        auto& model = *context.model;
        // NOLINTBEGIN(*-magic-numbers)
        model.set_theta( ATTRACTION_A, 0.4 );
        model.set_theta( DENSITY_A, 700. );
        // far below log( 1e-6 ): a tiny density, not a hard-core
        model.set_theta( DENSITY_B, -700. );
        geode::OpenGeodeStochasticStochasticException::test(
            model.thetas()[ATTRACTION_A] == 0.4
                && model.thetas()[DENSITY_A] == 700.
                && model.thetas()[DENSITY_B] == -700.,
            "[ModelParameters] valid parameters not set" );
        const auto energy = model.energy( *context.object_sets );
        geode::OpenGeodeStochasticStochasticException::test(
            std::isfinite( energy ),
            "[ModelParameters] energy not finite with theta = 700: ", energy );
        geode::RandomEngine engine;
        engine.set_seed( "@model-parameters-large@" );
        context.mh_sampler->walk( *context.object_sets, engine, 100 );
        // NOLINTEND(*-magic-numbers)
        geode::OpenGeodeStochasticStochasticException::test(
            !std::isnan( model.energy( *context.object_sets ) ),
            "[ModelParameters] NaN energy after a walk with theta = 700" );
        geode::Logger::info( "--> SUCCESS!" );
    }

    void test_fixed_objects_violating_hard_core()
    {
        geode::Logger::info( "TEST - FIXED OBJECTS VIOLATING A HARD-CORE" );
        // NOLINTBEGIN(*-magic-numbers)
        geode::FractureProcessBuilder fractures;
        geode::SpatialDomainConfig< 2 > domain;
        domain.min_point = geode::Point2D{ { 0., 0. } };
        domain.max_point = geode::Point2D{ { 10., 10. } };
        domain.buffer_size = 3.;
        fractures.set_domain( domain );
        auto& fset = fractures.add_fracture_set(
            "A", 0.5, std::nullopt, geode::IntensityScope::all_objects );
        fset.sampler.length.distribution_type =
            geode::UniformClosed< double >::distribution_type_static();
        fset.sampler.length.min_value = 1.;
        fset.sampler.length.max_value = 3.;
        fset.sampler.azimuth.distribution_type =
            geode::UniformClosed< double >::distribution_type_static();
        fset.sampler.azimuth.min_value = 0.;
        fset.sampler.azimuth.max_value = 180.;
        // two crossing fixed fractures, forbidden by the spacing hard-core
        fset.fixed_objects = { geode::Fracture{ geode::Point2D{ { 4., 5. } },
                                   geode::Point2D{ { 6., 5. } } },
            geode::Fracture{
                geode::Point2D{ { 5., 4. } }, geode::Point2D{ { 5., 6. } } } };
        fractures.add_minimal_spacing( "A", 0. );
        auto context = fractures.build_simulation_context();
        auto& model = *context.model;
        auto& state = *context.object_sets;
        const auto set_id = state.get_set_uuid( "A" );
        geode::RandomEngine engine;
        engine.set_seed( "@model-parameters-fixed-hard-core@" );
        const auto check_valid = [&]( double delta, std::string_view move,
                                     std::string_view when ) {
            geode::OpenGeodeStochasticStochasticException::test(
                !std::isnan( delta ) && delta > -INF,
                "[ModelParameters] invalid ", move,
                " delta with violating fixed objects ", when, ": ", delta );
        };
        const auto check_finite_deltas = [&]( std::string_view when ) {
            geode::OpenGeodeStochasticStochasticException::test(
                model.energy( state ) == INF,
                "[ModelParameters] violated hard-core energy not infinite ",
                when );
            // NOLINTNEXTLINE(*-magic-numbers)
            context.mh_sampler->walk( state, engine, 200 );
            const auto object = context.set_samplers[0]->sample( engine );
            const geode::ObjectRef< geode::OwnerSegment2D > object_ref{ object,
                set_id };
            check_valid(
                model.delta_energy_add( state, object_ref ), "add", when );
            const auto objects = free_objects( state, set_id );
            geode::OpenGeodeStochasticStochasticException::test(
                !objects.empty(), "[ModelParameters] no free fracture ", when );
            check_valid( model.delta_energy_remove( state, objects.front() ),
                "remove", when );
            check_valid(
                model.delta_energy_change( state, objects.front(), object_ref ),
                "change", when );
        };
        check_finite_deltas( "before set_thetas" );
        auto thetas = model.thetas();
        // the round trip keeps the hard-core and the observation term
        model.set_thetas( thetas );
        thetas[0] = std::log( 0.8 );
        model.set_thetas( thetas );
        // NOLINTEND(*-magic-numbers)
        check_finite_deltas( "after set_thetas" );
        geode::OpenGeodeStochasticStochasticException::test(
            model.thetas() == thetas,
            "[ModelParameters] fracture parameters not set" );
        // a huge density parameter overflows -theta * statistic to -inf:
        // with the violated hard-core (+inf), the energy must stay +inf
        // NOLINTNEXTLINE(*-magic-numbers)
        model.set_theta(
            model.term_index( model.terms().get_term_uuid( "A_p20" ) ), 1e308 );
        const auto overflow_energy = model.energy( state );
        geode::OpenGeodeStochasticStochasticException::test(
            overflow_energy == INF,
            "[ModelParameters] energy with a violated hard-core and an "
            "overflowing term should be +inf, not ",
            overflow_energy );
        // a birth crossing a fixed fracture: +inf, whatever the overflow
        const geode::OwnerSegment2D crossing{ geode::Point2D{ { 4.5, 4. } },
            geode::Point2D{ { 4.5, 6. } } };
        const auto overflow_delta = model.delta_energy_add( state,
            geode::ObjectRef< geode::OwnerSegment2D >{ crossing, set_id } );
        geode::OpenGeodeStochasticStochasticException::test(
            overflow_delta == INF,
            "[ModelParameters] birth crossing a fixed fracture with an "
            "overflowing term should be +inf, not ",
            overflow_delta );
        geode::Logger::info( "--> SUCCESS!" );
    }

    /// Fractures with every kind of term: p20 and observation terms (all
    /// objects scope, fixed fractures), p21, spacing hard-core on A and
    /// X-node interaction between A and B. No fixed object violates the
    /// hard-core.
    geode::FractureSimulationContext fracture_context(
        double p20, double p21, double x_node_beta )
    {
        // NOLINTBEGIN(*-magic-numbers)
        geode::FractureProcessBuilder fractures;
        geode::SpatialDomainConfig< 2 > domain;
        domain.min_point = geode::Point2D{ { 0., 0. } };
        domain.max_point = geode::Point2D{ { 10., 10. } };
        domain.buffer_size = 3.;
        fractures.set_domain( domain );
        for( const auto& name : { "A", "B" } )
        {
            auto& fset = fractures.add_fracture_set(
                name, p20, std::nullopt, geode::IntensityScope::all_objects );
            fset.sampler.length.distribution_type =
                geode::UniformClosed< double >::distribution_type_static();
            fset.sampler.length.min_value = 1.;
            fset.sampler.length.max_value = 3.;
            fset.sampler.azimuth.distribution_type =
                geode::UniformClosed< double >::distribution_type_static();
            fset.sampler.azimuth.min_value = 0.;
            fset.sampler.azimuth.max_value = 180.;
            fset.fixed_objects = { geode::Fracture{
                                       geode::Point2D{ { 2., 2. } },
                                       geode::Point2D{ { 4., 2. } } },
                geode::Fracture{ geode::Point2D{ { 2., 7. } },
                    geode::Point2D{ { 4., 7. } } } };
            fractures.add_intensity( name, p21 );
        }
        fractures.add_minimal_spacing( "A", 0.1 );
        fractures.add_x_node_interaction( { "A", "B" }, x_node_beta );
        // NOLINTEND(*-magic-numbers)
        return fractures.build_simulation_context();
    }

    void test_fracture_parameters_match_rebuilt_model()
    {
        geode::Logger::info(
            "TEST - FRACTURE PARAMETERS MATCH A REBUILT MODEL" );
        // NOLINTBEGIN(*-magic-numbers)
        auto modified = fracture_context( 0.5, 0.8, 0.5 );
        auto rebuilt = fracture_context( 0.7, 0.6, 0.2 );
        // round trip with observation terms and a hard-core: energy unchanged
        const auto energy = modified.model->energy( *modified.object_sets );
        geode::OpenGeodeStochasticStochasticException::test(
            std::isfinite( energy ),
            "[ModelParameters] fracture energy not finite: ", energy );
        modified.model->set_thetas( modified.model->thetas() );
        geode::OpenGeodeStochasticStochasticException::test(
            modified.model->energy( *modified.object_sets ) == energy,
            "[ModelParameters] fracture round trip changed the energy" );
        // the parameters of the rebuilt model, observation terms included
        modified.model->set_thetas( rebuilt.model->thetas() );
        geode::RandomEngine engine_modified;
        engine_modified.set_seed( "@model-parameters-fractures@" );
        geode::RandomEngine engine_rebuilt;
        engine_rebuilt.set_seed( "@model-parameters-fractures@" );
        auto& state_modified = *modified.object_sets;
        auto& state_rebuilt = *rebuilt.object_sets;
        const auto set_modified = state_modified.get_set_uuid( "A" );
        const auto set_rebuilt = state_rebuilt.get_set_uuid( "A" );
        for( const auto iteration : geode::Range{ 50 } )
        {
            geode_unused( iteration );
            modified.mh_sampler->walk( state_modified, engine_modified, 20 );
            rebuilt.mh_sampler->walk( state_rebuilt, engine_rebuilt, 20 );
            geode::OpenGeodeStochasticStochasticException::test(
                modified.model->energy( state_modified )
                    == rebuilt.model->energy( state_rebuilt ),
                "[ModelParameters] fracture energy differs from the rebuilt "
                "model" );
            const auto object =
                modified.set_samplers[0]->sample( engine_modified );
            const auto other =
                rebuilt.set_samplers[0]->sample( engine_rebuilt );
            geode::OpenGeodeStochasticStochasticException::test(
                object.vertices()[0] == other.vertices()[0]
                    && object.vertices()[1] == other.vertices()[1],
                "[ModelParameters] the two chains diverged" );
            const geode::ObjectRef< geode::OwnerSegment2D > ref_modified{
                object, set_modified
            };
            const geode::ObjectRef< geode::OwnerSegment2D > ref_rebuilt{ object,
                set_rebuilt };
            geode::OpenGeodeStochasticStochasticException::test(
                modified.model->delta_energy_add( state_modified, ref_modified )
                    == rebuilt.model->delta_energy_add(
                        state_rebuilt, ref_rebuilt ),
                "[ModelParameters] fracture delta add differs from the "
                "rebuilt model" );
            const auto objects_modified =
                free_objects( state_modified, set_modified );
            const auto objects_rebuilt =
                free_objects( state_rebuilt, set_rebuilt );
            if( objects_modified.empty() )
            {
                continue;
            }
            const auto& id_modified = objects_modified.front();
            const auto& id_rebuilt = objects_rebuilt.front();
            geode::OpenGeodeStochasticStochasticException::test(
                modified.model->delta_energy_remove(
                    state_modified, id_modified )
                        == rebuilt.model->delta_energy_remove(
                            state_rebuilt, id_rebuilt )
                    && modified.model->delta_energy_change(
                           state_modified, id_modified, ref_modified )
                           == rebuilt.model->delta_energy_change(
                               state_rebuilt, id_rebuilt, ref_rebuilt ),
                "[ModelParameters] fracture delta remove or change differs "
                "from the rebuilt model" );
        }
        // NOLINTEND(*-magic-numbers)
        geode::Logger::info( "--> SUCCESS!" );
    }

    /// A tiny but positive gamma (e.g. a density of 1 per km2 in m-2) is an
    /// ordinary term, not a hard-core.
    void test_tiny_gamma_is_not_hard_core()
    {
        geode::Logger::info( "TEST - TINY GAMMA IS NOT A HARD-CORE" );
        auto gammas = point_gammas();
        // NOLINTNEXTLINE(*-magic-numbers)
        gammas[DENSITY_B] = 1e-7;
        auto context =
            geode::build_simulation_context( point_config( gammas ) );
        const auto& term = *context.model->terms().energy_terms()[DENSITY_B];
        geode::OpenGeodeStochasticStochasticException::test(
            !term.is_hard_core()
                && term.theta() == std::log( gammas[DENSITY_B] ),
            "[ModelParameters] gamma = 1e-7 should be an ordinary term" );
        geode::Logger::info( "--> SUCCESS!" );
    }

    /// Tiny gammas on a pairwise and a single object term: the energy deltas
    /// match the energy variations and no energy is NaN along a walk.
    void test_stability_with_tiny_gammas()
    {
        geode::Logger::info( "TEST - STABILITY WITH TINY GAMMAS" );
        // NOLINTNEXTLINE(*-magic-numbers)
        for( const auto tiny : { 1e-12, 1e-300 } )
        {
            auto gammas = point_gammas();
            gammas[REPULSION_AB] = tiny;
            gammas[DENSITY_B] = tiny;
            auto context =
                geode::build_simulation_context( point_config( gammas ) );
            const auto& model = *context.model;
            auto& state = *context.object_sets;
            geode::RandomEngine engine;
            engine.set_seed( "@model-parameters-tiny@" );
            // NOLINTNEXTLINE(*-magic-numbers)
            for( const auto operation : geode::Range{ 200 } )
            {
                geode_unused( operation );
                const auto set_index = random_index( engine, 2 );
                const auto set_id =
                    state.get_set_uuid( set_index == 0 ? "A" : "B" );
                const auto before = model.energy( state );
                auto object = context.set_samplers[set_index]->sample( engine );
                const auto delta = model.delta_energy_add( state,
                    geode::ObjectRef< geode::Point2D >{ object, set_id } );
                state.add_object( std::move( object ), set_id, false );
                const auto after = model.energy( state );
                geode::OpenGeodeStochasticStochasticException::test(
                    !std::isnan( after ) && !std::isnan( delta ),
                    "[ModelParameters] NaN energy with gamma = ", tiny );
                if( std::isfinite( before ) && std::isfinite( after ) )
                {
                    geode::OpenGeodeStochasticStochasticException::test(
                        std::fabs( after - before - delta )
                            < 1e-9 * ( 1. + std::fabs( after ) ),
                        "[ModelParameters] delta inconsistent with gamma = ",
                        tiny );
                }
            }
            // NOLINTNEXTLINE(*-magic-numbers)
            context.mh_sampler->walk( state, engine, 2000 );
            geode::OpenGeodeStochasticStochasticException::test(
                !std::isnan( model.energy( state ) ),
                "[ModelParameters] NaN energy after a walk with gamma = ",
                tiny );
        }
        geode::Logger::info( "--> SUCCESS!" );
    }

} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        test_parameters_round_trip();
        test_set_parameters_matches_rebuilt_model();
        test_mh_sees_new_parameters();
        test_rejections();
        test_accepted();
        test_theta_bounds();
        test_tiny_gamma_is_not_hard_core();
        test_stability_with_tiny_gammas();
        test_fixed_objects_violating_hard_core();
        test_fracture_parameters_match_rebuilt_model();
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
