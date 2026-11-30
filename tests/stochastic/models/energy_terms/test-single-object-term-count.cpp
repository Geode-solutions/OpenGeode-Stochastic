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
#include <geode/stochastic/models/energy_terms/energy_term_builder.hpp>
#include <geode/stochastic/models/energy_terms/energy_term_config.hpp>

#include <geode/stochastic/models/single_object_features/single_object_feature_config.hpp>

#include <geode/geometry/point.hpp>
#include <geode/stochastic/spatial/object_sets.hpp>
#include <geode/stochastic/spatial/spatial_domain.hpp>
namespace
{
    const std::string set_name{ "segments" };

    geode::uuid init_object_set( geode::ObjectSets< geode::Point2D >& pattern )
    {
        geode::Point2D p1{ { 0., 0. } };
        geode::Point2D p2{ { 1., 1. } };
        geode::Point2D p_buffer{ { 1.3, 0.1 } };

        auto set_id = pattern.add_set( set_name );
        pattern.add_object( std::move( p1 ), set_id, false );
        pattern.add_object( std::move( p2 ), set_id, false );
        pattern.add_object(
            std::move( p_buffer ), set_id, false ); // buffer last

        return set_id;
    }

    geode::SpatialDomain< 2 > init_domain()
    {
        geode::BoundingBox2D box;
        box.add_point( geode::Point2D{ { -1.0, -1.0 } } );
        box.add_point( geode::Point2D{ { 1.0, 1.0 } } );
        return geode::SpatialDomain< 2 >{ box, 0.5 };
    }

    void run_density_test( const geode::SingleObjectTermConfig& term_config,
        const geode::ObjectSets< geode::Point2D >& pattern,
        const geode::SpatialDomain< 2 >& domain )
    {
        auto term = geode::build_energy_term< geode::Point2D >(
            term_config, pattern, domain );
        auto lambda = term_config.lambda;
        const auto& set_id = pattern.get_set_uuid( set_name );

        auto neg_log_lambda = -std::log( lambda );
        double expected_add =
            ( lambda > 0. ? neg_log_lambda
                          : std::numeric_limits< double >::infinity() );
        double expected_remove = ( lambda > 0. ? -neg_log_lambda : 0. );

        // --- Energy: all the objects of the extended domain (2 in the
        // VOI + 1 in the buffer)
        double expected_total =
            ( lambda > 0. ? neg_log_lambda * 3.
                          : std::numeric_limits< double >::infinity() );
        double total = term->energy( pattern );
        geode::OpenGeodeStochasticStochasticException::test(
            total == expected_total, "[DensityTerm] energy wrong" );

        // --- Statistic: only the objects anchored in the VOI
        geode::OpenGeodeStochasticStochasticException::test(
            term->observed_statistic( pattern ) == 2.,
            "[DensityTerm] statistic wrong" );

        // --- Delta add inside VOI
        geode::Point2D p_inside{ { 0.5, 0.5 } };
        geode::ObjectRef< geode::Point2D > ref_inside{ p_inside, set_id };
        double delta = term->delta_energy_add( pattern, ref_inside );
        geode::OpenGeodeStochasticStochasticException::test(
            delta == expected_add,
            "[DensityTerm] delta_energy_add inside VOI wrong" );

        // --- Delta add in buffer (outside VOI)
        geode::Point2D p_buffer{ { 1.3, 0.0 } };
        geode::ObjectRef< geode::Point2D > ref_buffer{ p_buffer, set_id };
        delta = term->delta_energy_add( pattern, ref_buffer );
        geode::OpenGeodeStochasticStochasticException::test(
            delta == expected_add,
            "[DensityTerm] delta_energy_add outside VOI wrong, delta ", delta );

        // --- Delta remove anchored object
        geode::ObjectId obj_id{ 0, false, set_id };
        delta = term->delta_energy_remove( pattern, obj_id );
        geode::OpenGeodeStochasticStochasticException::test(
            delta == expected_remove,
            "[DensityTerm] delta_energy_remove wrong" );

        // --- Delta change anchored → buffer
        geode::ObjectRef< geode::Point2D > new_buffer{ p_buffer, set_id };
        delta = term->delta_energy_change( pattern, obj_id, new_buffer );
        geode::OpenGeodeStochasticStochasticException::test( delta == 0.,
            "[DensityTerm] delta_energy_change anchored → buffer wrong, delta",
            delta );

        // --- Delta change anchored → anchored
        geode::Point2D p_anchored{ { 0.1, 0.1 } };
        geode::ObjectRef< geode::Point2D > new_anchored{ p_anchored, set_id };
        delta = term->delta_energy_change( pattern, obj_id, new_anchored );
        geode::OpenGeodeStochasticStochasticException::test( delta == 0,
            "[DensityTerm] delta_energy_change anchored → anchored wrong, "
            "delta ",
            delta );

        // --- Delta change buffer → anchored
        geode::ObjectId buffer_id{ 2, false, set_id };
        delta = term->delta_energy_change( pattern, buffer_id, ref_inside );
        geode::OpenGeodeStochasticStochasticException::test( delta == 0,
            "[DensityTerm] delta_energy_change buffer → anchored wrong, delta ",
            delta );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::debug );

        geode::ObjectSets< geode::Point2D > pattern;
        auto set_id = init_object_set( pattern );
        auto domain = init_domain();
        geode::SingleObjectTermConfig term_config;
        geode::ObjectCountFeatureConfig object_density;

        term_config.term_name = "density";
        term_config.object_set_names = { set_name };
        term_config.lambda = 0.5;
        term_config.object_feature = object_density;

        // Test different lambda values including near-zero
        run_density_test( term_config, pattern, domain );
        term_config.lambda = geode::GLOBAL_EPSILON;
        run_density_test( term_config, pattern, domain );
        term_config.lambda = 100.0021165;
        run_density_test( term_config, pattern, domain );
        term_config.lambda = 0.;
        run_density_test( term_config, pattern, domain ); // zero lambda
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }

    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        geode::ObjectSets< geode::Point2D > pattern;
        auto set_id = init_object_set( pattern );
        auto domain = init_domain();

        geode::SingleObjectTermConfig term_config;

        term_config.term_name = "zero";
        term_config.object_set_names = { set_name };
        term_config.lambda = -geode::GLOBAL_EPSILON;
        term_config.object_feature = geode::ObjectCountFeatureConfig{};

        auto term = geode::build_energy_term< geode::Point2D >(
            term_config, pattern, domain );

        geode::Logger::info( "TEST FAILED" );
        return 1;
    }
    catch( geode::OpenGeodeException& expt )
    {
        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
}