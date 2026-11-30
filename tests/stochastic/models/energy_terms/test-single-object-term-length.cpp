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
#include <geode/geometry/point.hpp>
#include <geode/stochastic/models/energy_terms/energy_term_builder.hpp>
#include <geode/stochastic/models/energy_terms/energy_term_config.hpp>

#include <geode/stochastic/models/single_object_features/single_object_feature_config.hpp>
#include <geode/stochastic/spatial/object_sets.hpp>
#include <geode/stochastic/spatial/spatial_domain.hpp>
namespace
{
    const std::string set_name{ "segments" };

    geode::uuid init_segment_set(
        geode::ObjectSets< geode::OwnerSegment2D >& pattern )
    {
        using Segment = geode::OwnerSegment2D;

        // Fully inside domain
        Segment s1{ geode::Point2D{ { -0.5, 0.0 } },
            geode::Point2D{ { 0.5, 0.0 } } }; // length = 1.0

        // Partially inside domain
        Segment s2{ geode::Point2D{ { -1.5, 0.0 } },
            geode::Point2D{ { -0.5, 0.0 } } }; // length = 1.0

        // Fully outside domain (buffer)
        Segment s_buffer{ geode::Point2D{ { 1.2, 0.5 } },
            geode::Point2D{ { 1.2, -0.5 } } }; // length = 1.0

        auto set_id = pattern.add_set( set_name );
        pattern.add_object( std::move( s1 ), set_id, false );
        pattern.add_object( std::move( s2 ), set_id, false );
        pattern.add_object( std::move( s_buffer ), set_id, false );

        return set_id;
    }

    geode::SpatialDomain< 2 > init_domain()
    {
        geode::BoundingBox2D box;
        box.add_point( geode::Point2D{ { -1.0, -1.0 } } );
        box.add_point( geode::Point2D{ { 1.0, 1.0 } } );
        return geode::SpatialDomain< 2 >{ box, 0.5 };
    }

    void run_intensity_test( const geode::SingleObjectTermConfig& term_config,
        const geode::ObjectSets< geode::OwnerSegment2D >& pattern,
        const geode::SpatialDomain< 2 >& domain,
        double characteristic_length )
    {
        auto term = build_energy_term( term_config, pattern, domain );
        const auto& set_id = pattern.get_set_uuid( set_name );
        const double neg_log_lambda =
            ( term_config.lambda > 0.
                    ? -std::log( term_config.lambda )
                    : std::numeric_limits< double >::infinity() );

        // Energy: full length of all the segments of the extended domain
        const double total_length = 3.0;
        const double scaled_total = total_length / characteristic_length;
        // Statistic: length clipped inside the VOI
        // s1: 1.0, s2: 0.5, s_buffer: 0.0
        const double clipped_length = 1.5;

        const double expected_total =
            ( term_config.lambda > 0.
                    ? neg_log_lambda * scaled_total
                    : std::numeric_limits< double >::infinity() );

        // --- Energy
        double total = term->energy( pattern );
        geode::OpenGeodeStochasticStochasticException::test(
            total == expected_total, "[IntensityTerm] energy wrong" );

        // --- Statistic
        geode::OpenGeodeStochasticStochasticException::test(
            std::fabs( term->observed_statistic( pattern )
                       - clipped_length / characteristic_length )
                < geode::GLOBAL_EPSILON,
            "[IntensityTerm] statistic wrong" );

        // --- Delta add (segment fully inside)
        geode::OwnerSegment2D s_inside{ geode::Point2D{ { 0.0, -0.5 } },
            geode::Point2D{ { 0.0, 0.5 } } }; // length 1
        geode::ObjectRef< geode::OwnerSegment2D > ref_inside{ s_inside,
            set_id };

        double expected_add =
            ( term_config.lambda > 0.
                    ? neg_log_lambda * ( 1.0 / characteristic_length )
                    : std::numeric_limits< double >::infinity() );

        double delta = term->delta_energy_add( pattern, ref_inside );
        geode::OpenGeodeStochasticStochasticException::test(
            delta == expected_add,
            "[IntensityTerm] delta_energy_add inside wrong" );

        // --- Delta add outside domain
        geode::OwnerSegment2D s_outside{ geode::Point2D{ { 0.0, -1.2 } },
            geode::Point2D{ { 1.0, -1.2 } } };
        geode::ObjectRef< geode::OwnerSegment2D > ref_out{ s_outside, set_id };

        delta = term->delta_energy_add( pattern, ref_out );
        geode::OpenGeodeStochasticStochasticException::test(
            delta == expected_add,
            "[IntensityTerm] delta_energy_add outside wrong - delta ", delta );

        // --- Delta remove (first segment)
        geode::ObjectId obj_id{ 0, false, set_id };
        double expected_remove =
            ( term_config.lambda > 0. ? -expected_add : 0.0 );

        delta = term->delta_energy_remove( pattern, obj_id );
        geode::OpenGeodeStochasticStochasticException::test(
            delta == expected_remove,
            "[IntensityTerm] delta_energy_remove wrong" );

        // --- Delta change: inside → outside
        delta = term->delta_energy_change( pattern, obj_id, ref_out );
        geode::OpenGeodeStochasticStochasticException::test( delta == 0.,
            "[IntensityTerm] delta_energy_change inside → outside wrong", delta,
            " ", expected_add, expected_remove );

        // --- Delta change: outside → inside
        geode::ObjectId buffer_id{ 2, false, set_id };
        delta = term->delta_energy_change( pattern, buffer_id, ref_inside );
        geode::OpenGeodeStochasticStochasticException::test( delta == 0.,
            "[IntensityTerm] delta_energy_change outside → inside wrong", delta,
            " ", expected_add );

        // --- Delta change: inside → inside (same length)
        geode::OwnerSegment2D s_same{ geode::Point2D{ { -0.2, 0.0 } },
            geode::Point2D{ { 0.8, 0.0 } } }; // length still 1
        geode::ObjectRef< geode::OwnerSegment2D > ref_same{ s_same, set_id };

        delta = term->delta_energy_change( pattern, obj_id, ref_same );
        geode::OpenGeodeStochasticStochasticException::test( delta == 0.0,
            "[IntensityTerm] delta_energy_change inside→inside wrong" );
    }
} // namespace
int main()
{
    try
    {
        geode::OpenGeodeStochasticStochasticLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::debug );

        geode::ObjectSets< geode::OwnerSegment2D > pattern;
        auto set_id = init_segment_set( pattern );
        auto domain = init_domain();

        const double L0 = 1.0;

        geode::SingleObjectTermConfig term_config;
        geode::SegmentLengthInsideBoxFeatureConfig object_length{ L0 };

        term_config.term_name = "intensity";
        term_config.object_set_names = { set_name };
        term_config.lambda = 0.5;
        term_config.object_feature = object_length;

        run_intensity_test( term_config, pattern, domain, L0 );
        term_config.lambda = geode::GLOBAL_EPSILON;
        run_intensity_test( term_config, pattern, domain, L0 );
        term_config.lambda = 50.0;
        run_intensity_test( term_config, pattern, domain, L0 );
        term_config.lambda = 0.0;
        run_intensity_test( term_config, pattern, domain, L0 );
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}