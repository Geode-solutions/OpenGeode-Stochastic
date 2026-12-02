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

#include <geode/stochastic/sampling/mcmc/helpers/simulation_context.hpp>

#include <absl/algorithm/container.h>

namespace
{
    bool is_length_term( const geode::EnergyTermConfig& term_config )
    {
        const auto* term =
            std::get_if< geode::SingleObjectTermConfig >( &term_config );
        return term != nullptr
               && std::holds_alternative<
                   geode::SegmentLengthInsideBoxFeatureConfig >(
                   term->object_feature );
    }
} // namespace

namespace geode
{
    namespace detail
    {
        std::vector< index_t > attraction_forbidden_by_laws(
            const SimulationContextConfig< OwnerSegment2D >& config )
        {
            std::vector< index_t > terms;
            for( const auto term : Indices{ config.model.terms } )
            {
                const auto& term_config = config.model.terms[term];
                if( !is_length_term( term_config ) )
                {
                    continue;
                }
                const auto& set_names =
                    std::get< SingleObjectTermConfig >( term_config )
                        .object_set_names;
                const auto unbounded = absl::c_any_of(
                    config.sets, [&set_names]( const auto& set ) {
                        return absl::c_linear_search( set_names, set.name )
                               && !is_bounded_length_law( set.sampler.length );
                    } );
                if( unbounded )
                {
                    terms.push_back( term );
                }
            }
            return terms;
        }
    } // namespace detail
} // namespace geode
