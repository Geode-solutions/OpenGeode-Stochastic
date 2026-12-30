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

#include "../../common.hpp"
#include "../../docstrings.hpp"
#include <geode/bindings/python/doc.hpp>

#include <geode/stochastic/sampling/random_engine.hpp>

namespace geode
{
    void define_random_engine( pybind11::module &module )
    {
        pybind11::class_< RandomEngine >(
            module, "RandomEngine", DOC( RandomEngine ) )
            .def( pybind11::init<>(), DOC( RandomEngine, RandomEngine ) )
            .def( "set_seed",
                pybind11::overload_cast< uint64_t >( &RandomEngine::set_seed ),
                pybind11::arg( "number" ),
                DOC( RandomEngine, set_seed__number ) )
            .def( "set_seed",
                pybind11::overload_cast< std::string_view >(
                    &RandomEngine::set_seed ),
                pybind11::arg( "word" ), DOC( RandomEngine, set_seed__word ) )
            .def(
                "sample_uniform_closed",
                []( RandomEngine &self, const UniformClosed< double > &law ) {
                    return self.sample_uniform( law );
                },
                pybind11::arg( "law" ), DOC( RandomEngine, sample_uniform ) )
            .def(
                "sample_uniform_closed_open",
                []( RandomEngine &self,
                    const UniformClosedOpen< double > &law ) {
                    return self.sample_uniform( law );
                },
                pybind11::arg( "law" ), DOC( RandomEngine, sample_uniform ) )
            .def( "sample_gaussian", &RandomEngine::sample_gaussian,
                pybind11::arg( "law" ), DOC( RandomEngine, sample_gaussian ) )
            .def( "sample_truncated_gaussian",
                &RandomEngine::sample_truncated_gaussian,
                pybind11::arg( "law" ),
                DOC( RandomEngine, sample_truncated_gaussian ) )
            .def( "sample_von_mises", &RandomEngine::sample_von_mises,
                pybind11::arg( "law" ), DOC( RandomEngine, sample_von_mises ) )
            .def( "sample_axial_von_mises",
                &RandomEngine::sample_axial_von_mises, pybind11::arg( "law" ),
                DOC( RandomEngine, sample_axial_von_mises ) )
            .def( "sample_truncated_lognormal",
                &RandomEngine::sample_truncated_lognormal,
                pybind11::arg( "law" ),
                DOC( RandomEngine, sample_truncated_lognormal ) )
            .def( "sample_truncated_powerlaw",
                &RandomEngine::sample_truncated_powerlaw,
                pybind11::arg( "law" ),
                DOC( RandomEngine, sample_truncated_powerlaw ) )
            .def( "sample_log", &RandomEngine::sample_log,
                DOC( RandomEngine, sample_log ) )
            .def( "sample_bernoulli", &RandomEngine::sample_bernoulli,
                pybind11::arg( "probability_of_success" ),
                DOC( RandomEngine, sample_bernoulli ) )
            .def( "__repr__", []( const RandomEngine & ) {
                return "RandomEngine()";
            } );
    }
} // namespace geode
