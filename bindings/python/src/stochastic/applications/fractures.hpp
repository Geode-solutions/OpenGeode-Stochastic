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

#include <geode/stochastic/applications/fractures.hpp>
#include <pybind11/native_enum.h>

namespace geode
{
    void define_fracture_process_builder( pybind11::module& module )
    {
        pybind11::native_enum< IntensityScope >(
            module, "IntensityScope", "enum.Enum", DOC( IntensityScope ) )
            .value( "free_objects", IntensityScope::free_objects )
            .value( "all_objects", IntensityScope::all_objects )
            .finalize();
        pybind11::class_< FractureProcessBuilder >(
            module, "FractureProcessBuilder", DOC( FractureProcessBuilder ) )
            .def( pybind11::init<>(), "Create a builder with no domain and no "
                                      "fracture set." )
            .def( "__repr__",
                []( const FractureProcessBuilder& ) {
                    return "FractureProcessBuilder()";
                } )
            .def( "set_domain", &FractureProcessBuilder::set_domain,
                pybind11::arg( "domain" ),
                DOC( FractureProcessBuilder, set_domain ) )
            .def( "add_fracture_set", &FractureProcessBuilder::add_fracture_set,
                pybind11::arg( "name" ), pybind11::arg( "p20" ),
                pybind11::arg( "expected_count" ) = std::nullopt,
                pybind11::arg_v( "scope", IntensityScope::free_objects,
                    "IntensityScope.free_objects" ),
                pybind11::return_value_policy::reference_internal,
                DOC( FractureProcessBuilder,
                    add_fracture_set ) " The returned Segment2DSetDefinition "
                                       "takes the observed fractures with "
                                       "add_fixed_segment." )
            .def( "add_intensity", &FractureProcessBuilder::add_intensity,
                pybind11::arg( "set_name" ), pybind11::arg( "p21" ),
                pybind11::arg( "expected_total_length" ) = std::nullopt,
                DOC( FractureProcessBuilder, add_intensity ) )
            .def( "add_minimal_spacing",
                &FractureProcessBuilder::add_minimal_spacing,
                pybind11::arg( "set_name" ), pybind11::arg( "minimal_spacing" ),
                pybind11::arg( "expected_count" ) = std::nullopt,
                DOC( FractureProcessBuilder, add_minimal_spacing ) )
            .def( "add_x_node_interaction",
                &FractureProcessBuilder::add_x_node_interaction,
                pybind11::arg( "set_names" ), pybind11::arg( "beta" ),
                pybind11::arg( "expected_count" ) = std::nullopt,
                DOC( FractureProcessBuilder, add_x_node_interaction ) )
            .def( "expected_statistics",
                &FractureProcessBuilder::expected_statistics,
                pybind11::return_value_policy::copy,
                DOC( FractureProcessBuilder,
                    expected_statistics ) " Returned as a copy, to give to "
                                          "validate_statistics." )
            .def(
                "build_simulation_runner",
                []( const FractureProcessBuilder& self ) {
                    return FractureSimulationRunner{
                        self.build_simulation_context()
                    };
                },
                pybind11::call_guard< pybind11::gil_scoped_release >(),
                "Create a simulation runner from the current definition (the "
                "builder can still be modified, which does not change the "
                "runner). Raise an OpenGeodeDataError if the domain, a set or "
                "a term is invalid." );
    }
} // namespace geode
