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

#include "../../../../common.hpp"
#include "../../../../docstrings.hpp"
#include <geode/bindings/python/doc.hpp>

#include <geode/stochastic/sampling/mcmc/proposal/object_set_dynamic_config.hpp>

namespace geode
{
    void define_object_set_dynamics( pybind11::module& module )
    {
        pybind11::class_< ObjectSetDynamicsConfig > config(
            module, "ObjectSetDynamicsConfig", DOC( ObjectSetDynamicsConfig ) );
        config.def( pybind11::init( []( std::optional< double > birth_ratio,
                                        std::optional< double > death_ratio,
                                        std::optional< double > change_ratio ) {
            ObjectSetDynamicsConfig config;
            detail::set_if_given( config.birth_ratio, birth_ratio );
            detail::set_if_given( config.death_ratio, death_ratio );
            detail::set_if_given( config.change_ratio, change_ratio );
            return config;
        } ),
            pybind11::kw_only(), pybind11::arg( "birth_ratio" ) = std::nullopt,
            pybind11::arg( "death_ratio" ) = std::nullopt,
            pybind11::arg( "change_ratio" ) = std::nullopt,
            "Create a configuration (all the ratios default to 1)." );
        def_readwrite_named( config, "birth_ratio",
            &ObjectSetDynamicsConfig::birth_ratio,
            DOC( ObjectSetDynamicsConfig, birth_ratio ) );
        def_readwrite_named( config, "death_ratio",
            &ObjectSetDynamicsConfig::death_ratio,
            DOC( ObjectSetDynamicsConfig, death_ratio ) );
        def_readwrite_named( config, "change_ratio",
            &ObjectSetDynamicsConfig::change_ratio,
            DOC( ObjectSetDynamicsConfig, change_ratio ) );
        config.def( "__repr__", []( const ObjectSetDynamicsConfig& self ) {
            return python_call_repr( "ObjectSetDynamicsConfig",
                { "birth_ratio=" + python_repr( self.birth_ratio ),
                    "death_ratio=" + python_repr( self.death_ratio ),
                    "change_ratio=" + python_repr( self.change_ratio ) } );
        } );
    }
} // namespace geode
