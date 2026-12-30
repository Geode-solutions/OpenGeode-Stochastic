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

#include <geode/stochastic/spatial/spatial_domain.hpp>

namespace geode
{
    template < geode::index_t dimension >
    void declare_spatial_domain( pybind11::module &module )
    {
        using Domain = geode::SpatialDomain< dimension >;
        using BBox = geode::BoundingBox< dimension >;

        const auto pyclass_name =
            absl::StrCat( "SpatialDomain", std::to_string( dimension ), "D" );

        pybind11::class_< Domain >(
            module, pyclass_name.c_str(), DOC( SpatialDomain ) )
            .def( pybind11::init< const BBox &, double >(),
                pybind11::arg( "domain" ), pybind11::arg( "buffer_size" ),
                DOC( SpatialDomain, SpatialDomain ) )
            .def( "box", &Domain::box,
                pybind11::return_value_policy::reference_internal,
                DOC( SpatialDomain, box ) )
            .def( "extended_box", &Domain::extended_box,
                pybind11::return_value_policy::reference_internal,
                DOC( SpatialDomain, extended_box ) )
            .def( "buffer_size", &Domain::buffer_size,
                DOC( SpatialDomain, buffer_size ) )
            .def( "contains", &Domain::contains, pybind11::arg( "point" ),
                DOC( SpatialDomain, contains ) )
            .def( "extended_contains", &Domain::extended_contains,
                pybind11::arg( "point" ),
                DOC( SpatialDomain, extended_contains ) )
            .def(
                "n_volume", &Domain::n_volume, DOC( SpatialDomain, n_volume ) )
            .def( "extended_n_volume", &Domain::extended_n_volume,
                DOC( SpatialDomain, extended_n_volume ) )
            .def( "string", &Domain::string, DOC( SpatialDomain, string ) )
            .def( "__repr__", [pyclass_name]( const Domain &self ) {
                return python_call_repr( pyclass_name,
                    { "domain=" + python_repr( self.box() ),
                        "buffer_size=" + python_repr( self.buffer_size() ) } );
            } );
    }

    template < geode::index_t dimension >
    void define_spatial_domain_config( pybind11::module_ &module )
    {
        using DomainConfig = geode::SpatialDomainConfig< dimension >;
        const auto pyclass_name =
            absl::StrCat( "SpatialDomainConfig", dimension, "D" );

        pybind11::class_< DomainConfig > config(
            module, pyclass_name.c_str(), DOC( SpatialDomainConfig ) );
        config.def(
            pybind11::init( []( std::optional< Point< dimension > > min_point,
                                std::optional< Point< dimension > > max_point,
                                std::optional< double > buffer_size ) {
                DomainConfig config;
                detail::set_if_given( config.min_point, min_point );
                detail::set_if_given( config.max_point, max_point );
                detail::set_if_given( config.buffer_size, buffer_size );
                return config;
            } ),
            pybind11::kw_only(), pybind11::arg( "min_point" ) = std::nullopt,
            pybind11::arg( "max_point" ) = std::nullopt,
            pybind11::arg( "buffer_size" ) = std::nullopt,
            "Create a configuration (defaults: both corners at the origin, "
            "which is not a valid domain, and buffer_size 0)." );
        def_readwrite_named( config, "min_point", &DomainConfig::min_point,
            DOC( SpatialDomainConfig, min_point ) );
        def_readwrite_named( config, "max_point", &DomainConfig::max_point,
            DOC( SpatialDomainConfig, max_point ) );
        def_readwrite_named( config, "buffer_size", &DomainConfig::buffer_size,
            DOC( SpatialDomainConfig, buffer_size ) );
        config
            .def( "string", &DomainConfig::string,
                DOC( SpatialDomainConfig, string ) )
            .def( "__repr__", [pyclass_name]( const DomainConfig &self ) {
                return python_call_repr( pyclass_name,
                    { "min_point=" + python_repr( self.min_point ),
                        "max_point=" + python_repr( self.max_point ),
                        "buffer_size=" + python_repr( self.buffer_size ) } );
            } );
    }

    void define_spatial_domain( pybind11::module &module )
    {
        declare_spatial_domain< 2 >( module );
        declare_spatial_domain< 3 >( module );
        define_spatial_domain_config< 2 >( module );
        define_spatial_domain_config< 3 >( module );
    }
} // namespace geode
