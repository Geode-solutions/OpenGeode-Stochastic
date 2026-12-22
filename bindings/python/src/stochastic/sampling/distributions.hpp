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

#include <geode/stochastic/sampling/distributions.hpp>

namespace geode
{
    namespace detail
    {
        /// Static description of a distribution, repeated by the classes
        template < typename Law >
        void define_distribution_common( pybind11::class_< Law > &python_class,
            const char *doc_is_valid,
            const char *doc_distribution_type_static,
            const char *doc_distribution_type,
            const char *doc_string )
        {
            python_class.def( "is_valid", &Law::is_valid, doc_is_valid )
                .def_static( "distribution_type_static",
                    &Law::distribution_type_static,
                    doc_distribution_type_static )
                .def( "distribution_type", &Law::distribution_type,
                    doc_distribution_type )
                .def( "string", &Law::string, doc_string );
        }
    } // namespace detail

    void define_distributions( pybind11::module &module )
    {
        pybind11::class_< DistributionType >( module, "DistributionType",
            "Name of a distribution law, e.g. \"Gaussian\" or "
            "\"VonMises\". A str is accepted wherever a DistributionType "
            "is expected." )
            .def( pybind11::init<>(),
                "Create an empty distribution type (no law)." )
            .def( pybind11::init< std::string >(), pybind11::arg( "name" ),
                "Create the distribution type of the given name." )
            .def( "get", &DistributionType::get,
                "Return the name of the distribution type." )
            .def( "matches", &DistributionType::operator==,
                pybind11::arg( "other" ),
                "Return True if other has the same name." )
            .def( "__eq__", &DistributionType::operator==,
                pybind11::is_operator(), pybind11::arg( "other" ),
                "Return True if other has the same name." )
            .def(
                "__hash__",
                []( const DistributionType &self ) {
                    return std::hash< std::string >{}( self.get() );
                },
                "Return a hash of the name." )
            .def( "__repr__", []( const DistributionType &self ) {
                return python_call_repr(
                    "DistributionType", { python_repr( self.get() ) } );
            } );
        // a distribution type can be given as a string
        pybind11::implicitly_convertible< std::string, DistributionType >();

        using UniformClosedLaw = UniformClosed< double >;
        pybind11::class_< UniformClosedLaw > uniform_closed(
            module, "UniformClosed", DOC( UniformClosed ) );
        uniform_closed.def(
            pybind11::init( []( std::optional< double > min_value,
                                std::optional< double > max_value ) {
                UniformClosedLaw law;
                detail::set_if_given( law.min_value, min_value );
                detail::set_if_given( law.max_value, max_value );
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "min_value" ) = std::nullopt,
            pybind11::arg( "max_value" ) = std::nullopt,
            "Create the law (defaults: min_value 0, max_value 1)." );
        def_readwrite_named( uniform_closed, "min_value",
            &UniformClosedLaw::min_value, DOC( UniformClosed, min_value ) );
        def_readwrite_named( uniform_closed, "max_value",
            &UniformClosedLaw::max_value, DOC( UniformClosed, max_value ) );
        detail::define_distribution_common( uniform_closed,
            DOC( UniformClosed, is_valid ),
            DOC( UniformClosed, distribution_type_static ),
            DOC( UniformClosed, distribution_type ),
            DOC( UniformClosed, string ) );
        uniform_closed.def( "__repr__", []( const UniformClosedLaw &law ) {
            return python_call_repr( "UniformClosed",
                { "min_value=" + python_repr( law.min_value ),
                    "max_value=" + python_repr( law.max_value ) } );
        } );

        using UniformClosedOpenLaw = UniformClosedOpen< double >;
        pybind11::class_< UniformClosedOpenLaw > uniform_closed_open(
            module, "UniformClosedOpen", DOC( UniformClosedOpen ) );
        uniform_closed_open.def(
            pybind11::init( []( std::optional< double > min_value,
                                std::optional< double > max_value ) {
                UniformClosedOpenLaw law;
                detail::set_if_given( law.min_value, min_value );
                detail::set_if_given( law.max_value, max_value );
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "min_value" ) = std::nullopt,
            pybind11::arg( "max_value" ) = std::nullopt,
            "Create the law (defaults: min_value 0, max_value 1)." );
        def_readwrite_named( uniform_closed_open, "min_value",
            &UniformClosedOpenLaw::min_value,
            DOC( UniformClosedOpen, min_value ) );
        def_readwrite_named( uniform_closed_open, "max_value",
            &UniformClosedOpenLaw::max_value,
            DOC( UniformClosedOpen, max_value ) );
        detail::define_distribution_common( uniform_closed_open,
            DOC( UniformClosedOpen, is_valid ),
            DOC( UniformClosedOpen, distribution_type_static ),
            DOC( UniformClosedOpen, distribution_type ),
            DOC( UniformClosedOpen, string ) );
        uniform_closed_open.def(
            "__repr__", []( const UniformClosedOpenLaw &law ) {
                return python_call_repr( "UniformClosedOpen",
                    { "min_value=" + python_repr( law.min_value ),
                        "max_value=" + python_repr( law.max_value ) } );
            } );

        pybind11::class_< Gaussian > gaussian(
            module, "Gaussian", DOC( Gaussian ) );
        gaussian.def(
            pybind11::init( []( std::optional< double > mean,
                                std::optional< double > standard_deviation ) {
                Gaussian law;
                detail::set_if_given( law.mean, mean );
                detail::set_if_given(
                    law.standard_deviation, standard_deviation );
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "mean" ) = std::nullopt,
            pybind11::arg( "standard_deviation" ) = std::nullopt,
            "Create the law (defaults: mean 0, standard_deviation 1)." );
        def_readwrite_named(
            gaussian, "mean", &Gaussian::mean, DOC( Gaussian, mean ) );
        def_readwrite_named( gaussian, "standard_deviation",
            &Gaussian::standard_deviation,
            DOC( Gaussian, standard_deviation ) );
        detail::define_distribution_common( gaussian, DOC( Gaussian, is_valid ),
            DOC( Gaussian, distribution_type_static ),
            DOC( Gaussian, distribution_type ), DOC( Gaussian, string ) );
        gaussian.def( "__repr__", []( const Gaussian &law ) {
            return python_call_repr(
                "Gaussian", { "mean=" + python_repr( law.mean ),
                                "standard_deviation="
                                    + python_repr( law.standard_deviation ) } );
        } );

        pybind11::class_< TruncatedGaussian > truncated_gaussian(
            module, "TruncatedGaussian", DOC( TruncatedGaussian ) );
        truncated_gaussian.def(
            pybind11::init( []( std::optional< double > mean,
                                std::optional< double > standard_deviation,
                                std::optional< double > min_value,
                                std::optional< double > max_value ) {
                TruncatedGaussian law;
                detail::set_if_given( law.mean, mean );
                detail::set_if_given(
                    law.standard_deviation, standard_deviation );
                law.min_value = min_value;
                law.max_value = max_value;
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "mean" ) = std::nullopt,
            pybind11::arg( "standard_deviation" ) = std::nullopt,
            pybind11::arg( "min_value" ) = std::nullopt,
            pybind11::arg( "max_value" ) = std::nullopt,
            "Create the law (defaults: mean 0, standard_deviation 1, no "
            "bounds)." );
        def_readwrite_named( truncated_gaussian, "mean",
            &TruncatedGaussian::mean, DOC( TruncatedGaussian, mean ) );
        def_readwrite_named( truncated_gaussian, "standard_deviation",
            &TruncatedGaussian::standard_deviation,
            DOC( TruncatedGaussian, standard_deviation ) );
        def_readwrite_named( truncated_gaussian, "min_value",
            &TruncatedGaussian::min_value,
            DOC( TruncatedGaussian, min_value ) );
        def_readwrite_named( truncated_gaussian, "max_value",
            &TruncatedGaussian::max_value,
            DOC( TruncatedGaussian, max_value ) );
        detail::define_distribution_common( truncated_gaussian,
            DOC( TruncatedGaussian, is_valid ),
            DOC( TruncatedGaussian, distribution_type_static ),
            DOC( TruncatedGaussian, distribution_type ),
            DOC( TruncatedGaussian, string ) );
        truncated_gaussian.def( "__repr__", []( const TruncatedGaussian &law ) {
            return python_call_repr( "TruncatedGaussian",
                { "mean=" + python_repr( law.mean ),
                    "standard_deviation="
                        + python_repr( law.standard_deviation ),
                    "min_value=" + python_repr( law.min_value ),
                    "max_value=" + python_repr( law.max_value ) } );
        } );

        pybind11::class_< VonMises > von_mises(
            module, "VonMises", DOC( VonMises ) );
        von_mises.def(
            pybind11::init( []( std::optional< double > mean,
                                std::optional< double > concentration ) {
                VonMises law;
                detail::set_if_given( law.mean, mean );
                detail::set_if_given( law.concentration, concentration );
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "mean" ) = std::nullopt,
            pybind11::arg( "concentration" ) = std::nullopt,
            "Create the law (defaults: mean 0, concentration 1)." );
        def_readwrite_named(
            von_mises, "mean", &VonMises::mean, DOC( VonMises, mean ) );
        def_readwrite_named( von_mises, "concentration",
            &VonMises::concentration, DOC( VonMises, concentration ) );
        detail::define_distribution_common( von_mises,
            DOC( VonMises, is_valid ),
            DOC( VonMises, distribution_type_static ),
            DOC( VonMises, distribution_type ), DOC( VonMises, string ) );
        von_mises.def( "__repr__", []( const VonMises &law ) {
            return python_call_repr( "VonMises",
                { "mean=" + python_repr( law.mean ),
                    "concentration=" + python_repr( law.concentration ) } );
        } );

        pybind11::class_< AxialVonMises > axial_von_mises(
            module, "AxialVonMises", DOC( AxialVonMises ) );
        axial_von_mises.def(
            pybind11::init( []( std::optional< double > mean,
                                std::optional< double > concentration ) {
                AxialVonMises law;
                detail::set_if_given( law.mean, mean );
                detail::set_if_given( law.concentration, concentration );
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "mean" ) = std::nullopt,
            pybind11::arg( "concentration" ) = std::nullopt,
            "Create the law (defaults: mean 0, concentration 1)." );
        def_readwrite_named( axial_von_mises, "mean", &AxialVonMises::mean,
            DOC( AxialVonMises, mean ) );
        def_readwrite_named( axial_von_mises, "concentration",
            &AxialVonMises::concentration,
            DOC( AxialVonMises, concentration ) );
        detail::define_distribution_common( axial_von_mises,
            DOC( AxialVonMises, is_valid ),
            DOC( AxialVonMises, distribution_type_static ),
            DOC( AxialVonMises, distribution_type ),
            DOC( AxialVonMises, string ) );
        axial_von_mises.def( "__repr__", []( const AxialVonMises &law ) {
            return python_call_repr( "AxialVonMises",
                { "mean=" + python_repr( law.mean ),
                    "concentration=" + python_repr( law.concentration ) } );
        } );

        pybind11::class_< TruncatedLogNormal > truncated_lognormal(
            module, "TruncatedLogNormal", DOC( TruncatedLogNormal ) );
        truncated_lognormal.def(
            pybind11::init( []( std::optional< double > mean,
                                std::optional< double > standard_deviation,
                                std::optional< double > min_value,
                                std::optional< double > max_value ) {
                TruncatedLogNormal law;
                detail::set_if_given( law.mean, mean );
                detail::set_if_given(
                    law.standard_deviation, standard_deviation );
                law.min_value = min_value;
                law.max_value = max_value;
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "mean" ) = std::nullopt,
            pybind11::arg( "standard_deviation" ) = std::nullopt,
            pybind11::arg( "min_value" ) = std::nullopt,
            pybind11::arg( "max_value" ) = std::nullopt,
            "Create the law (defaults: mean 0, standard_deviation 1, no "
            "bounds)." );
        def_readwrite_named( truncated_lognormal, "mean",
            &TruncatedLogNormal::mean, DOC( TruncatedLogNormal, mean ) );
        def_readwrite_named( truncated_lognormal, "standard_deviation",
            &TruncatedLogNormal::standard_deviation,
            DOC( TruncatedLogNormal, standard_deviation ) );
        def_readwrite_named( truncated_lognormal, "min_value",
            &TruncatedLogNormal::min_value,
            DOC( TruncatedLogNormal, min_value ) );
        def_readwrite_named( truncated_lognormal, "max_value",
            &TruncatedLogNormal::max_value,
            DOC( TruncatedLogNormal, max_value ) );
        detail::define_distribution_common( truncated_lognormal,
            DOC( TruncatedLogNormal, is_valid ),
            DOC( TruncatedLogNormal, distribution_type_static ),
            DOC( TruncatedLogNormal, distribution_type ),
            DOC( TruncatedLogNormal, string ) );
        truncated_lognormal.def(
            "__repr__", []( const TruncatedLogNormal &law ) {
                return python_call_repr( "TruncatedLogNormal",
                    { "mean=" + python_repr( law.mean ),
                        "standard_deviation="
                            + python_repr( law.standard_deviation ),
                        "min_value=" + python_repr( law.min_value ),
                        "max_value=" + python_repr( law.max_value ) } );
            } );

        pybind11::class_< TruncatedPowerLaw > truncated_powerlaw(
            module, "TruncatedPowerLaw", DOC( TruncatedPowerLaw ) );
        truncated_powerlaw.def(
            pybind11::init( []( std::optional< double > alpha,
                                std::optional< double > min_value,
                                std::optional< double > max_value ) {
                TruncatedPowerLaw law;
                detail::set_if_given( law.alpha, alpha );
                law.min_value = min_value;
                law.max_value = max_value;
                return law;
            } ),
            pybind11::kw_only(), pybind11::arg( "alpha" ) = std::nullopt,
            pybind11::arg( "min_value" ) = std::nullopt,
            pybind11::arg( "max_value" ) = std::nullopt,
            "Create the law (defaults: alpha 2, no bounds)." );
        def_readwrite_named( truncated_powerlaw, "alpha",
            &TruncatedPowerLaw::alpha, DOC( TruncatedPowerLaw, alpha ) );
        def_readwrite_named( truncated_powerlaw, "min_value",
            &TruncatedPowerLaw::min_value,
            DOC( TruncatedPowerLaw, min_value ) );
        def_readwrite_named( truncated_powerlaw, "max_value",
            &TruncatedPowerLaw::max_value,
            DOC( TruncatedPowerLaw, max_value ) );
        detail::define_distribution_common( truncated_powerlaw,
            DOC( TruncatedPowerLaw, is_valid ),
            DOC( TruncatedPowerLaw, distribution_type_static ),
            DOC( TruncatedPowerLaw, distribution_type ),
            DOC( TruncatedPowerLaw, string ) );
        truncated_powerlaw.def( "__repr__", []( const TruncatedPowerLaw &law ) {
            return python_call_repr( "TruncatedPowerLaw",
                { "alpha=" + python_repr( law.alpha ),
                    "min_value=" + python_repr( law.min_value ),
                    "max_value=" + python_repr( law.max_value ) } );
        } );
    }

} // namespace geode
