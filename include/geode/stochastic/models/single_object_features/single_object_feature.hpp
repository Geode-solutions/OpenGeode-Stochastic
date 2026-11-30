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

#include <geode/stochastic/spatial/spatial_domain.hpp>

namespace geode
{
    template < typename ObjectType >
    class SingleObjectFeature
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( SingleObjectFeature );

    public:
        SingleObjectFeature() = default;
        virtual ~SingleObjectFeature() = default;

        /// Contribution of the object to the energy statistic of a term,
        /// wherever it is in the extended domain.
        [[nodiscard]] virtual double energy_weight( const ObjectType& obj,
            const SpatialDomain< ObjectType::dim >& domain ) const = 0;

        /// Contribution of the object to the observed statistic of a term,
        /// i.e. inside the domain (compared with the data).
        [[nodiscard]] virtual double observed_weight( const ObjectType& obj,
            const SpatialDomain< ObjectType::dim >& domain ) const = 0;
    };

    /// Counts the objects: 1 per object in the extended domain (energy), and
    /// the share of each object inside the domain (statistic), as defined by
    /// SpatialDomainChecker::count_inside_domain. For segments, this share is
    /// counted by endpoints and does not depend on the anchor.
    template < typename ObjectType >
    class ObjectCountFeature : public SingleObjectFeature< ObjectType >
    {
    public:
        [[nodiscard]] double energy_weight( const ObjectType& /*obj*/,
            const SpatialDomain< ObjectType::dim >& /*domain*/ ) const override
        {
            return 1.;
        }

        [[nodiscard]] double observed_weight( const ObjectType& obj,
            const SpatialDomain< ObjectType::dim >& domain ) const override
        {
            return SpatialDomainChecker< ObjectType >::count_inside_domain(
                domain, obj );
        }
    };

    /// 1 if the object touches the domain (it could be observed there), 0
    /// otherwise, as defined by SpatialDomainChecker::touches_domain, for the
    /// energy and for the statistic. Used to lower the density of the free
    /// objects which could have been observed (see IntensityScope).
    template < typename ObjectType >
    class ObjectObservableFeature : public SingleObjectFeature< ObjectType >
    {
    public:
        [[nodiscard]] double energy_weight( const ObjectType& obj,
            const SpatialDomain< ObjectType::dim >& domain ) const override
        {
            return SpatialDomainChecker< ObjectType >::touches_domain(
                       domain, obj )
                       ? 1.
                       : 0.;
        }

        [[nodiscard]] double observed_weight( const ObjectType& obj,
            const SpatialDomain< ObjectType::dim >& domain ) const override
        {
            return energy_weight( obj, domain );
        }
    };

} // namespace geode