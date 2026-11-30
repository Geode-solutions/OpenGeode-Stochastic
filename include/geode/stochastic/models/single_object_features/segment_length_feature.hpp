/*
 * Copyright (c) 2019 - 2026 Geode-solutions
 *
 * Permission is hereby granted, free of charge, to any person obtaining a
 * copy of this software and associated documentation files (the
 * "Software"), to deal in the Software without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish,
 * distribute, sublicense, and/or sell copies of the Software, and to permit
 * persons to whom the Software is furnished to do so, subject to the
 * following conditions:
 *
 * The above copyright notice and this permission notice shall be included
 * in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
 * OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 * MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN
 * NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
 * DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
 * OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
 * USE OR OTHER DEALINGS IN THE SOFTWARE.
 *
 */
#pragma once

#include <geode/stochastic/models/single_object_features/single_object_feature.hpp>

namespace geode
{
    /*!
     * Length of the segments divided by a characteristic length: the whole
     * length for the energy, the length inside the domain for the observed
     * statistic.
     * Known limit: the energy weight is not bounded when the length law is not
     * (no max_value). A term parameter gamma > 1 (theta > 0) then gives a non
     * integrable model; it is not refused yet.
     */
    class opengeode_stochastic_stochastic_api SegmentLengthInsideBoxFeature
        : public SingleObjectFeature< OwnerSegment2D >
    {
    public:
        explicit SegmentLengthInsideBoxFeature( double characteristic_length );

        [[nodiscard]] double energy_weight( const OwnerSegment2D& segment,
            const SpatialDomain< 2 >& domain ) const override;
        [[nodiscard]] double observed_weight( const OwnerSegment2D& segment,
            const SpatialDomain< 2 >& domain ) const override;

    private:
        double inv_length_;
    };
} // namespace geode