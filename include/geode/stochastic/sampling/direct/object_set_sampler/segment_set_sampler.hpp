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

#include <geode/stochastic/sampling/direct/double_sampler.hpp>
#include <geode/stochastic/sampling/direct/object_set_sampler/object_set_sampler.hpp>

namespace geode
{
    template <>
    struct ObjectSamplerConfig< OwnerSegment2D >
    {
        // translation step: move_ratio * segment length
        // NOLINTNEXTLINE(*-magic-numbers)
        double move_ratio{ 0.1 };

        // relative weights of the change moves
        double translation_ratio{ 1. };
        // new azimuth drawn from its distribution, anchor and length kept
        double rotation_ratio{ 1. };
        // new length drawn from its distribution, anchor and azimuth kept
        double stretch_ratio{ 1. };

        DoubleSampler::DistributionDescription length{ "length" };

        // Azimuth in radians, measured clockwise from the y axis (north):
        // direction (sin(azimuth), cos(azimuth)). It is an axis: azimuth and
        // azimuth + pi give the same family of segments. AxialVonMises is the
        // law of an axis; VonMises suits only concentrated families (see
        // VonMises). A segment goes from its anchor, the first vertex, to
        // anchor + length * direction, and is in the domain if its anchor is.
        // With an axis law in [0, pi[, the anchor is the west end (the south
        // end of a north-south segment): orient observed segments the same
        // way so that their statistics are counted with the same rule.
        DoubleSampler::DistributionDescription azimuth{ "azimuth" };
    };

    class UniformSegmentSetSampler : public ObjectSetSampler< OwnerSegment2D >
    {
    public:
        UniformSegmentSetSampler( const SpatialDomain< 2 >& domain,
            const ObjectSamplerConfig< OwnerSegment2D >& config );

        [[nodiscard]] OwnerSegment2D sample(
            RandomEngine& engine ) const override;

        [[nodiscard]] OwnerSegment2D change(
            const OwnerSegment2D& obj, RandomEngine& engine ) const override;

    private:
        [[nodiscard]] bool is_valid_object(
            const OwnerSegment2D& obj ) const override;

        [[nodiscard]] OwnerSegment2D translate(
            const OwnerSegment2D& obj, RandomEngine& engine ) const;

        [[nodiscard]] OwnerSegment2D rotate(
            const OwnerSegment2D& obj, RandomEngine& engine ) const;

        [[nodiscard]] OwnerSegment2D stretch(
            const OwnerSegment2D& obj, RandomEngine& engine ) const;

    private:
        const SpatialDomain< 2 >& domain_;
        DoubleSampler::Distribution length_;
        DoubleSampler::Distribution azimuth_;
        double move_ratio_;
        double translation_probability_;
        double rotation_probability_;
    };

    /// True if the length law has a finite maximal value (a Gaussian has
    /// none, even with a max_value): segments never exceed it.
    [[nodiscard]] opengeode_stochastic_stochastic_api bool
        is_bounded_length_law(
            const DoubleSampler::DistributionDescription& length );
} // namespace geode