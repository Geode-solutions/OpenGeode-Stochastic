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

#include <geode/stochastic/common.hpp>

#include <geode/stochastic/sampling/distributions.hpp>

#include <geode/basic/pimpl.hpp>

namespace geode
{
    /*!
     * Random number generator of the simulations. Every sampling function of a
     * law throws an OpenGeodeException (data error) when the law is invalid
     * (see its is_valid).
     */
    class opengeode_stochastic_stochastic_api RandomEngine
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( RandomEngine );

    public:
        /*!
         * Create a generator with a random (non reproducible) seed; call
         * set_seed to get a reproducible sequence.
         */
        explicit RandomEngine();
        ~RandomEngine();

        /*!
         * Reseed the generator with an integer: the same number gives the same
         * sequence of samples.
         */
        void set_seed( uint64_t number );
        /*!
         * Reseed the generator from a word: the seed is a stable hash of the
         * word, the same across runs and platforms, so the same word gives the
         * same sequence of samples.
         */
        void set_seed( std::string_view word );

        /*!
         * Sample a value of a uniform law: in [min_value, max_value] for a
         * UniformClosed law, in [min_value, max_value) for a UniformClosedOpen
         * one.
         * @exception OpenGeodeException if the law is invalid (data error)
         */
        template < typename Type >
        Type sample_uniform( const UniformClosed< Type >& law );

        /*!
         * Sample a value of a uniform law: in [min_value, max_value] for a
         * UniformClosed law, in [min_value, max_value) for a UniformClosedOpen
         * one.
         * @exception OpenGeodeException if the law is invalid (data error)
         */
        template < typename Type >
        Type sample_uniform( const UniformClosedOpen< Type >& law );

        /*!
         * Sample a value of the Gaussian law; requires a finite mean and a
         * finite standard deviation > 0.
         * @exception OpenGeodeException if the law is invalid or gives a sample
         * out of the double range (data error)
         */
        double sample_gaussian( const Gaussian& law );
        /*!
         * Sample a value of the Gaussian law truncated to [min_value,
         * max_value] (inverse CDF method); requires a valid law (see
         * TruncatedGaussian::is_valid).
         * @exception OpenGeodeException if the law is invalid, its range is too
         * far in the tail of the normal law, or it gives a sample out of the
         * double range (data error)
         */
        double sample_truncated_gaussian( const TruncatedGaussian& law );

        /*!
         * Sample an angle in radians, in [0, 2*pi), of the Von Mises law.
         * @exception OpenGeodeException if the law is invalid (data error)
         */
        double sample_von_mises( const VonMises& law );
        /*!
         * Sample an axis in radians, in [0, pi), of the axial Von Mises law.
         * @exception OpenGeodeException if the law is invalid (data error)
         */
        double sample_axial_von_mises( const AxialVonMises& law );

        /*!
         * Sample a value of the log-normal law truncated to [min_value,
         * max_value]; requires a valid law (see TruncatedLogNormal::is_valid).
         * @exception OpenGeodeException if the law is invalid, its range is too
         * far in the tail of the normal law, or it gives a sample out of the
         * double range (data error)
         */
        double sample_truncated_lognormal( const TruncatedLogNormal& law );
        /*!
         * Sample a value of the power law truncated to [min_value, max_value];
         * requires alpha > 0, min_value < max_value and a finite max_value when
         * alpha <= 1.
         * @exception OpenGeodeException if the law is invalid or gives a sample
         * out of the double range (data error)
         */
        double sample_truncated_powerlaw( const TruncatedPowerLaw& law );

        /*!
         * Return the natural logarithm of a value drawn uniformly in (0, 1]: a
         * value <= 0.
         */
        double sample_log();

        /*!
         * Return true with the given probability, which must be in [0, 1].
         * @exception OpenGeodeException if the probability is not in [0, 1]
         * (data error)
         */
        bool sample_bernoulli( double probability_of_success );

    private:
        IMPLEMENTATION_MEMBER( impl_ );
    };
} // namespace geode