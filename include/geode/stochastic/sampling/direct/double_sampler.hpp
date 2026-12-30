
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

#include <geode/stochastic/sampling/distributions.hpp>

#include <variant>

namespace geode
{
    class RandomEngine;
} // namespace geode

namespace geode
{

    /*!
     * Creation of the laws of a real value from their description, and sampling
     * of these laws.
     */
    struct opengeode_stochastic_stochastic_api DoubleSampler
    {
        using Distribution = std::variant< UniformClosed< double >,
            UniformClosedOpen< double >,
            Gaussian,
            TruncatedGaussian,
            VonMises,
            AxialVonMises,
            TruncatedLogNormal,
            TruncatedPowerLaw >;

        /*!
         * Description of a law of a real value: its type and the parameters it
         * uses (see DoubleSampler::create_distribution). Parameters that are
         * std::nullopt are not given.
         */
        struct DistributionDescription
        {
            explicit DistributionDescription( absl::string_view name_in )
                : name{ name_in }
            {
            }

            DistributionDescription() = default;

            /*!
             * Name of the distribution, used in messages.
             */
            std::string name{ "default_distribution" };
            /*!
             * Type of the law: "UniformClosed", "UniformClosedOpen",
             * "Gaussian", "TruncatedGaussian", "VonMises", "AxialVonMises",
             * "TruncatedLogNormal" or "TruncatedPowerLaw".
             */
            DistributionType distribution_type;

            /*!
             * Lower bound (uniform and truncated laws).
             */
            std::optional< double > min_value;
            /*!
             * Upper bound (uniform and truncated laws).
             */
            std::optional< double > max_value;
            /*!
             * Mean (Gaussian, TruncatedGaussian, VonMises, AxialVonMises,
             * TruncatedLogNormal).
             */
            std::optional< double > mean;
            /*!
             * Standard deviation (Gaussian, TruncatedGaussian,
             * TruncatedLogNormal).
             */
            std::optional< double > standard_deviation;
            /*!
             * Concentration parameter of the VonMises and AxialVonMises laws.
             */
            std::optional< double > kappa;
            /*!
             * Exponent of the TruncatedPowerLaw law.
             */
            std::optional< double > alpha;

            /*!
             * Return a readable description of the law, one line per given
             * parameter.
             */
            [[nodiscard]] std::string string() const
            {
                auto message = absl::StrCat( "Distribution - ", name );
                absl::StrAppend( &message,
                    "\n\t - distribution type: ", distribution_type.get() );
                if( min_value.has_value() )
                {
                    absl::StrAppend(
                        &message, "\n\t - min value: ", min_value.value() );
                }
                if( max_value.has_value() )
                {
                    absl::StrAppend(
                        &message, "\n\t - max value: ", max_value.value() );
                }
                if( mean.has_value() )
                {
                    absl::StrAppend(
                        &message, "\n\t - mean value: ", mean.value() );
                }
                if( standard_deviation.has_value() )
                {
                    absl::StrAppend( &message,
                        "\n\t - std value: ", standard_deviation.value() );
                }
                if( kappa.has_value() )
                {
                    absl::StrAppend( &message,
                        "\n\t - kappa (von mises concentration) value: ",
                        kappa.value() );
                }
                if( alpha.has_value() )
                {
                    absl::StrAppend( &message,
                        "\n\t - alpha (power law exponent) value: ",
                        alpha.value() );
                }
                return message;
            }
        };

        /*!
         * Create the law described by desc: a UniformClosed, UniformClosedOpen
         * (min_value and max_value required), Gaussian (mean and
         * standard_deviation), TruncatedGaussian (mean and standard_deviation,
         * bounds optional), VonMises or AxialVonMises (mean and kappa),
         * TruncatedLogNormal (mean and standard_deviation, bounds optional) or
         * TruncatedPowerLaw (alpha, bounds optional). A UniformClosed law with
         * equal bounds logs a warning: every sample is this value.
         * @exception OpenGeodeException if the type is unknown, a required
         * parameter is missing or the law is invalid (data error)
         */
        static Distribution create_distribution(
            const DistributionDescription& desc );

        /*!
         * Same as create_distribution for a law of an angle given in degrees,
         * created in radians. Bounds, mean and standard_deviation are converted
         * without normalization ([-90, 90] gives [-pi/2, pi/2], [0, 360] the
         * full circle); only the mean of a VonMises law is normalized to [0,
         * 2*pi), since this law is the same modulo 2*pi and its samples are in
         * [0, 2*pi), and the mean of an AxialVonMises law to [0, pi). For a
         * TruncatedLogNormal, mean and standard_deviation describe ln(x): the
         * mean is shifted by ln(pi/180), the deviation is kept. kappa and alpha
         * are unchanged. Samples of the other laws are not normalized (use
         * Angle::normalized_between_0_and_2pi on them if needed);
         * UniformClosedOpen on [0, 360] covers the circle once, without drawing
         * both 0 and 2*pi.
         * @exception OpenGeodeException if the type is unknown, a required
         * parameter is missing or the law is invalid (data error)
         */
        static Distribution create_angle_distribution_from_degrees(
            const DistributionDescription& angle_desc_deg );

        /*!
         * Sample a value of a law created by create_distribution, with the
         * engine.
         * @exception OpenGeodeException if the law is invalid, its range is too
         * far in the tail of the normal law, or it gives a sample out of the
         * double range (data error)
         */
        static double sample( RandomEngine& engine, const Distribution& dist );
    };

} // namespace geode