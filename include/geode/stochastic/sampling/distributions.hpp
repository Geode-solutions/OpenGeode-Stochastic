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

#include <cmath>
#include <limits>
#include <optional>

#include <geode/basic/named_type.hpp>

namespace geode
{
    struct DistributionTag
    {
    };

    using DistributionType = NamedType< std::string, DistributionTag >;

    /*!
     * Uniform law on the closed interval [min_value, max_value]; sampling
     * requires finite bounds and min_value <= max_value.
     */
    template < typename Type >
    struct UniformClosed
    {
        UniformClosed() = default;
        /*!
         * Return true if min_value and max_value are finite and min_value <=
         * max_value (an error is logged otherwise).
         */
        bool is_valid() const
        {
            // Equal bounds are valid: every sample is this value.
            if( std::isfinite( min_value ) && std::isfinite( max_value )
                && min_value <= max_value )
            {
                return true;
            }
            geode::Logger::error(
                "[Uniform Closed] - check range boundaries definition [",
                min_value, ",", max_value, "]." );
            return false;
        }

        /*!
         * Lower bound of the interval.
         */
        Type min_value{ static_cast< Type >( 0 ) };
        /*!
         * Upper bound of the interval.
         */
        Type max_value{ static_cast< Type >( 1 ) };

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "UniformClosed" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }
        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            return absl::StrCat( distribution_type().get(), "[", min_value, ",",
                max_value, "]" );
        }
    };

    /*!
     * Uniform law on the half-open interval [min_value, max_value); sampling
     * requires finite bounds and min_value < max_value.
     */
    template < typename Type >
    struct UniformClosedOpen
    {
        UniformClosedOpen() = default;
        /*!
         * Return true if min_value and max_value are finite and min_value <
         * max_value (an error is logged otherwise).
         */
        bool is_valid() const
        {
            if( std::isfinite( min_value ) && std::isfinite( max_value )
                && min_value < max_value )
            {
                return true;
            }
            geode::Logger::error(
                "[Uniform ClosedOpen] - check range boundaries definition [",
                min_value, ",", max_value, "]." );
            return false;
        }

        /*!
         * Lower bound of the interval (included).
         */
        Type min_value{ static_cast< Type >( 0 ) };
        /*!
         * Upper bound of the interval (excluded).
         */
        Type max_value{ static_cast< Type >( 1 ) };

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "UniformClosedOpen" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            return absl::StrCat( distribution_type().get(), "[", min_value, ",",
                max_value, ")" );
        }
    };

    /*!
     * Gaussian law; sampling requires a finite mean and a finite
     * standard_deviation > 0.
     */
    struct opengeode_stochastic_stochastic_api Gaussian
    {
        Gaussian() = default;
        /*!
         * Return true if the mean is finite and the standard deviation is
         * finite and > 0 (an error is logged otherwise).
         */
        bool is_valid() const
        {
            if( standard_deviation > 0 && std::isfinite( standard_deviation )
                && std::isfinite( mean ) )
            {
                return true;
            }
            geode::Logger::error(
                "[Gaussian] - check mean and standard deviation N(", mean, ",",
                standard_deviation, ")." );
            return false;
        }

        /*!
         * Mean.
         */
        double mean{ 0. };
        /*!
         * Standard deviation.
         */
        double standard_deviation{ 1. };

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "Gaussian" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            return absl::StrCat( distribution_type().get(), "(", mean, ",",
                standard_deviation, ")" );
        }
    };

    /*!
     * Gaussian law restricted to [min_value, max_value]; a bound that is
     * std::nullopt is infinite. Sampling requires a finite mean, a finite
     * standard_deviation > 0, min_value < max_value and a range not entirely
     * more than 6 standard deviations away from the mean (see is_valid).
     */
    struct opengeode_stochastic_stochastic_api TruncatedGaussian
    {
        TruncatedGaussian() = default;

        /*!
         * Return true if the mean is finite, the standard deviation is finite
         * and > 0, min_value < max_value and the range is not entirely more
         * than 6 standard deviations away from the mean (an error is logged
         * otherwise). The 6 sigma rule is a validity policy, stricter than what
         * the sampling algorithm needs.
         */
        bool is_valid() const
        {
            if( standard_deviation <= 0 || !std::isfinite( standard_deviation )
                || !std::isfinite( mean ) )
            {
                geode::Logger::error( "[Truncated Gaussian] - check mean and "
                                      "standard deviation N(",
                    mean, ",", standard_deviation, ")." );
                return false;
            }
            const auto max =
                max_value.value_or( std::numeric_limits< double >::infinity() );
            const auto min = min_value.value_or(
                -std::numeric_limits< double >::infinity() );

            // written in positive form to reject NaN bounds
            if( !( min < max ) )
            {
                geode::Logger::error( "[Truncated Gaussian] - check "
                                      "range boundaries definition [",
                    min, ",", max, "]." );
                return false;
            }

            if( min > mean + 6.0 * standard_deviation
                || max < mean - 6.0 * standard_deviation )
            {
                geode::Logger::error( "[Truncated Gaussian] - Truncation "
                                      "range is too far from mean. N(",
                    mean, ",", standard_deviation, ") is defined in [", min,
                    ",", max, "]." );
                return false;
            }
            return true;
        }

        /*!
         * Mean of the untruncated law.
         */
        double mean{ 0. };
        /*!
         * Standard deviation of the untruncated law.
         */
        double standard_deviation{ 1. };

        /*!
         * Lower bound, std::nullopt for -infinity.
         */
        std::optional< double > min_value;
        /*!
         * Upper bound, std::nullopt for +infinity.
         */
        std::optional< double > max_value;

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "TruncatedGaussian" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            std::string min_str = min_value.has_value()
                                      ? std::to_string( min_value.value() )
                                      : "-inf";

            std::string max_str = max_value.has_value()
                                      ? std::to_string( max_value.value() )
                                      : "+inf";
            return absl::StrCat( distribution_type().get(), "(", mean, ",",
                standard_deviation, ") in [", min_str, ",", max_str, "]" );
        }
    };

    /*!
     * Von Mises law of an angle in radians, of period 2*pi: mean angle and
     * concentration kappa. Sampling requires a finite mean and a finite
     * concentration >= 0, and gives an angle in [0, 2*pi). For an axis (period
     * pi, such as the azimuth of a fracture trace), samples beyond +-pi/2 from
     * the mean fall on the same axis as the mean: 22% of them for kappa = 1,
     * 7.5% for kappa = 2, 0.2% for kappa = 5. The law suits concentrated
     * families (kappa >= 5, angular spread 1/sqrt(kappa) below ~26 degrees);
     * for more dispersed ones, the sampled axes are more concentrated than
     * kappa suggests: use AxialVonMises for them.
     */
    struct opengeode_stochastic_stochastic_api VonMises
    {
        VonMises() = default;

        /*!
         * Mean angle in radians.
         */
        double mean{ 0.0 };
        /*!
         * Concentration parameter kappa (>= 0).
         */
        double concentration{ 1.0 };

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "VonMises" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        /*!
         * Return true if the concentration is finite and >= 0 and the mean is
         * finite (an error is logged otherwise).
         */
        [[nodiscard]] bool is_valid() const
        {
            if( concentration >= 0.0 && std::isfinite( concentration )
                && std::isfinite( mean ) )
            {
                return true;
            }
            geode::Logger::error( "[VonMises] - check mean and concentration (",
                mean, ",", concentration, ")." );
            return false;
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            return absl::StrCat( distribution_type().get(), "(mean=", mean,
                ", kappa=", concentration, ")" );
        }
    };

    /*!
     * Von Mises law of an axis in radians, of period pi, such as the azimuth of
     * a fracture trace (azimuth and azimuth + pi are the same fracture): the
     * doubled angle follows VonMises(2 * mean, concentration), the usual
     * convention of structural geology, so kappa is the one estimated on
     * measured axes from their doubled angles (Mardia and Jupp, 2000). At equal
     * kappa, the angular spread of the axis is about 1 / (2 * sqrt(kappa)),
     * half the one of VonMises. Sampling requires a finite mean and a finite
     * concentration >= 0, and gives an axis in [0, pi).
     */
    struct opengeode_stochastic_stochastic_api AxialVonMises
    {
        AxialVonMises() = default;

        /*!
         * Mean axis in radians, any value modulo pi.
         */
        double mean{ 0.0 };
        /*!
         * Concentration parameter kappa (>= 0) of the doubled angle.
         */
        double concentration{ 1.0 };

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "AxialVonMises" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        /*!
         * Return true if the concentration is finite and >= 0 and the mean is
         * finite (an error is logged otherwise).
         */
        [[nodiscard]] bool is_valid() const
        {
            if( concentration >= 0.0 && std::isfinite( concentration )
                && std::isfinite( mean ) )
            {
                return true;
            }
            geode::Logger::error( "[AxialVonMises] - check mean and "
                                  "concentration (",
                mean, ",", concentration, ")." );
            return false;
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            return absl::StrCat( distribution_type().get(), "(mean=", mean,
                ", kappa=", concentration, ")" );
        }
    };

    /*!
     * Log-normal law restricted to [min_value, max_value]; mean and
     * standard_deviation are the ones of the underlying normal law. Sampling
     * requires a finite mean, a finite standard_deviation > 0, a lower bound >=
     * 0 and min_value < max_value (std::nullopt means 0 for the lower bound and
     * +infinity for the upper bound).
     */
    struct TruncatedLogNormal
    {
        TruncatedLogNormal() = default;

        /*!
         * Mean of the underlying normal law.
         */
        double mean{ 0.0 };
        /*!
         * Standard deviation of the underlying normal law.
         */
        double standard_deviation{ 1.0 };

        /*!
         * Lower bound, std::nullopt for 0.
         */
        std::optional< double > min_value;
        /*!
         * Upper bound, std::nullopt for +infinity.
         */
        std::optional< double > max_value;

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "TruncatedLogNormal" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        /*!
         * Return true if the mean is finite, the standard deviation is finite
         * and > 0, the lower bound (0 if std::nullopt) is not negative and
         * below the upper bound (+infinity if std::nullopt); an error is logged
         * otherwise.
         */
        bool is_valid() const
        {
            if( standard_deviation <= 0 || !std::isfinite( standard_deviation )
                || !std::isfinite( mean ) )
            {
                geode::Logger::error( "[TruncatedLogNormal] - check mean and "
                                      "standard deviation N(",
                    mean, ",", standard_deviation, ")." );
                return false;
            }
            const auto max =
                max_value.value_or( std::numeric_limits< double >::infinity() );
            const auto min = min_value.value_or( 0. );

            if( min < 0. )
            {
                geode::Logger::error( "[TruncatedLogNormal] - the "
                                      "lower bound cannot be negative: ",
                    min, "." );
                return false;
            }
            if( !( min < max ) )
            {
                geode::Logger::error( "[TruncatedLogNormal] - check "
                                      "range boundaries definition [",
                    min, ",", max, "]." );
                return false;
            }
            return true;
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            std::string min_str = min_value.has_value()
                                      ? std::to_string( min_value.value() )
                                      : "0.";

            std::string max_str = max_value.has_value()
                                      ? std::to_string( max_value.value() )
                                      : "+inf";
            return absl::StrCat( distribution_type().get(), "(", mean, ",",
                standard_deviation, ") in [", min_str, ",", max_str, "]" );
        }
    };

    /*!
     * Power law of exponent alpha restricted to [min_value, max_value].
     * Sampling requires a finite alpha > 0, a positive min_value < max_value
     * (std::nullopt means a tiny positive lower bound, GLOBAL_EPSILON, and
     * +infinity for the upper bound) and a finite max_value when alpha <= 1.
     */
    struct TruncatedPowerLaw
    {
        TruncatedPowerLaw() = default;

        /*!
         * Exponent of the power law (> 0).
         */
        double alpha{ 2.0 };

        /*!
         * Lower bound, std::nullopt for a tiny positive value (GLOBAL_EPSILON).
         */
        std::optional< double > min_value;
        /*!
         * Upper bound, std::nullopt for +infinity.
         */
        std::optional< double > max_value;

        /*!
         * Return the DistributionType shared by all the laws of this class.
         */
        [[nodiscard]] static DistributionType distribution_type_static()
        {
            return DistributionType{ "TruncatedPowerLaw" };
        }

        /*!
         * Return the DistributionType of the law.
         */
        [[nodiscard]] DistributionType distribution_type() const
        {
            return distribution_type_static();
        }

        // Lower bound used when min_value is not given
        [[nodiscard]] double lower_bound() const
        {
            return min_value.value_or( GLOBAL_EPSILON );
        }

        /*!
         * Return true if alpha is finite and > 0, the bounds are positive and
         * ordered, and max_value is finite when alpha <= 1 (an error is logged
         * otherwise).
         */
        bool is_valid() const
        {
            if( alpha <= 0.0 || !std::isfinite( alpha ) )
            {
                geode::Logger::error(
                    "[TruncatedPowerLaw] - exponent alpha must be > 0: alpha=",
                    alpha );
                return false;
            }

            const double xmin = lower_bound();
            const double xmax =
                max_value.value_or( std::numeric_limits< double >::infinity() );

            if( xmin <= 0.0 )
            {
                geode::Logger::error(
                    "[TruncatedPowerLaw] - min_value must be positive: ",
                    xmin );
                return false;
            }

            if( !( xmin < xmax ) )
            {
                geode::Logger::error(
                    "[TruncatedPowerLaw] - check range boundaries definition [",
                    xmin, ",", xmax, "]" );
                return false;
            }

            if( alpha <= 1.0 && !std::isfinite( xmax ) )
            {
                geode::Logger::error( "[TruncatedPowerLaw] - with alpha <= 1 "
                                      "(here ",
                    alpha, "), the law needs a finite max_value." );
                return false;
            }

            return true;
        }

        /*!
         * Return a readable description of the law.
         */
        std::string string() const
        {
            const std::string min_str =
                min_value.has_value() ? std::to_string( min_value.value() )
                                      : "ε";
            const std::string max_str =
                max_value.has_value() ? std::to_string( max_value.value() )
                                      : "+inf";

            return absl::StrCat( distribution_type().get(), "(alpha=", alpha,
                ") in [", min_str, ",", max_str, "]" );
        }
    };
} // namespace geode