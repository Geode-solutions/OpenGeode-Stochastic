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

#include <limits>

#include <geode/basic/common.hpp>
#include <geode/basic/library.hpp>
#include <geode/basic/logger.hpp>

#include <geode/stochastic/opengeode_stochastic_stochastic_export.hpp>
#include <geode/stochastic/project.hpp>

namespace geode
{
    OPENGEODE_LIBRARY(
        opengeode_stochastic_stochastic_api, OpenGeodeStochastic, Stochastic );

    static constexpr double LOG_PROB_INVALID =
        -std::numeric_limits< double >::infinity();

    /// Tolerance for the quantities without unit: ratios, weights, exponents,
    /// numbers of objects. GLOBAL_EPSILON is a length tolerance (it depends on
    /// the units): use it for lengths and distances only. Never use either as
    /// a threshold on a model parameter, which is in physical units.
    static constexpr double DIMENSIONLESS_EPSILON{ 1E-6 };
} // namespace geode