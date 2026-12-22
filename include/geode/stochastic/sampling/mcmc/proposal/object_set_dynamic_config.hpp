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

#include <string>

namespace geode
{
    /*!
     * Relative probabilities of the birth, death and change moves of the
     * Metropolis-Hastings simulation of an object set. Only the ratios matter:
     * birth_ratio and death_ratio must both be positive (building the
     * simulation throws an OpenGeodeException (data error) otherwise), and
     * change moves are used only if change_ratio is positive.
     */
    struct ObjectSetDynamicsConfig
    {
        std::string object_set_name;

        /*!
         * Relative probability of birth moves.
         */
        double birth_ratio = 1.0;
        /*!
         * Relative probability of death moves.
         */
        double death_ratio = 1.0;
        /*!
         * Relative probability of change moves.
         */
        double change_ratio = 1.0;
    };
} // namespace geode