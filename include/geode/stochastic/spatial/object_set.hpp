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

#include <geode/basic/identifier.hpp>
#include <geode/stochastic/common.hpp>

namespace geode
{
    template < typename Type >
    class ObjectSet : public Identifier
    {
        OPENGEODE_DISABLE_COPY( ObjectSet );

    public:
        ObjectSet() noexcept = default;
        ~ObjectSet() = default;
        ObjectSet( ObjectSet&& ) noexcept = default;
        ObjectSet& operator=( ObjectSet&& ) noexcept = default;

        void set_name( std::string_view name );
        [[nodiscard]] const Type& get_fixed_object( index_t index ) const;
        [[nodiscard]] const Type& get_free_object( index_t index ) const;

        index_t add_fixed_object( Type&& object );

        index_t add_free_object( Type&& object );
        void update_free_object( index_t index, Type&& object );
        void remove_free_object( index_t index );

        [[nodiscard]] index_t nb_objects() const;
        /*!
         * Return the number of fixed (observed) objects of the set.
         */
        [[nodiscard]] index_t nb_fixed_objects() const;
        [[nodiscard]] index_t nb_free_objects() const;

        [[nodiscard]] bool empty() const;

        [[nodiscard]] std::string string() const;

    private:
        std::vector< Type > fixed_objects_;
        std::vector< Type > free_objects_;
    };
} // namespace geode
