/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Visilib is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Visilib. If not, see <http://www.gnu.org/licenses/>
*/

#pragma once

#include <cstdint>
#include <istream>
#include <ostream>
#include <type_traits>
#include <vector>

#include "math_vector_3.h"

namespace visilib
{
    /** @brief Binary writing and reading of plain values, for the files of the library (see VisibilitySplitTree::write).

    The values are written as the host lays them out: little endian on the platforms the library targets. A read
    returns false once the stream has failed (a truncated file); the value read is then not set.

    What is written to is a stream, or whatever has its write(bytes, count): a hash of the bytes, or a buffer, which cost
    much less than a stream when the values are many millions.*/
    class HelperBinaryStream
    {
    public:
        /** @brief Write a plain value (an integer, a floating point number)*/
        template<class Stream, class T>
        static void write(Stream& aStream, const T& aValue)
        {
            static_assert(std::is_arithmetic<T>::value, "plain values only");
            aStream.write(reinterpret_cast<const char*>(&aValue), sizeof(T));
        }

        /** @brief Read a plain value written by write*/
        template<class T>
        static bool read(std::istream& aStream, T& aValue)
        {
            static_assert(std::is_arithmetic<T>::value, "plain values only");
            T value;
            if (!aStream.read(reinterpret_cast<char*>(&value), sizeof(T)))
            {
                return false;
            }
            aValue = value;
            return true;
        }

        template<class Stream>
        static void write(Stream& aStream, const MathVector3d& aVector)
        {
            write(aStream, aVector.x);
            write(aStream, aVector.y);
            write(aStream, aVector.z);
        }

        static bool read(std::istream& aStream, MathVector3d& aVector)
        {
            return read(aStream, aVector.x) && read(aStream, aVector.y) && read(aStream, aVector.z);
        }

        /** @brief Write a polygon: its vertex count, then its vertices*/
        template<class Stream>
        static void write(Stream& aStream, const std::vector<MathVector3d>& aPolygon)
        {
            write(aStream, uint32_t(aPolygon.size()));
            for (const MathVector3d& v : aPolygon)
            {
                write(aStream, v);
            }
        }

        /** @brief Read a polygon written by write, of at most aMaximumCount vertices (a guard against a damaged file)*/
        static bool read(std::istream& aStream, std::vector<MathVector3d>& aPolygon, uint32_t aMaximumCount = 1u << 20)
        {
            uint32_t count = 0;
            if (!read(aStream, count) || count > aMaximumCount)
            {
                return false;
            }
            aPolygon.resize(count);
            for (MathVector3d& v : aPolygon)
            {
                if (!read(aStream, v))
                {
                    return false;
                }
            }
            return true;
        }
    };
}
