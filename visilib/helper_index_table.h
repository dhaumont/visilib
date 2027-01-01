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

#include <cstddef>
#include <cstdint>
#include <vector>

#include "visilib_core.h"

namespace visilib
{
    /** @brief A table from keys of 64 bits (an index, a hash, the address of an object) to positions of 32 bits, most often
    in an array of the caller.

    What a query looks up for each face or each edge of the occluders: one array, at least half empty, a key in the slot
    its bits give or in the next free one. Nothing is allocated before the first key, nor for each key, and a missing key is
    told by one read most of the time. Keys are never taken out, except all together.*/
    class HelperIndexTable
    {
    public:
        static constexpr uint32_t cNone = 0xffffffffu;   /**< @brief No position: not a value to store*/

        /** @brief Take out all the keys, the memory kept*/
        void clear()
        {
            if (mCount > 0)
            {
                mSlots.assign(mSlots.size(), Slot());
                mCount = 0;
            }
        }

        /** @brief Make room for aCount keys*/
        void reserve(size_t aCount)
        {
            size_t size = 16;
            while (size < 2 * aCount)
            {
                size *= 2;
            }
            if (size > mSlots.size())
            {
                resize(size);
            }
        }

        size_t size() const
        {
            return mCount;
        }

        bool empty() const
        {
            return mCount == 0;
        }

        /** @brief The position of aKey, cNone when it is not in the table*/
        uint32_t find(uint64_t aKey) const
        {
            return mCount == 0 ? cNone : mSlots[findSlot(aKey)].mValue;
        }

        bool contains(uint64_t aKey) const
        {
            return find(aKey) != cNone;
        }

        /** @brief The position of aKey, added with the position aValue when it is not in the table. The reference holds until
        the next key added.*/
        uint32_t& insert(uint64_t aKey, uint32_t aValue)
        {
            V_ASSERT(aValue != cNone);
            if (2 * (mCount + 1) > mSlots.size())
            {
                resize(mSlots.empty() ? 16 : 2 * mSlots.size());
            }
            Slot& slot = mSlots[findSlot(aKey)];
            if (slot.mValue == cNone)
            {
                slot.mKey = aKey;
                slot.mValue = aValue;
                mCount++;
            }
            return slot.mValue;
        }

    private:
        struct Slot
        {
            uint64_t mKey = 0;
            uint32_t mValue = cNone;
        };

        /** @brief The slot of aKey, or the free one where it goes*/
        size_t findSlot(uint64_t aKey) const
        {
            // the high bits of the product depend on all those of the key (Fibonacci hashing)
            size_t slot = size_t(((aKey ^ (aKey >> 32)) * 0x9e3779b97f4a7c15ULL) >> mShift);
            while (mSlots[slot].mValue != cNone && mSlots[slot].mKey != aKey)
            {
                slot = (slot + 1) & (mSlots.size() - 1);
            }
            return slot;
        }

        void resize(size_t aSize)
        {
            std::vector<Slot> slots(aSize);
            slots.swap(mSlots);
            mShift = 64;
            for (size_t size = aSize; size > 1; size /= 2)
            {
                mShift--;
            }
            for (const Slot& slot : slots)
            {
                if (slot.mValue != cNone)
                {
                    mSlots[findSlot(slot.mKey)] = slot;
                }
            }
        }

        std::vector<Slot> mSlots;   /**< @brief A power of two of them*/
        size_t mCount = 0;
        int mShift = 64;            /**< @brief 64 minus the number of bits of a slot*/
    };
}
