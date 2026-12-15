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

#include <stack>
#include <algorithm>
#include "math_plucker_6.h"
#include "plucker_polytope.h"

namespace visilib
{
    template<class S>
    class PluckerPolytope;
    template<class S>
    class PluckerPolyhedron;
    class HelperStatisticCollector;
    template<class P, class S>
    class VisibilityExactQuery_;
    class GeometryConvexPolygon;


    /** @brief Represents a complex of polytopes in Plucker space.

    Currently only the initial polytope and the polyhedron in Pluker space are stored explicitely
    */

    template<class P>
    class PluckerPolytopeComplex
    {
    public:
        PluckerPolytopeComplex();

        ~PluckerPolytopeComplex();


        void appendPolytope(PluckerPolytope<P>* polytope)
        {
            if (polytope == NULL)
            {
                mNeedRepack = true;
            }
            else
            {
                polytope->setComplexIndex(int(mPolytopes.size()));
            }
            mPolytopes.push_back(polytope);
        }

        PluckerPolyhedron<P>* getPolyhedron() { return mPolyhedron; }
        PluckerPolytope<P>* getRoot() { return mPolytopes[0]; }
        size_t getPolytopeCount() const { return mPolytopes.size(); }
        PluckerPolytope<P>* getPolytope(size_t index, bool test_nullptr = true)
        {
            V_ASSERT(!test_nullptr || mPolytopes[index] != NULL);
            return mPolytopes[index];
        }
        void removeLast()
        {
            if (mPolytopes.empty())
            {
                return;
            }
            PluckerPolytope<P>* lastPolytope = mPolytopes[mPolytopes.size() - 1];
            if (lastPolytope != NULL)
            {
                delete lastPolytope;
            }
            mPolytopes.resize(mPolytopes.size() - 1);
        }
        void setPolytope(size_t index, PluckerPolytope<P>* p)
        {
            if (p == NULL)
            {
                mNeedRepack = true;
            }
            else
            {
                p->setComplexIndex(int(index));
            }
            mPolytopes[index] = p;
        }
        void repack()
        {
            if (mNeedRepack)
            {
                mNeedRepack = false;
                mPolytopes.erase(std::remove_if(mPolytopes.begin(), mPolytopes.end(), [](PluckerPolytope<P>*  p) { return p == NULL; }), mPolytopes.end());
                for (size_t i = 0; i < mPolytopes.size(); i++)
                {
                    mPolytopes[i]->setComplexIndex(int(i));
                }
            }
        }

        /** @brief The search is done with the cell: it goes (deleted, its slot emptied until the next repack), unless it was
        kept as a result (see keepCell). A cell outside the complex is deleted all the same.*/
        void releasePolytope(PluckerPolytope<P>* polytope)
        {
            if (polytope == NULL || polytope->getCellStatus() != PluckerPolytope<P>::WORKING)
            {
                return;
            }
            const int index = polytope->getComplexIndex();
            if (index >= 0 && size_t(index) < mPolytopes.size() && mPolytopes[index] == polytope)
            {
                mPolytopes[index] = NULL;
                mNeedRepack = true;
            }
            delete polytope;
        }

        /** @brief Keep the cell in the complex to the end, with the verdict of the query on it (VISIBLE or UNDECIDED): one of
        the cells of the result.*/
        void keepCell(PluckerPolytope<P>* polytope, typename PluckerPolytope<P>::CellStatus aStatus)
        {
            if (polytope == NULL)
            {
                return;
            }
            polytope->setCellStatus(aStatus);
            const int index = polytope->getComplexIndex();
            if (index < 0 || size_t(index) >= mPolytopes.size() || mPolytopes[index] != polytope)
            {
                appendPolytope(polytope);
            }
        }

        /** @brief The query has ended: the cells still WORKING go, the kept ones stay (packed), without what only the
        search read (see PluckerPolytope::releaseSearchData).*/
        void finish()
        {
            for (PluckerPolytope<P>*& polytope : mPolytopes)
            {
                if (polytope == NULL)
                {
                    continue;
                }
                if (polytope->getCellStatus() == PluckerPolytope<P>::WORKING)
                {
                    delete polytope;
                    polytope = NULL;
                    mNeedRepack = true;
                }
                else
                {
                    polytope->releaseSearchData();
                }
            }
            repack();
        }

        /** @brief The cells of the given status.*/
        size_t getCellCount(typename PluckerPolytope<P>::CellStatus aStatus) const
        {
            size_t count = 0;
            for (const PluckerPolytope<P>* polytope : mPolytopes)
            {
                count += polytope != NULL && polytope->getCellStatus() == aStatus ? 1 : 0;
            }
            return count;
        }
    private:

        PluckerPolyhedron<P>* mPolyhedron;
        std::vector<PluckerPolytope<P>*> mPolytopes;
        bool mNeedRepack;
    };

    template<class P>
    inline PluckerPolytopeComplex<P>::PluckerPolytopeComplex()
    {
        mPolyhedron = new PluckerPolyhedron<P>();
        mNeedRepack = false;
    }

    template<class P>
    inline PluckerPolytopeComplex<P>::~PluckerPolytopeComplex()
    {
        for (auto myPolytope:mPolytopes)
        {
          delete myPolytope;
        }
        delete mPolyhedron;
    }
}

