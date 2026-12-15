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

#include <memory>
#include <set>
#include <vector>

#include "geometry_convex_polygon.h"
#include "plucker_polytope_complex.h"
#include "shadow_discontinuity_extractor.h"
#include "visibility_event_registry.h"
#include "visibility_line_measure.h"
#include "visibility_query_result.h"

namespace visilib
{
    /** @brief The cells of a query in its arithmetic (P the lines, S the scalars): the complex of Plucker polytopes the
    query works on and leaves in its result (the polyhedron and the cells), with the edges its hyperplanes carry (the
    event registry, filled when the shadow discontinuities are asked for), the measure of the lines (prepared when the
    form factor is asked for) and what the shadow extraction read of the visible cells (see ShadowDiscontinuityExtractor::CellInput).*/
    template<class P, class S>
    class VisibilityCellComplex_ : public VisibilityCellComplex
    {
    public:
        size_t getCellCount() const override
        {
            return mComplex.getPolytopeCount();
        }

        size_t getVisibleCellCount() const override
        {
            return mComplex.getCellCount(PluckerPolytope<P>::VISIBLE);
        }

        size_t getUndecidedCellCount() const override
        {
            return mComplex.getCellCount(PluckerPolytope<P>::UNDECIDED);
        }

        bool computeFormFactor(double& aVisiblePercentage, double& anUndecidedPercentage) override
        {
            aVisiblePercentage = 0.0;
            anUndecidedPercentage = 0.0;
            if (!mLineMeasure.isValid() || !(mLineMeasure.getTotal() > 0.0))
            {
                return false;
            }
            double visible = 0.0;
            double undecided = 0.0;
            for (size_t i = 0; i < mComplex.getPolytopeCount(); i++)
            {
                PluckerPolytope<P>* cell = mComplex.getPolytope(i, false);
                if (cell == nullptr || cell->getCellStatus() == PluckerPolytope<P>::WORKING)
                {
                    continue;
                }
                const double measure = measureCell(cell);
                (cell->getCellStatus() == PluckerPolytope<P>::VISIBLE ? visible : undecided) += measure;
            }
            aVisiblePercentage = 100.0 * visible / mLineMeasure.getTotal();
            anUndecidedPercentage = 100.0 * undecided / mLineMeasure.getTotal();
            return true;
        }

        /** @brief Prepare the measure of the lines (see VisibilityLineMeasure::init): the cells are measured against it, its
        total is the measure of the initial cell (see setInitialCell).*/
        void initMeasure(VisibilityLineMeasure::Kind aKind, const GeometryConvexPolygon& aSource, const GeometryConvexPolygon& aReceiver, const MathVector3d& anAxis, size_t aSamples, S aTolerance)
        {
            mTolerance = aTolerance;
            mLineMeasure.init(aKind, aSource, aReceiver, anAxis, aSamples);
        }

        /** @brief The initial cell of the query: its facets bound every cell, its measure is the total.*/
        void setInitialCell(PluckerPolytope<P>* aPolytope)
        {
            std::set<size_t> initial;
            aPolytope->getFacets(initial, mComplex.getPolyhedron());
            mInitialFacets.assign(initial.begin(), initial.end());
            mLineMeasure.setTotal(measureCell(aPolytope));
        }

        /** @brief The cell got its verdict: its measured facets are kept with it, as they are now (see
        PluckerPolytope::getKeptFacets). Nothing when the measure is not prepared.*/
        void keepMeasuredFacets(PluckerPolytope<P>* aPolytope)
        {
            if (!mLineMeasure.isValid())
            {
                return;
            }
            std::vector<typename PluckerPolytope<P>::CellFacet> facets;
            getMeasuredFacets(aPolytope, facets);
            aPolytope->setKeptFacets(facets);
        }

        /** @brief The measure of the lines of a cell, from its facets (see getMeasuredFacets).*/
        double measureCell(PluckerPolytope<P>* aPolytope)
        {
            std::vector<typename PluckerPolytope<P>::CellFacet> facets;
            getMeasuredFacets(aPolytope, facets);
            std::vector<VisibilityLineMeasure::Facet> measured(facets.size());
            for (size_t i = 0; i < facets.size(); i++)
            {
                measured[i].direction = facets[i].direction;
                measured[i].location = facets[i].location;
                measured[i].sign = facets[i].sign;
            }
            return mLineMeasure.measure(measured);
        }

        /* The facets bounding the cell, for its measure. The hyperplanes tight on its vertices are not enough: a plane
        that cut an ancestor of the cell can leave every vertex strictly on one side, and the region they bound alone
        holds lines the cell does not (see PluckerPolytope::getCellFacets). The cell is the initial one cut by the
        planes of the splits of its ancestors: those, the facets of the initial cell and its own make the candidates.*/
        void getMeasuredFacets(PluckerPolytope<P>* aPolytope, std::vector<typename PluckerPolytope<P>::CellFacet>& someFacets)
        {
            if (aPolytope->getKeptFacets() != nullptr)
            {
                // a kept cell is read as it was when it got its verdict: its planes and sides, the planes from the polyhedron
                someFacets.clear();
                someFacets.reserve(aPolytope->getKeptFacets()->size());
                for (const typename PluckerPolytope<P>::KeptFacet& kept : *aPolytope->getKeptFacets())
                {
                    typename PluckerPolytope<P>::CellFacet facet;
                    if (PluckerPolytope<P>::makeCellFacet(mComplex.getPolyhedron()->get(kept.index), kept.index, double(kept.sign), facet))
                    {
                        someFacets.push_back(facet);
                    }
                }
                return;
            }
            std::set<size_t> candidates(mInitialFacets.begin(), mInitialFacets.end());
            aPolytope->getFacets(candidates, mComplex.getPolyhedron());
            candidates.insert(aPolytope->getSplitPlanes().begin(), aPolytope->getSplitPlanes().end());
            mMeasureCandidates.assign(candidates.begin(), candidates.end());
            /* The planes the whole cell lies in come with the sign 0: the measure tells those holding all the measured
            lines (which bound nothing) from those the cell is flat in (see VisibilityLineMeasure::measure).*/
            bool inPlane = false;
            aPolytope->getCellFacets(mComplex.getPolyhedron(), mTolerance, mMeasureCandidates, someFacets, inPlane);
        }

        /** @brief The measure of the lines (the running shares of the query are kept there too, see VisibilityExactQuery_).*/
        VisibilityLineMeasure& getLineMeasure() { return mLineMeasure; }

        bool computeShadowDiscontinuities(std::vector<ShadowDiscontinuityArc>& someArcs) override
        {
            someArcs.clear();
            if (mShadowLight == nullptr)
            {
                return false;
            }
            std::unique_ptr<ShadowDiscontinuityExtractor<P, S>> extractor(createShadowExtractor());
            for (const typename ShadowDiscontinuityExtractor<P, S>::CellInput& input : mShadowCells)
            {
                extractor->addCell(input, mComplex.getPolyhedron(), nullptr);
            }
            extractor->getArcs(someArcs);
            return true;
        }

        /** @brief The shadow discontinuities are asked for, on the receiver aReceiver of the light aLight (see
        ShadowDiscontinuityExtractor): the visible cells are read as they are found (see addShadowCell).*/
        void initShadows(const GeometryConvexPolygon& aLight, const GeometryConvexPolygon& aReceiver, const MathVector3d& anAxis)
        {
            mShadowLight.reset(new GeometryConvexPolygon(aLight));
            mShadowReceiver.reset(new GeometryConvexPolygon(aReceiver));
            mShadowAxis = anAxis;
            mShadowCells.clear();
        }

        /** @brief An extractor over the cells of this complex (the caller owns it), null when the shadows were not asked for.*/
        ShadowDiscontinuityExtractor<P, S>* createShadowExtractor() const
        {
            if (mShadowLight == nullptr)
            {
                return nullptr;
            }
            return new ShadowDiscontinuityExtractor<P, S>(&mEventRegistry, *mShadowLight, *mShadowReceiver, mShadowAxis);
        }

        /** @brief What the extraction read of a visible cell when it was found, in the order they were found.*/
        void addShadowCell(typename ShadowDiscontinuityExtractor<P, S>::CellInput&& anInput)
        {
            mShadowCells.push_back(std::move(anInput));
        }

        PluckerPolytopeComplex<P>* getComplex() { return &mComplex; }
        VisibilityEventRegistry& getEventRegistry() { return mEventRegistry; }
        const VisibilityEventRegistry& getEventRegistry() const { return mEventRegistry; }

    private:
        PluckerPolytopeComplex<P> mComplex;          /**< @brief The polyhedron and the cells*/
        VisibilityEventRegistry mEventRegistry;      /**< @brief The edges the hyperplanes of the polyhedron carry*/
        VisibilityLineMeasure mLineMeasure;          /**< @brief The measure of the lines (see initMeasure)*/
        std::vector<size_t> mInitialFacets;          /**< @brief The facets of the initial cell (see getMeasuredFacets)*/
        std::vector<size_t> mMeasureCandidates;      /**< @brief The hyperplanes a cell is measured with (see getMeasuredFacets)*/
        S mTolerance = S(0);                         /**< @brief The tolerance of the query, for the facets of the cells*/
        std::unique_ptr<GeometryConvexPolygon> mShadowLight;      /**< @brief The light of the shadow extraction (see initShadows)*/
        std::unique_ptr<GeometryConvexPolygon> mShadowReceiver;   /**< @brief Its receiver*/
        MathVector3d mShadowAxis;                                 /**< @brief From the center of the light to that of the receiver*/
        std::vector<typename ShadowDiscontinuityExtractor<P, S>::CellInput> mShadowCells; /**< @brief The visible cells, as the extraction read them (see addShadowCell)*/
    };
}
