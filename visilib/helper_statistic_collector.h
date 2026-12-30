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

#include <algorithm>
#include <array>
#include <map>
#include <vector>
#include <iomanip>
#include <string>
#include "visilib_core.h"
#include "geometry_position_type.h"

#ifdef WIN32
#include "windows.h"
#else
#include <time.h>
#endif

namespace visilib
{
    enum TimerType
    {
        VISIBILITY_QUERY,
        RAY_INTERSECTION,
        SILHOUETTE_PROCESSING,
        POLYTOPE_SPLIT,
        POLYTOPE_BUILD,
        STABBING_LINE_EXTRACTION,
        OCCLUDER_TREATMENT,
        TIMER_LAST
    };

    enum CounterType
    {
        RAY_COUNT,
        /** @brief The splits that cut a cell in two; the splits SKIPPED, the cell lying on one side of the plane of a
        split of its ancestors (see PluckerPolytope::getSplitPlaneSide); the splits run that cut nothing (MISSED).*/
        POLYTOPE_SPLIT_COUNT,
        SPLIT_PLANE_SKIPPED_COUNT,
        SPLIT_MISSED_COUNT,
        OCCLUDER_TRIANGLE_COUNT,
        /** @brief The representative lines the search asked for, and how each one came out

        A line is DIRECT when the gravity center of the cell already lies inside it, which is what the
        procedure did for years and what it still answers most of the time. It is WALKED when the centre
        lay outside and the search moved onto the quadric into the cell instead. It is REJECTED when
        nothing inside the cell could be found, which leaves the cell to be split further rather than
        concluded from. The three add up to ASKED. */
        REPRESENTATIVE_LINE_ASKED_COUNT,
        REPRESENTATIVE_LINE_DIRECT_COUNT,
        REPRESENTATIVE_LINE_WALKED_COUNT,
        REPRESENTATIVE_LINE_REJECTED_COUNT,
        /** @brief What the face pruning of the sequential solver gave up, and what it buried

        A silhouette face is REJECTED when no line of the beam reaches it, and its three planes
        then leave the arrangement with the edges DROPPED that only it carried. A polytope is
        SHADOW BLOCKED when it was proved, inside the split pass and against one face, to hold
        nothing but lines that hit that face: it is deleted there, rather than left to be carved
        further and classified at the end of the pass. */
        SILHOUETTE_FACE_REJECTED_COUNT,
        SILHOUETTE_EDGE_DROPPED_COUNT,
        POLYTOPE_SHADOW_BLOCKED_COUNT,
        /** @brief The cells the sequential solver cut by a side or a diagonal of the outline of a patch (see SilhouetteOutline)*/
        OUTLINE_SPLIT_COUNT,
        /** @brief What the aperture finder cast wide, and what the width found

        The finder selects the occluders of a cell by casting its representative line. When that
        thin line misses and the full visibility is asked for, the cell is cast again as the beam
        capsule that holds every one of its lines: a CAST is such a wide cast, and the FACES are
        the scene faces it reached — the occluders the thin line would have missed. */
        FAT_RAY_CAST_COUNT,
        FAT_RAY_FACE_COUNT,
        /** @brief How the incidences of the vertices with the hyperplanes were decided

        A vertex lies on a hyperplane COMBINATORIALLY when the hyperplane is in its facet description: the answer is
        known without computing anything. It is found on it NUMERICALLY when it is not, yet the value falls within
        the tolerance: an accidental incidence, or a rounding the tolerance absorbed. An edge is COLLAPSED when its two
        vertices were merged into one (the lines shared by several edges are merged before, see SILHOUETTE_LINE_COUNT).
        An EXACT decision is the side of a vertex read with the integer predicates, the vertex and the hyperplane being
        both lines through grid points. */
        INCIDENCE_COMBINATORIAL_COUNT,
        INCIDENCE_NUMERIC_BOUNDARY_COUNT,
        INCIDENCE_EXACT_COUNT,
        /** @brief Simulation of Simplicity (exact arithmetic): the sides decided by a term of epsilon beyond the leading
        one (a TIE broken), the incidences found to every order kept (RESIDUAL, answered as incidences), and the edges
        tangent to the quadric (one real line, no interior). */
        SOS_TIE_BREAK_COUNT,
        SOS_RESIDUAL_COUNT,
        SOS_TANGENCY_COUNT,
        COLLAPSED_EDGE_MERGED_COUNT,
        /** @brief The simplification of the silhouettes (see VisibilityExactQuery_::simplifySilhouettes): the PIECES,
        edges of the mesh faces, the silhouette edges they were MERGED into (the candidates of the CSG, one per line and
        orientation within a silhouette), and the LINES they lie on, across all the silhouettes of the query; the pieces
        CHAINED to the piece before them, nearly collinear through a shared vertex (see SilhouetteEdgeChains).*/
        SILHOUETTE_PIECE_COUNT,
        SILHOUETTE_MERGED_EDGE_COUNT,
        SILHOUETTE_LINE_COUNT,
        SILHOUETTE_CHAINED_PIECE_COUNT,
        /** @brief The lazy arithmetics (LAZY_RATIONAL, LAZY_GMP_FLOAT, LAZY_MPFR): the comparisons decided by the double
        intervals, by the MPFI intervals and by the values of the arithmetic, and the nodes whose value has been computed
        (see MathLazy).*/
        LAZY_DOUBLE_DECISION_COUNT,
        LAZY_INTERVAL_DECISION_COUNT,
        LAZY_EXACT_DECISION_COUNT,
        LAZY_EXACT_EVALUATION_COUNT,
        /** @brief The shadow discontinuity arcs by the containment function (see ShadowContainment): bounding the umbra,
        inside the penumbra, or out of its reach (coplanar edges).*/
        SHADOW_UMBRA_BOUNDARY_COUNT,
        SHADOW_INTERNAL_COUNT,
        SHADOW_INDETERMINATE_COUNT,
        /** @brief The large occluders the sequential solver took first, and the silhouette edges they hide, left out (see
        VisibilityLargeOccluderOrdering).*/
        LARGE_OCCLUDER_COUNT,
        HIDDEN_EDGE_DROPPED_COUNT,
        /** @brief The edges a cell was not split with, because none of its lines meets them: the lines from the source
        (or the receiver) through the edge all lie beyond one facet of the cell (Charneau et al., Fig. 3).*/
        EDGE_CELL_REJECTED_COUNT,
        /** @brief The cells dropped as smaller than the minimum aperture (see exactMinimumAperture): by their diameter, or
        by their inradius, and the linear programs solved for the inradius.*/
        SMALL_CELL_DIAMETER_REJECTED_COUNT,
        SMALL_CELL_INRADIUS_REJECTED_COUNT,
        SMALL_CELL_PROGRAM_COUNT,
        /** @brief The leaves without a crossing edge whose representative line was no witness (outside the cell, or
        missing a polygon), and those another line of the cell then certified visible (see validateLeafPolytope).*/
        LEAF_WITNESS_ASKED_COUNT,
        LEAF_WITNESS_VISIBLE_COUNT,
        /** @brief The sample rays of RAY_SAMPLING_ORDERING: cast before the query, kept (they hit an occluder), and added
        during the query from the representative lines of the cells left (see VisibilityRaySamplingOrdering).*/
        ORDERING_RAY_CAST_COUNT,
        ORDERING_RAY_KEPT_COUNT,
        ORDERING_RAY_ADDED_COUNT,
        /** @brief What the lattice check found (VISILIB_CHECK_LATTICE, see PluckerPolytopeLatticeChecker), all zero when it
        is off. Cells: CHECKED, INCONSISTENT, and those whose split INTRODUCED it (the parent was consistent).
        Vertices: NON SIMPLE (more facets than independent ones), NON VERTEX (a point inside a face), DUPLICATE. Their
        descriptions: FOREIGN (a recorded hyperplane that is no facet of the cell), MISSING INCIDENCE (a facet not
        recorded), WRONG INCIDENCE (a recorded hyperplane the vertex is off). Edges: MISSING, SPURIOUS, those of them that
        cross the quadric (MISSED and SPURIOUS ESL), DEPENDENT (joined on hyperplanes too few of which are independent, with
        no other vertex on them), UNDECIDED (within rounding). LOW DEGREE vertices and DISCONNECTED
        skeletons. REAL LINES MISSED: a cell taken for one without a real line, though a true edge crosses the quadric;
        REAL LINES SPURIOUS: the opposite. Against the hyperplanes that cut the cell: OUTSIDE VERTEX, MISSING VERTEX (a
        cell with a corner beyond its vertices), OPEN CELL, and LP UNRESOLVED. Then the dimension of the hull.*/
        LATTICE_CHECKED_CELL_COUNT,
        LATTICE_INCONSISTENT_CELL_COUNT,
        LATTICE_INTRODUCED_COUNT,
        LATTICE_NON_SIMPLE_VERTEX_COUNT,
        LATTICE_NON_VERTEX_COUNT,
        LATTICE_DUPLICATE_VERTEX_COUNT,
        LATTICE_FOREIGN_FACET_COUNT,
        LATTICE_MISSING_INCIDENCE_COUNT,
        LATTICE_WRONG_INCIDENCE_COUNT,
        LATTICE_MISSING_EDGE_COUNT,
        LATTICE_MISSED_ESL_COUNT,
        LATTICE_SPURIOUS_EDGE_COUNT,
        LATTICE_SPURIOUS_ESL_COUNT,
        LATTICE_DEPENDENT_EDGE_COUNT,
        LATTICE_UNDECIDED_EDGE_COUNT,
        LATTICE_LOW_DEGREE_VERTEX_COUNT,
        LATTICE_DISCONNECTED_COUNT,
        LATTICE_REAL_LINES_MISSED_COUNT,
        LATTICE_REAL_LINES_SPURIOUS_COUNT,
        LATTICE_OUTSIDE_VERTEX_COUNT,
        LATTICE_MISSING_VERTEX_COUNT,
        LATTICE_OPEN_CELL_COUNT,
        LATTICE_LP_UNRESOLVED_COUNT,
        LATTICE_DIMENSION_0_COUNT,
        LATTICE_DIMENSION_1_COUNT,
        LATTICE_DIMENSION_2_COUNT,
        LATTICE_DIMENSION_3_COUNT,
        LATTICE_DIMENSION_4_COUNT,
        LATTICE_DIMENSION_5_COUNT,
        COUNTER_LAST
    };

    /** @brief What the statistics keep as a real number rather than a tally

    There is one, the thinnest cell the search certified a sight line through: the smallest margin, in
    the Plucker space of the query, over the lines it accepted. It is what says how close to the wall a
    certified line was, and so how much room a coarser arithmetic had left to it.*/
    enum MeasureType
    {
        WORST_ACCEPTED_MARGIN,
        MEASURE_LAST
    };

    /** @brief The counters and the timers (in seconds) of a query, or of several added up: what is left of its
    HelperStatisticCollector once the query is gone (see VisibilityQueryResult::getStatistics). */
    struct HelperQueryStatistics
    {
        std::array<long long, COUNTER_LAST> counters = {};
        std::array<double, TIMER_LAST> seconds = {};

        void add(const HelperQueryStatistics& anOther)
        {
            for (size_t i = 0; i < counters.size(); i++)
            {
                counters[i] += anOther.counters[i];
            }
            for (size_t i = 0; i < seconds.size(); i++)
            {
                seconds[i] += anOther.seconds[i];
            }
        }
    };

    /** @brief Container for statistic and timing information collected during visibility determination operations   */

    class HelperStatisticCollector
    {
    public:

        HelperStatisticCollector()
        {
            mDisplaySplitOccurence = 10000;
            clear();
#ifdef WIN32
            unsigned long frequency[2];
            QueryPerformanceFrequency((LARGE_INTEGER*)frequency);
            mTimerFrequency = (double)frequency[0];
#else
            mTimerFrequency = 1000000.0;
#endif
        }

        ~HelperStatisticCollector()
        {
        }

        void clear()
        {
            mCounts.resize(COUNTER_LAST, 0);
            mTimers.resize(TIMER_LAST, 0);
            mTimerIsRunning.resize(TIMER_LAST, false);
            mMeasures.assign(MEASURE_LAST, 0.0);
            mMeasuresSet.assign(MEASURE_LAST, false);
        }

        void inc(CounterType counter)
        {
            mCounts[counter]++;
        }

        /**@brief Add a whole batch to a tally

        For the counts that are not one at a time: the edges an occluder gives up at once, the
        faces it rejects at once. */
        void add(CounterType counter, size_t amount)
        {
            mCounts[counter] += static_cast<int>(amount);
        }

        int get(CounterType counter) const
        {
            return mCounts[counter];
        }

        /**@brief The name of a counter of the lattice check, LATTICE_CHECKED_CELL_COUNT and the ones after it*/
        static const char* getLatticeName(int aCounter)
        {
            static const char* const names[] = {
                "cells checked", "inconsistent cells", "introduced by the split", "non simple vertices", "non vertices",
                "duplicate vertices", "foreign facets", "missing incidences", "wrong incidences", "missing edges", "missed ESL",
                "spurious edges", "spurious ESL", "dependent edges", "undecided edges", "low degree vertices", "disconnected cells",
                "real lines missed", "real lines spurious", "outside vertices", "cells with a missing vertex", "open cells",
                "LP unresolved", "dimension 0", "dimension 1", "dimension 2", "dimension 3", "dimension 4", "dimension 5" };
            static_assert(sizeof(names) / sizeof(names[0]) == size_t(COUNTER_LAST) - size_t(LATTICE_CHECKED_CELL_COUNT), "a name per counter");
            return names[aCounter - LATTICE_CHECKED_CELL_COUNT];
        }

        /**@brief The name of a counter and of a timer in the data files (see bench/): that of its enumerator, in lower case and
        without _COUNT. Files are read by these names: they stay as they are.*/
        static const char* getCounterName(int aCounter)
        {
            static const char* const names[] = {
                "ray", "polytope_split", "split_plane_skipped", "split_missed", "occluder_triangle",
                "representative_line_asked", "representative_line_direct", "representative_line_walked",
                "representative_line_rejected", "silhouette_face_rejected", "silhouette_edge_dropped",
                "polytope_shadow_blocked", "outline_split", "fat_ray_cast", "fat_ray_face", "incidence_combinatorial",
                "incidence_numeric_boundary", "incidence_exact", "sos_tie_break", "sos_residual", "sos_tangency",
                "collapsed_edge_merged", "silhouette_piece", "silhouette_merged_edge", "silhouette_line",
                "silhouette_chained_piece", "lazy_double_decision", "lazy_interval_decision", "lazy_exact_decision",
                "lazy_exact_evaluation", "shadow_umbra_boundary", "shadow_internal", "shadow_indeterminate",
                "large_occluder", "hidden_edge_dropped", "edge_cell_rejected", "small_cell_diameter_rejected",
                "small_cell_inradius_rejected", "small_cell_program", "leaf_witness_asked", "leaf_witness_visible",
                "ordering_ray_cast", "ordering_ray_kept", "ordering_ray_added", "lattice_checked_cell",
                "lattice_inconsistent_cell", "lattice_introduced", "lattice_non_simple_vertex", "lattice_non_vertex",
                "lattice_duplicate_vertex", "lattice_foreign_facet", "lattice_missing_incidence",
                "lattice_wrong_incidence", "lattice_missing_edge", "lattice_missed_esl", "lattice_spurious_edge",
                "lattice_spurious_esl", "lattice_dependent_edge", "lattice_undecided_edge",
                "lattice_low_degree_vertex", "lattice_disconnected", "lattice_real_lines_missed",
                "lattice_real_lines_spurious", "lattice_outside_vertex", "lattice_missing_vertex", "lattice_open_cell",
                "lattice_lp_unresolved", "lattice_dimension_0", "lattice_dimension_1", "lattice_dimension_2",
                "lattice_dimension_3", "lattice_dimension_4", "lattice_dimension_5" };
            static_assert(sizeof(names) / sizeof(names[0]) == size_t(COUNTER_LAST), "a name per counter");
            return names[aCounter];
        }

        static const char* getTimerName(int aTimer)
        {
            static const char* const names[] = {
                "visibility_query", "ray_intersection", "silhouette_processing", "polytope_split", "polytope_build",
                "stabbing_line_extraction", "occluder_treatment" };
            static_assert(sizeof(names) / sizeof(names[0]) == size_t(TIMER_LAST), "a name per timer");
            return names[aTimer];
        }

        /**@brief The counters and the timers, as they stand (see HelperQueryStatistics)*/
        HelperQueryStatistics getQueryStatistics() const
        {
            HelperQueryStatistics statistics;
            std::copy(mCounts.begin(), mCounts.end(), statistics.counters.begin());
            std::copy(mTimers.begin(), mTimers.end(), statistics.seconds.begin());
            return statistics;
        }

        /**@brief Keep a measurement, of which only the smallest value seen is kept

        A margin that has never been measured is not a zero margin: the first value seen sets it, and
        the ones after it can only bring it down. */
        void recordMeasure(MeasureType measure, double value)
        {
            if (!mMeasuresSet[measure] || value < mMeasures[measure])
            {
                mMeasures[measure] = value;
                mMeasuresSet[measure] = true;
            }
        }

        double getMeasure(MeasureType measure) const
        {
            return mMeasuresSet[measure] ? mMeasures[measure] : 0.0;
        }

        bool hasMeasure(MeasureType measure) const
        {
            return mMeasuresSet[measure];
        }

        /**@brief Return true if the split count must be displayed, i.e. when it is a multiple of the display split occurrence*/
        bool hasToDisplaySplitCount() const
        {
            return get(POLYTOPE_SPLIT_COUNT) % mDisplaySplitOccurence == 0;
        }

        void setDisplaySplitOccurence(int aOccurence)
        {
            mDisplaySplitOccurence = aOccurence;
        }

        int getDisplaySplitOccurence() const
        {
            return mDisplaySplitOccurence;
        }

        void incrementTime(TimerType counter, double time)
        {
            mTimers[counter] += time / mTimerFrequency;
        }

        void setTimerIsRunning(TimerType timer, bool isRunning)
        {
            V_ASSERT(mTimerIsRunning[timer] != isRunning);

            mTimerIsRunning[timer] = isRunning;
        }

        double getUnkownTime()
        {
            double known = 0;
            known += mTimers[RAY_INTERSECTION];
            known += mTimers[SILHOUETTE_PROCESSING];
            known += mTimers[POLYTOPE_SPLIT];
            known += mTimers[POLYTOPE_BUILD];
            known += mTimers[STABBING_LINE_EXTRACTION];
            known += mTimers[OCCLUDER_TREATMENT];

            return mTimers[VISIBILITY_QUERY] - known;
        }

        double percent(double time, double total)
        {
            return 100 * time / total;
        }

        void display(const std::string & header, double time, double totalTime)
        {
            std::cout <<"  ["<< header << percent(time, totalTime) << "%]";
        }

        void getTimingStats(std::map<std::string, double> & stats)
        {
            stats["Query"] = mTimers[VISIBILITY_QUERY];
            stats["Ray tracing"] = percent(mTimers[RAY_INTERSECTION], mTimers[VISIBILITY_QUERY]);
            stats["Silhouette"] = percent(mTimers[SILHOUETTE_PROCESSING], mTimers[VISIBILITY_QUERY]);
            stats["Split Polytope"] = percent(mTimers[POLYTOPE_SPLIT], mTimers[VISIBILITY_QUERY]);
            stats["Build Polytope"] = percent(mTimers[POLYTOPE_BUILD], mTimers[VISIBILITY_QUERY]);
            stats["Stabbing line"] = percent(mTimers[STABBING_LINE_EXTRACTION], mTimers[VISIBILITY_QUERY]);
            stats["Occluders"] = percent(mTimers[OCCLUDER_TREATMENT], mTimers[VISIBILITY_QUERY]);
            stats["Unknown"] = percent(getUnkownTime(), mTimers[VISIBILITY_QUERY]);
        }
         
        void getCounts(std::map<std::string, int> & counts)
        {
            counts["Rays"] = mCounts[RAY_COUNT];
            counts["Splits"] = mCounts[POLYTOPE_SPLIT_COUNT];
            counts["Splits skipped"] = mCounts[SPLIT_PLANE_SKIPPED_COUNT];
            counts["Splits without a cut"] = mCounts[SPLIT_MISSED_COUNT];
            counts["Occluders"] = mCounts[OCCLUDER_TRIANGLE_COUNT];
            counts["Rep. lines"] = mCounts[REPRESENTATIVE_LINE_ASKED_COUNT];
            counts["  in cell"] = mCounts[REPRESENTATIVE_LINE_DIRECT_COUNT];
            counts["  walked in"] = mCounts[REPRESENTATIVE_LINE_WALKED_COUNT];
            counts["  refused"] = mCounts[REPRESENTATIVE_LINE_REJECTED_COUNT];

            /* The wide casts are the exception, not the course of a query: they are of the map
            only when one was made, like the measures that were taken. */
            if (mCounts[FAT_RAY_CAST_COUNT] || mCounts[FAT_RAY_FACE_COUNT])
            {
                counts["  fat casts"] = mCounts[FAT_RAY_CAST_COUNT];
                counts["  fat faces"] = mCounts[FAT_RAY_FACE_COUNT];
            }
            counts["Incidences combinatorial"] = mCounts[INCIDENCE_COMBINATORIAL_COUNT];
            counts["Incidences numeric"] = mCounts[INCIDENCE_NUMERIC_BOUNDARY_COUNT];
            counts["Exact decisions"] = mCounts[INCIDENCE_EXACT_COUNT];
            counts["SoS ties broken"] = mCounts[SOS_TIE_BREAK_COUNT];
            counts["SoS residuals"] = mCounts[SOS_RESIDUAL_COUNT];
            counts["SoS tangencies"] = mCounts[SOS_TANGENCY_COUNT];
            counts["Collapsed edges merged"] = mCounts[COLLAPSED_EDGE_MERGED_COUNT];
            counts["Silhouette pieces"] = mCounts[SILHOUETTE_PIECE_COUNT];
            counts["Silhouette edges"] = mCounts[SILHOUETTE_MERGED_EDGE_COUNT];
            counts["Silhouette lines"] = mCounts[SILHOUETTE_LINE_COUNT];
            counts["Silhouette chained pieces"] = mCounts[SILHOUETTE_CHAINED_PIECE_COUNT];
            counts["Lazy double decisions"] = mCounts[LAZY_DOUBLE_DECISION_COUNT];
            counts["Lazy interval decisions"] = mCounts[LAZY_INTERVAL_DECISION_COUNT];
            counts["Lazy exact decisions"] = mCounts[LAZY_EXACT_DECISION_COUNT];
            counts["Lazy exact evaluations"] = mCounts[LAZY_EXACT_EVALUATION_COUNT];
            counts["Shadow umbra boundary arcs"] = mCounts[SHADOW_UMBRA_BOUNDARY_COUNT];
            counts["Shadow internal arcs"] = mCounts[SHADOW_INTERNAL_COUNT];
            counts["Shadow indeterminate arcs"] = mCounts[SHADOW_INDETERMINATE_COUNT];
            counts["Large occluders"] = mCounts[LARGE_OCCLUDER_COUNT];
            counts["Hidden edges dropped"] = mCounts[HIDDEN_EDGE_DROPPED_COUNT];
            counts["Rejected edges"] = mCounts[EDGE_CELL_REJECTED_COUNT];
            counts["Small cells (diameter)"] = mCounts[SMALL_CELL_DIAMETER_REJECTED_COUNT];
            counts["Small cells (inradius)"] = mCounts[SMALL_CELL_INRADIUS_REJECTED_COUNT];
            counts["Small cell programs"] = mCounts[SMALL_CELL_PROGRAM_COUNT];
            counts["Leaf witnesses asked"] = mCounts[LEAF_WITNESS_ASKED_COUNT];
            counts["Leaf witnesses visible"] = mCounts[LEAF_WITNESS_VISIBLE_COUNT];
            counts["Ordering rays cast"] = mCounts[ORDERING_RAY_CAST_COUNT];
            counts["Ordering rays kept"] = mCounts[ORDERING_RAY_KEPT_COUNT];
            counts["Ordering rays added"] = mCounts[ORDERING_RAY_ADDED_COUNT];
            if (mCounts[LATTICE_CHECKED_CELL_COUNT])
            {
                for (int i = LATTICE_CHECKED_CELL_COUNT; i < COUNTER_LAST; i++)
                {
                    counts[std::string("Lattice ") + getLatticeName(i)] = mCounts[i];
                }
            }
        }

        /**@brief The real valued statistics, of which only the smallest seen is kept

        A measure that has never been taken is left out of the map rather than given a value of nought:
        a query that never certified a line did not certify a thin one. */
        void getMeasures(std::map<std::string, double> & measures)
        {
            if (mMeasuresSet[WORST_ACCEPTED_MARGIN]) measures["Thinnest cell"] = mMeasures[WORST_ACCEPTED_MARGIN];
        }

        void display()
        {
            std::cout << "Query : " << mTimers[VISIBILITY_QUERY] << "sec. (" << 1.0 / mTimers[VISIBILITY_QUERY] << " queries/sec.)" << std::endl;
            displayCounts();
            display("Ray tracing:    ", mTimers[RAY_INTERSECTION], mTimers[VISIBILITY_QUERY]); std::cout << std::endl;
            display("Silhouette:     ", mTimers[SILHOUETTE_PROCESSING], mTimers[VISIBILITY_QUERY]); std::cout << std::endl;
            display("Build Polytope: ", mTimers[POLYTOPE_BUILD], mTimers[VISIBILITY_QUERY]); std::cout << std::endl;
            display("Split Polytope: ", mTimers[POLYTOPE_SPLIT], mTimers[VISIBILITY_QUERY]); std::cout << std::endl;
            display("Stabbing line:  ", mTimers[STABBING_LINE_EXTRACTION], mTimers[VISIBILITY_QUERY]); std::cout << std::endl;
            display("Occluders:      ", mTimers[OCCLUDER_TREATMENT], mTimers[VISIBILITY_QUERY]); std::cout << std::endl;
            display("Unknown:        ", getUnkownTime(), mTimers[VISIBILITY_QUERY]); std::cout << std::endl;

            std::cout << std::endl;
        }

        /** @brief The splits skipped and those without a cut, after the split count, when there are any*/
        std::string getSplitDetails() const
        {
            if (mCounts[SPLIT_PLANE_SKIPPED_COUNT] == 0 && mCounts[SPLIT_MISSED_COUNT] == 0)
            {
                return std::string();
            }
            return " (" + std::to_string(mCounts[SPLIT_PLANE_SKIPPED_COUNT]) + " skipped, " + std::to_string(mCounts[SPLIT_MISSED_COUNT]) + " without a cut)";
        }

        /** @brief Count a split that gave aResult: a cut when the cell is on both sides, else a split without a cut*/
        void countSplit(GeometryPositionType aResult)
        {
            inc(aResult == ON_BOTH_SIDES ? POLYTOPE_SPLIT_COUNT : SPLIT_MISSED_COUNT);
        }

        void displayCounts()
        {
            std::cout << "  [Rays:           " << mCounts[RAY_COUNT] << "]"<< std::endl
                      << "  [Splits:         " << mCounts[POLYTOPE_SPLIT_COUNT] << getSplitDetails() << "]" << std::endl
                      << "  [Occluder:       " << mCounts[OCCLUDER_TRIANGLE_COUNT] << "]" << std::endl
                      << "  [Rep. lines:     " << mCounts[REPRESENTATIVE_LINE_ASKED_COUNT]
                      << " (in cell " << mCounts[REPRESENTATIVE_LINE_DIRECT_COUNT]
                      << ", walked " << mCounts[REPRESENTATIVE_LINE_WALKED_COUNT]
                      << ", refused " << mCounts[REPRESENTATIVE_LINE_REJECTED_COUNT] << ")]" << std::endl;

            if (mCounts[SMALL_CELL_DIAMETER_REJECTED_COUNT] || mCounts[SMALL_CELL_INRADIUS_REJECTED_COUNT] || mCounts[SMALL_CELL_PROGRAM_COUNT])
            {
                std::cout << "  [Small cells:    " << mCounts[SMALL_CELL_DIAMETER_REJECTED_COUNT] << " by diameter, " << mCounts[SMALL_CELL_INRADIUS_REJECTED_COUNT]
                          << " by inradius (" << mCounts[SMALL_CELL_PROGRAM_COUNT] << " programs)]" << std::endl;
            }
            if (mCounts[LEAF_WITNESS_ASKED_COUNT])
            {
                std::cout << "  [Leaf witnesses: " << mCounts[LEAF_WITNESS_ASKED_COUNT] << " asked, " << mCounts[LEAF_WITNESS_VISIBLE_COUNT] << " visible]" << std::endl;
            }
            if (mCounts[EDGE_CELL_REJECTED_COUNT])
            {
                std::cout << "  [Rejected edges: " << mCounts[EDGE_CELL_REJECTED_COUNT] << "]" << std::endl;
            }

            if (mCounts[SILHOUETTE_FACE_REJECTED_COUNT] || mCounts[SILHOUETTE_EDGE_DROPPED_COUNT] || mCounts[POLYTOPE_SHADOW_BLOCKED_COUNT])
            {
                std::cout << "  [Beam cull:      " << mCounts[SILHOUETTE_FACE_REJECTED_COUNT] << " faces, "
                          << mCounts[SILHOUETTE_EDGE_DROPPED_COUNT] << " edges, "
                          << mCounts[POLYTOPE_SHADOW_BLOCKED_COUNT] << " cells buried]" << std::endl;
            }

            if (mCounts[OUTLINE_SPLIT_COUNT])
            {
                std::cout << "  [Outline splits: " << mCounts[OUTLINE_SPLIT_COUNT] << "]" << std::endl;
            }

            if (mCounts[FAT_RAY_CAST_COUNT] || mCounts[FAT_RAY_FACE_COUNT])
            {
                std::cout << "  [Fat ray:        " << mCounts[FAT_RAY_CAST_COUNT] << " wide casts, "
                          << mCounts[FAT_RAY_FACE_COUNT] << " faces found beyond the thin line]" << std::endl;
            }

            std::cout << "  [Incidences:     " << mCounts[INCIDENCE_COMBINATORIAL_COUNT] << " combinatorial, "
                      << mCounts[INCIDENCE_NUMERIC_BOUNDARY_COUNT] << " numeric, "
                      << mCounts[INCIDENCE_EXACT_COUNT] << " exact decisions]" << std::endl
                      << "  [Merged:         " << mCounts[COLLAPSED_EDGE_MERGED_COUNT] << " collapsed edges]" << std::endl;

            if (mCounts[SILHOUETTE_PIECE_COUNT])
            {
                std::cout << "  [Silhouettes:    " << mCounts[SILHOUETTE_PIECE_COUNT] << " pieces, "
                          << mCounts[SILHOUETTE_MERGED_EDGE_COUNT] << " edges, "
                          << mCounts[SILHOUETTE_LINE_COUNT] << " lines, "
                          << mCounts[SILHOUETTE_CHAINED_PIECE_COUNT] << " chained]" << std::endl;
            }

            if (mCounts[SOS_TIE_BREAK_COUNT] || mCounts[SOS_RESIDUAL_COUNT] || mCounts[SOS_TANGENCY_COUNT])
            {
                std::cout << "  [SoS:            " << mCounts[SOS_TIE_BREAK_COUNT] << " ties broken, "
                          << mCounts[SOS_RESIDUAL_COUNT] << " residual incidences, "
                          << mCounts[SOS_TANGENCY_COUNT] << " tangencies]" << std::endl;
            }

            if (mCounts[SHADOW_UMBRA_BOUNDARY_COUNT] || mCounts[SHADOW_INTERNAL_COUNT] || mCounts[SHADOW_INDETERMINATE_COUNT])
            {
                std::cout << "  [Shadow arcs:    " << mCounts[SHADOW_UMBRA_BOUNDARY_COUNT] << " umbra boundary, "
                          << mCounts[SHADOW_INTERNAL_COUNT] << " internal, "
                          << mCounts[SHADOW_INDETERMINATE_COUNT] << " indeterminate]" << std::endl;
            }

            if (mCounts[LAZY_DOUBLE_DECISION_COUNT] || mCounts[LAZY_INTERVAL_DECISION_COUNT] || mCounts[LAZY_EXACT_DECISION_COUNT])
            {
                std::cout << "  [Lazy rational:  " << mCounts[LAZY_DOUBLE_DECISION_COUNT] << " double, "
                          << mCounts[LAZY_INTERVAL_DECISION_COUNT] << " MPFI, "
                          << mCounts[LAZY_EXACT_DECISION_COUNT] << " exact decisions, "
                          << mCounts[LAZY_EXACT_EVALUATION_COUNT] << " exact evaluations]" << std::endl;
            }

            if (mCounts[LATTICE_CHECKED_CELL_COUNT])
            {
                std::cout << "  [Lattice check:  ";
                for (int i = LATTICE_CHECKED_CELL_COUNT; i < COUNTER_LAST; i++)
                {
                    if (mCounts[i])
                    {
                        std::cout << (i == LATTICE_CHECKED_CELL_COUNT ? "" : ", ") << mCounts[i] << " " << getLatticeName(i);
                    }
                }
                std::cout << "]" << std::endl;
            }

            if (mMeasuresSet[WORST_ACCEPTED_MARGIN])
            {
                std::cout << "  [Thinnest cell:  " << std::scientific << mMeasures[WORST_ACCEPTED_MARGIN] << std::fixed << " (distance of the closest line certified through a cell to its wall)]" << std::endl;
            }
        }

    private:
        std::vector<int> mCounts;
        std::vector<double> mTimers;
        std::vector<bool> mTimerIsRunning;
        std::vector<double> mMeasures;            /**< @brief The smallest value seen for each MeasureType*/
        std::vector<bool> mMeasuresSet;           /**< @brief Whether anything has been seen for each MeasureType*/

        double mTimerFrequency;

        int mDisplaySplitOccurence;                   /**< @brief The split count periodicity for which the statistics are displayed*/
    };

    /** @brief A high precision timer, that measures the time ellapsed during the execution of the function inside the scope of the time.

    The timer measurement is started at the creation of the timer and stopped at desctruction of the timer.
    */
    class HelperScopedTimer
    {
    public:
        HelperScopedTimer(HelperStatisticCollector* aCollector, TimerType aTimer)
            : mTimer(aTimer),
            mCollector(aCollector)
        {
#ifdef WIN32
            QueryPerformanceCounter((LARGE_INTEGER*)mStartTime);
#else
           mStartTime = clock();
#endif
           mCollector->setTimerIsRunning(mTimer, true);
        }

        ~HelperScopedTimer()
        {
#ifdef WIN32
            unsigned long ellapsedTime[2];
            QueryPerformanceCounter((LARGE_INTEGER*)ellapsedTime);
            ellapsedTime[0] -= mStartTime[0];
            mCollector->incrementTime(mTimer, ellapsedTime[0]);
#else
            mCollector->incrementTime(mTimer, (double) (clock()- mStartTime));
#endif

            mCollector->setTimerIsRunning(mTimer, false);
        }

    private:
#ifdef WIN32
        unsigned long mStartTime[2];
#else
        clock_t mStartTime;
#endif
        TimerType mTimer;
        HelperStatisticCollector* mCollector;
    };
}
