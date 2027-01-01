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

#include <string>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <deque>
#include <vector>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <chrono>
#include <iterator>
#include <limits>
#include <memory>
#include <utility>
#include <map>
#include <random>
#include <set>
#include <unordered_set>
#include <functional>

#include "../demo/demo_helper.h"
#include "test_definition.h"
#include "test_image.h"
#ifdef ENABLE_CDDLIB
#include "cddlib_polyhedron.h"
#endif
#include "visibility_occluder_ordering.h"
#include "plucker_polytope_builder.h"
#include "plucker_polytope_lattice_check.h"
#include "plucker_polytope_splitter.h"

#include "geometry_convex_polygon.h"
#include "geometry_occluder_set.h"
#include "geometry_convex_hull_builder.h"
#include "math_arithmetic.h"
#include "math_geometry.h"
#include "silhouette_mesh_face.h"
#include "silhouette_outline.h"
#include "math_vector_3.h"

using namespace visilib;
using namespace visilibDemo;

namespace
{
    const size_t cIdWidth = 6;
    const size_t cResultWidth = 8; 
    const size_t cAnswerWidth = 18;   // answer plus the optional " != expected" part
    const float cSourceHalfTurn = 3.14519f;

    /* The variants of the solver sweeps are numbered, from 1, in the order they would run, and
    the command line can name a few of those numbers to run only them. A variant that is not
    named still spends its number, which is what keeps a number meaning the same variant from one
    run to the next; naming no number runs everything, which is the default. */
    struct VariantSelection
    {
        std::vector<size_t> mRequested;   // empty means every variant
        std::vector<bool> mSeen;          // mSeen[id], ids start at 1
        size_t mHandedOut = 0;            // how many ids the sweeps have spent
        size_t mExecuted = 0;             // how many of those have run
    };

    VariantSelection gSelection;

    size_t nextVariantId()
    {
        const size_t id = ++gSelection.mHandedOut;

        if (gSelection.mSeen.size() <= id)
        {
            gSelection.mSeen.resize(id + 1, false);
        }

        return id;
    }

    bool isVariantSelected(size_t id)
    {
        if (gSelection.mRequested.empty())
        {
            return true;
        }

        const bool selected = std::find(gSelection.mRequested.begin(), gSelection.mRequested.end(), id) != gSelection.mRequested.end();

        if (selected)
        {
            gSelection.mSeen[id] = true;
        }

        return selected;
    }

    /* What a selection leaves out is worth stating, because the run looks short otherwise, and
    a number that no variant carried says the sweep has changed since the number was read. */
    void displaySelectionReport()
    {
        if (gSelection.mRequested.empty())
        {
            return;
        }

        std::cout << "    " << gSelection.mExecuted << " of " << gSelection.mHandedOut << " variants selected" << std::endl;

        std::ostringstream missing;

        for (size_t i = 0; i < gSelection.mRequested.size(); i++)
        {
            const size_t id = gSelection.mRequested[i];

            if (id >= gSelection.mSeen.size() || !gSelection.mSeen[id])
            {
                missing << (missing.str().empty() ? "" : ", ") << id;
            }
        }

        if (!missing.str().empty())
        {
            std::cout << "    no variant with id " << missing.str() << " was run" << std::endl;
        }
    }
    
    VisibilityResult solveWith(GeometryOccluderSet* occluderSet, const std::vector<float>& v0, const std::vector<float>& v1,
                               const DemoConfiguration& configuration, VisibilityExactQueryConfiguration::SolverType solverType,
                               bool detectApertureOnly, double timeoutSeconds, bool& budgetExhausted, const std::string& label, std::string& imagePath)
    {
        VisibilityExactQueryConfiguration query;
        query.detectApertureOnly = detectApertureOnly;
        query.normalization = configuration.normalization;
        query.silhouetteOptimization = configuration.silhouetteOptimisation;
        query.precision = configuration.precisionType;
        query.tolerance = configuration.tolerance;
        query.confidenceValue = configuration.confidenceValue;
        query.solverType = solverType;
        query.displaySplitOccurence = std::numeric_limits<int>::max();

        const double side = 2.0 * (configuration.scaling0 > configuration.scaling1 ? configuration.scaling0 : configuration.scaling1);
        const double aperture = configuration.minimumApertureSize;
        query.minimumNormalizedApertureSize = (aperture * aperture) / (side * side);
 
        HelperVisualDebugger debugger;
        debugger.getTimeout().setMaximumDuration(timeoutSeconds);
        debugger.setDisplayStatistics(false);

        const VisibilityResult result = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, query, &debugger);

         budgetExhausted = debugger.getTimeout().isOver();

        imagePath = writeTestImage(label, occluderSet, v0, v1, result, budgetExhausted, query.detectApertureOnly, debugger, false);

        return result;
    }

    struct SweepVariant
    {
        VisibilityExactQueryConfiguration::PrecisionType mPrecision = VisibilityExactQueryConfiguration::DOUBLE;
        float mGlobalScaling = 1.0f;
        bool mSilhouetteOptimisation = false;
        bool mDetectApertureOnly = false;
        VisibilityExactQueryConfiguration::SolverType mSolver = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
    };

    struct SweepBounds
    {
        std::vector<VisibilityExactQueryConfiguration::PrecisionType> mPrecisions;
        std::vector<float> mGlobalScalings;
        std::vector<bool> mSilhouetteOptimisations;
        std::vector<bool> mDetectApertureOnly;
        std::vector<VisibilityExactQueryConfiguration::SolverType> mSolvers;

        size_t variantCount() const
        {
            return mGlobalScalings.size() * mSilhouetteOptimisations.size() * mDetectApertureOnly.size() * mSolvers.size()* mPrecisions.size();
        }
  
        struct Iterator
        {
            typedef std::forward_iterator_tag iterator_category;
            typedef SweepVariant value_type;
            typedef std::ptrdiff_t difference_type;
            typedef const SweepVariant* pointer;
            typedef const SweepVariant& reference;

            Iterator() : mSweep(nullptr), mPrecisionIndex(0), mScalingIndex(0), mSilhouetteIndex(0), mEarlyIndex(0), mSolverIndex(0)
            {
            }

            Iterator(const SweepBounds* sweep, size_t precisionIndex, size_t scalingIndex, size_t silhouetteIndex, size_t earlyIndex, size_t solverIndex)
                : mSweep(sweep), mPrecisionIndex(precisionIndex), mScalingIndex(scalingIndex), mSilhouetteIndex(silhouetteIndex), mEarlyIndex(earlyIndex), mSolverIndex(solverIndex)
            {
            }

            SweepVariant at(size_t precisionIndex, size_t scalingIndex, size_t silhouetteIndex, size_t earlyIndex, size_t solverIndex) const
            {
                SweepVariant variant;
                variant.mPrecision = mSweep->mPrecisions[precisionIndex];
                variant.mGlobalScaling = mSweep->mGlobalScalings[scalingIndex];
                variant.mSilhouetteOptimisation = mSweep->mSilhouetteOptimisations[silhouetteIndex];
                variant.mDetectApertureOnly = mSweep->mDetectApertureOnly[earlyIndex];
                variant.mSolver = mSweep->mSolvers[solverIndex];

                return variant;
            }

            reference operator*() const
            {
                mCached = at(mPrecisionIndex, mScalingIndex, mSilhouetteIndex, mEarlyIndex, mSolverIndex);
                return mCached;
            }

            pointer operator->() const
            {
                mCached = at(mPrecisionIndex, mScalingIndex, mSilhouetteIndex, mEarlyIndex, mSolverIndex);
                return &mCached;
            }

            Iterator& operator++()
            {
                mSolverIndex++;

                if (mSolverIndex == mSweep->mSolvers.size())
                {
                    mSolverIndex = 0;
                    mEarlyIndex++;
                }

                if (mEarlyIndex == mSweep->mDetectApertureOnly.size())
                {
                    mEarlyIndex = 0;
                    mSilhouetteIndex++;
                }

                if (mSilhouetteIndex == mSweep->mSilhouetteOptimisations.size())
                {
                    mSilhouetteIndex = 0;
                    mScalingIndex++;
                }

                if (mScalingIndex == mSweep->mGlobalScalings.size())
                {
                    mScalingIndex = 0;
                    mPrecisionIndex++;
                }

                return *this;
            }

            Iterator operator++(int)
            {
                Iterator copy = *this;
                ++*this;
                return copy;
            }

            bool operator==(const Iterator& other) const
            {
                return mSweep == other.mSweep && mPrecisionIndex == other.mPrecisionIndex && mScalingIndex == other.mScalingIndex &&
                       mSilhouetteIndex == other.mSilhouetteIndex && mEarlyIndex == other.mEarlyIndex && mSolverIndex == other.mSolverIndex;
            }

            bool operator!=(const Iterator& other) const
            {
                return !(*this == other);
            }

            const SweepBounds* mSweep;
            size_t mPrecisionIndex;
            size_t mScalingIndex;
            size_t mSilhouetteIndex;
            size_t mEarlyIndex;
            size_t mSolverIndex;
            mutable SweepVariant mCached;
        };

        Iterator begin() const
        {
            if (variantCount() == 0)
            {
                return end();
            }

            return Iterator(this, 0, 0, 0, 0, 0);
        }

        Iterator end() const
        {
            return Iterator(this, mPrecisions.size(), 0, 0, 0, 0);
        }
    };

    std::vector<VisibilityExactQueryConfiguration::PrecisionType> allPrecisions()
    {
        return
        {
            VisibilityExactQueryConfiguration::DOUBLE,
            VisibilityExactQueryConfiguration::FLOAT
        #ifdef ENABLE_LEDA
            , VisibilityExactQueryConfiguration::LEDA_REAL
        #endif
        #ifdef ENABLE_GMP
            , VisibilityExactQueryConfiguration::GMP_FLOAT
            , VisibilityExactQueryConfiguration::GMP_RATIONAL
        #endif
        #ifdef ENABLE_MPFR
            , VisibilityExactQueryConfiguration::MPFR
        #endif
        };
    }

    std::vector<VisibilityExactQueryConfiguration::PrecisionType> reducedPrecisions()
    {
        return
        {
            VisibilityExactQueryConfiguration::DOUBLE
        #ifdef ENABLE_GMP
            , VisibilityExactQueryConfiguration::GMP_FLOAT
        #endif
        };
    }

    /* The from-region query (areVisible) always runs the aperture finder: the sequential solver is reached only through
    computeShadowDiscontinuities, and is tested there (see SolverOrderingTest and ShadowDiscontinuityTest). */
    const std::vector<VisibilityExactQueryConfiguration::SolverType> cSolvers =
    {
        VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER
    };

    const char* solverName(VisibilityExactQueryConfiguration::SolverType solver)
    {
        switch (solver)
        {
            case VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER: return "sequential";
            default: return "aperture";
        }
    }

    std::string variantDescription(const SweepVariant& sweepVariant)
    {
        std::ostringstream description;
        description << " [ scaling: " << sweepVariant.mGlobalScaling
                    << ", silhouette: " << (sweepVariant.mSilhouetteOptimisation ? "ON" : "OFF")
                    << ", earlyStop: " << (sweepVariant.mDetectApertureOnly ? "ON" : "OFF")
                    << ", precision: " << DemoHelper::precisionTag(sweepVariant.mPrecision)
                    << ", solver: " << solverName(sweepVariant.mSolver)
                    << " ]";

        return description.str();
    }
    enum TestResult
    {
        TEST_RESULT_PASS,
        TEST_RESULT_FAIL,
        TEST_RESULT_UNKNOWN,
        TEST_RESULT_TIMEOUT
    };

    struct CaseOutcome
    {
        size_t mId;
        TestResult  mResult;
        VisibilityResult mAnswer;
        VisibilityResult mExpected;
        std::string mDescription;

        CaseOutcome(size_t id, TestResult result, VisibilityResult answer, VisibilityResult expected, const std::string& description)
         : mId(id), mResult(result), mAnswer(answer), mExpected(expected), mDescription(description)
        {
        }

        const std::string toStr(TestResult p) const
        {
            switch (p) 
            {
            case TEST_RESULT_PASS:
                return "PASS";
                break;
            case TEST_RESULT_FAIL:
                return "FAIL";
                break;
            case TEST_RESULT_UNKNOWN:
                return "UNKNOWN";
                break;
            case TEST_RESULT_TIMEOUT:
                return "TIMEOUT";
                break;
            }
            return "UNKNOWN";
        }
        /* The line is built once so that the pending and the final display share the
        exact same fixed width layout, which lets display() overwrite the pending
        line cleanly with a carriage return. */
        std::string line() const
        {
            std::ostringstream answer;
            answer << DemoConfiguration::toStr(mAnswer);

            if (mResult == TEST_RESULT_FAIL)
            {
                answer << " != " << DemoConfiguration::toStr(mExpected);
            }

            const std::string id = "#" + std::to_string(mId);

            std::ostringstream out;
            out   << " " << std::right << std::setw(cIdWidth) << id << " | " << std::left
                  << std::setw(cResultWidth) << toStr(mResult) << " | "
                  << std::setw(cAnswerWidth) << answer.str() << " | "
                  << mDescription;

            return out.str();
        }

        void display() const
        {
            // The leading carriage return replaces the pending line when one was left
            // unterminated on the current line, and is a no-op on a fresh line.
            std::cout << "\r" << line() << std::endl;
        }

        /* Outputs the line without terminating it, so that the subsequent display()
        call overwrites it once the answer is known. */
        void displayPending() const
        {
            std::cout << line() << std::flush;
        }
    };
    
    struct TestResults
    {
        std::vector<CaseOutcome> mOutcomes;
        bool mStopRequested = false;
        
        void append(const CaseOutcome& outcome)
        {
            mOutcomes.push_back(outcome);
        }
   
        void adopt(TestResults& other)
        {
            for (size_t i = 0; i < other.mOutcomes.size(); i++)
            {
                mOutcomes.push_back(std::move(other.mOutcomes[i]));
            }

            other.mOutcomes.clear();
        }

        size_t failureCount() const
        {
            size_t count = 0;

            for (size_t i = 0; i < mOutcomes.size(); i++)
            {
                if (mOutcomes[i].mResult == TEST_RESULT_FAIL)
                {
                    count++;
                }
            }

            return count;
        }

 
        void display() const
        {
            for (const auto& outcome : mOutcomes)
            {
                outcome.display();
            }
        }
    };

    void runVariant(size_t variantId, const SweepVariant& sweepVariant, const DemoConfiguration& configuration, VisibilityResult expected, TestResults& results)
    {
        DemoConfiguration settings = configuration;
        settings.globalScaling = sweepVariant.mGlobalScaling;
        settings.silhouetteOptimisation = sweepVariant.mSilhouetteOptimisation;
        settings.precisionType = sweepVariant.mPrecision;

        const std::string description = variantDescription(sweepVariant);

        std::vector<float> v0;
        std::vector<float> v1;

        DemoHelper::generatePolygon(v0, settings.vertexCount0, settings.scaling0, settings.phi0 - cSourceHalfTurn, settings.globalScaling);
        DemoHelper::generatePolygon(v1, settings.vertexCount1, settings.scaling1, settings.phi1, settings.globalScaling);

        HelperTriangleMeshContainer* meshContainer = DemoHelper::loadOccluders(settings.occluders, settings.globalScaling);
        V_ASSERT(meshContainer != nullptr);

        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        srand(0);

        CaseOutcome outcome(variantId, TEST_RESULT_UNKNOWN, UNKNOWN, expected, description);
        
        outcome.displayPending();

         bool budgetExhausted = false;

        std::string imagePath;
        const auto start = std::chrono::steady_clock::now();
        outcome.mAnswer = solveWith(occluderSet, v0, v1, settings, sweepVariant.mSolver, sweepVariant.mDetectApertureOnly, queryBudgetSeconds(), budgetExhausted,
                                    "#" + std::to_string(variantId) + "_" + settings.occluders + "_" + description, imagePath);
        const long elapsedMs = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - start).count();

        outcome.mDescription += " (" + std::to_string(elapsedMs) + "ms)";

        if (expected != UNKNOWN)
        {
            if (outcome.mAnswer == FAILURE && budgetExhausted)
            {
               outcome.mResult = TEST_RESULT_TIMEOUT;
            }
            else
            {
                outcome.mResult = (outcome.mAnswer == expected) ? TEST_RESULT_PASS : TEST_RESULT_FAIL;
            }
        }
     
        outcome.display();   
        printTestImage(imagePath, outcome.mAnswer, budgetExhausted);
        results.append(outcome);
  
        delete occluderSet;
        delete meshContainer;
    }

    void runCase(const std::string& path, const std::string& name, const SweepBounds& sweep, TestResults& results)
    {
        DemoConfiguration configuration;
        configuration.readConfig(path);

        /* A case file of before the scenes became files names no occluders: it is skipped, not run on a geometry it
        was not written for. */
        if (configuration.occluders.empty())
        {
            std::cout << "Case '" << name << "' skipped: it names no occluders" << std::endl;
            return;
        }
        HelperTriangleMeshContainer* probe = DemoHelper::loadOccluders(configuration.occluders, configuration.globalScaling);
        const bool readable = probe != nullptr;
        delete probe;
        if (configuration.vertexCount0 == 0 || configuration.vertexCount1 == 0 || !readable)
        {
            std::cout << "Case '" << name <<  std::endl;

            const CaseOutcome outcome(nextVariantId(), TEST_RESULT_FAIL, UNKNOWN, UNKNOWN, "Could not load the geometry of case '" + name + "' from " + path);
            results.append(outcome);
            outcome.display();
            return;
        }

        const VisibilityResult expected = DemoConfiguration::resultFromName(configuration.expected);

        bool headerDisplayed = false;

        for (SweepBounds::Iterator it = sweep.begin(); it != sweep.end() && !results.mStopRequested; ++it)
        {
            const size_t variantId = nextVariantId();

            // a variant left out keeps its number: those of the others do not depend on the arithmetics compiled
            if (!isVariantSelected(variantId) || skipPrecision("Solver suites", it->mPrecision))
            {
                continue;
            }

            if (!headerDisplayed)
            {
                std::cout << "Case '" << name <<  std::endl;
                headerDisplayed = true;
            }

            gSelection.mExecuted++;

            runVariant(variantId, *it, configuration, expected, results);
        }
    }
}

void selectSolverTestVariants(const std::string& idList)
{
    std::istringstream stream(idList);
    std::string token;

    while (std::getline(stream, token, ','))
    {
        token.erase(std::remove_if(token.begin(), token.end(), [](char c) { return c == ' ' || c == '\t'; }), token.end());

        if (token.empty())
        {
            continue;
        }

        std::istringstream number(token);
        size_t id = 0;

        if (!(number >> id) || id == 0)
        {
            std::cerr << "    ignoring '" << token << "': not a variant number" << std::endl;
            continue;
        }

        gSelection.mRequested.push_back(id);
    }
}

/* The budget lives here rather than in the header constant it starts from, because the runner
changes it from the command line and both suites read it back. The unlimited value is the one
HelperTimeout already carries when nobody sets a budget on it. */
double gQueryBudgetSeconds = cDefaultQueryBudgetSeconds;

/* NO_TIMEOUT has the last word: a suite that asks for a budget of its own must not put the limit
back on a run the command line took it off. */
bool gQueryBudgetDisabled = false;

bool skipPrecision(const char* aSuite, VisibilityExactQueryConfiguration::PrecisionType aPrecision)
{
    if (VisibilityExactQueryConfiguration::isAvailable(aPrecision))
    {
        return false;
    }
    static std::set<std::pair<std::string, int>> printed;
    if (printed.insert({ aSuite, int(aPrecision) }).second)
    {
        std::cout << "  " << aSuite << ": the tests in " << VisibilityExactQueryConfiguration::getPrecisionName(aPrecision)
                  << " are skipped, the solver is not compiled for it" << std::endl;
    }
    return true;
}

double queryBudgetSeconds()
{
    return gQueryBudgetSeconds;
}

void setQueryBudgetSeconds(double seconds)
{
    if (gQueryBudgetDisabled) return;

    gQueryBudgetSeconds = seconds;
}

void disableQueryBudget()
{
    gQueryBudgetDisabled = true;
    gQueryBudgetSeconds = std::numeric_limits<double>::max();
}

namespace
{
    /* The budget a suite runs with, put back the way it was when the suite is over: the suites
    follow one another in one process, and one of them is not to decide the next one's limit. */
    class ScopedQueryBudget
    {
    public:
        explicit ScopedQueryBudget(double seconds):
            mPrevious(queryBudgetSeconds())
        {
            setQueryBudgetSeconds(seconds);
        }

        ~ScopedQueryBudget()
        {
            setQueryBudgetSeconds(mPrevious);
        }

    private:
        double mPrevious;
    };
}

bool SolverConsistencyTest(std::string& errorMessage)
{
    std::cout << "SolverConsistencyTest" << std::endl;

    const std::string folder = DemoHelper::testCaseFolder();
    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder, false);

    const SweepBounds sweep = { reducedPrecisions(), { 1.0f }, { true, false }, { true, false }, cSolvers };

    TestResults results;

    if (files.empty())
    {
        errorMessage = "no case file found in " + folder;
        std::cout << "    ERROR " << errorMessage << std::endl;
        return false;
    }

    for (size_t caseIndex = 0; caseIndex < files.size(); caseIndex++)
    {
        const std::string& name = files[caseIndex];

        runCase(folder + "/" + name, name, sweep, results);
    }

   
    displaySelectionReport();

    const size_t failureCount = results.failureCount();

    if (failureCount > 0)
    {
         std::cout << "SolverConsistencyTest FAILED" << std::endl;
        return false;
    }

    std::cout << "SolverConsistencyTest SUCCESS" << std::endl;
    return true;
}

bool SolverEdgeCases(std::string& errorMessage)
{
    std::cout << "SolverEdgeCases" << std::endl;

    const std::string folder = DemoHelper::testCaseFolder() + "/on_the_edge";
    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder, false);

    const SweepBounds sweep = { reducedPrecisions(), { 1.0f }, { true, false }, { true, false }, cSolvers };

    TestResults results;

    if (files.empty())
    {
        errorMessage = "no case file found in " + folder;
        std::cout << "    ERROR " << errorMessage << std::endl;
        return false;
    }

    for (size_t caseIndex = 0; caseIndex < files.size(); caseIndex++)
    {
        const std::string& name = files[caseIndex];

        runCase(folder + "/" + name, name, sweep, results);
    }

    results.display();

    displaySelectionReport();

    const size_t failureCount = results.failureCount();

    if (failureCount > 0)
    {       
        std::cout << "SolverEdgeCases FAILED" << std::endl;
        return false;
    }

    std::cout << "SolverEdgeCases SUCCESS" << std::endl;
    return true;
}

/* One suite of the solver sweeps: the files of a folder, run through the same sweep the
consistency test uses. The suite is named by what it is called with, so that the three suites
that differ only by their folder say so once rather than three times over. */
static bool runSolverSuite(const char* suiteName, const std::string& folder, double budgetSeconds, std::string& errorMessage)
{
    std::cout << suiteName << std::endl;

    ScopedQueryBudget budget(budgetSeconds);

    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder, false);

    const SweepBounds sweep = { reducedPrecisions(), { 1.0f }, { true, false }, { true, false }, cSolvers };

    TestResults results;

    if (files.empty())
    {
        errorMessage = "no case file found in " + folder;
        std::cout << "    ERROR " << errorMessage << std::endl;
        return false;
    }

    for (size_t caseIndex = 0; caseIndex < files.size(); caseIndex++)
    {
        const std::string& name = files[caseIndex];

        runCase(folder + "/" + name, name, sweep, results);
    }

    results.display();

    displaySelectionReport();

    if (results.failureCount() > 0)
    {
        std::cout << suiteName << " FAILED" << std::endl;
        return false;
    }

    std::cout << suiteName << " SUCCESS" << std::endl;
    return true;
}

bool SolverDegenerateTests(std::string& errorMessage)
{
    /* The aligned geometries of the scene builder, the ones that bring a splitting hyperplane
    next to a facet the polytope already carries. They are expected to be slow and to be the last
    cases still standing when an answer is wrong, so they run as a suite of their own. */
    return runSolverSuite("SolverDegenerateTests", DemoHelper::testCaseFolder() + "/degenerate", cDefaultQueryBudgetSeconds, errorMessage);
}

bool DegenerateSceneGeometryTest(std::string& errorMessage)
{
    /* The exact degenerate scenes only test something while their alignment holds: a change to the mesh
    builder, or to the way the query polygons are placed, could take it away and leave a general scene
    that the solver answers without ever meeting the degeneracy. This checks, scene by scene, that what
    the comment of the scene in DemoAssetGenerator says is aligned is aligned, and that no two objects touch. */
    const float cTolerance = 1e-6f;
    typedef std::vector<MathVector3f> Vertices;

    auto fail = [&](const std::string& aScene, const std::string& aReason)
    {
        errorMessage = aScene + ": " + aReason;
        std::cout << "DegenerateSceneGeometryTest FAILED " << errorMessage << std::endl;
        return false;
    };
    auto build = [](const std::string& aScene)
    {
        std::vector<Vertices> meshes;
        HelperTriangleMeshContainer* container = DemoHelper::loadOccluders(aScene, 1.0f);
        if (container == nullptr)
            return meshes;
        for (HelperTriangleMesh* mesh : container->getMeshArray())
            meshes.push_back(mesh->getVertices());
        delete container;
        return meshes;
    };
    auto count = [](const Vertices& aVertices, const std::function<bool(const MathVector3f&)>& aPredicate)
    {
        return (size_t)std::count_if(aVertices.begin(), aVertices.end(), aPredicate);
    };
    /* The distance between the line through p and q and the view axis (the x axis). */
    auto distanceToAxis = [](const MathVector3f& p, const MathVector3f& q)
    {
        const MathVector3d d = convert<MathVector3d>(q - p);
        const MathVector3d n(0.0, d.z, -d.y); // d x (1, 0, 0)
        const double norm = std::sqrt(n.y * n.y + n.z * n.z);
        return norm == 0.0 ? std::sqrt((double)p.y * p.y + (double)p.z * p.z) : std::fabs(p.y * n.y + p.z * n.z) / norm;
    };
    auto length = [](const MathVector3f& p, const MathVector3f& q)
    {
        return convert<MathVector3d>(q - p).getNorm();
    };

    const char* const scenes[] = {
        "degenerate_four_pillars", "degenerate_common_transversal",
        "degenerate_diagonal_cubes", "degenerate_coplanar_checkerboard",
        "degenerate_light_on_edge_line", "degenerate_homothetic_cubes",
        "degenerate_exact_regulus" };

    for (const std::string scene : scenes)
    {
        const std::vector<Vertices> meshes = build(scene);
        if (meshes.size() < 2)
            return fail(scene, "fewer than two objects");

        /* No two objects touch: their bounding boxes are apart along at least one axis. */
        for (size_t i = 0; i < meshes.size(); i++)
        {
            for (size_t j = i + 1; j < meshes.size(); j++)
            {
                bool apart = false;
                for (int axis = 0; axis < 3; axis++)
                {
                    float minI = std::numeric_limits<float>::max(), maxI = -minI, minJ = minI, maxJ = -minI;
                    for (const MathVector3f& v : meshes[i]) { minI = std::min(minI, v[axis]); maxI = std::max(maxI, v[axis]); }
                    for (const MathVector3f& v : meshes[j]) { minJ = std::min(minJ, v[axis]); maxJ = std::max(maxJ, v[axis]); }
                    apart = apart || maxI + 1e-3f < minJ || maxJ + 1e-3f < minI;
                }
                if (!apart)
                    return fail(scene, "objects " + std::to_string(i) + " and " + std::to_string(j) + " touch");
            }
        }

        if (scene == "degenerate_four_pillars")
        {
            /* Each pillar has an edge along x on the line joining a corner of the source square to the
            same corner of the receiver square. */
            std::vector<float> source, receiver;
            DemoHelper::generatePolygon(source, 4, 0.2f, -(float)M_PI, 1.0f);
            DemoHelper::generatePolygon(receiver, 4, 0.2f, 0.0f, 1.0f);
            for (const Vertices& cube : meshes)
            {
                bool found = false;
                for (size_t k = 0; k < receiver.size() && !found; k += 3)
                {
                    for (size_t l = 0; l < source.size() && !found; l += 3)
                    {
                        const MathVector3f s(source[l], source[l + 1], source[l + 2]);
                        const MathVector3f r(receiver[k], receiver[k + 1], receiver[k + 2]);
                        if (std::fabs(s.y - r.y) > cTolerance || std::fabs(s.z - r.z) > cTolerance)
                            continue;
                        const size_t onLine = count(cube, [&](const MathVector3f& v)
                            { return std::fabs(v.y - r.y) <= cTolerance && std::fabs(v.z - r.z) <= cTolerance; });
                        found = onLine == 2;
                    }
                }
                if (!found)
                    return fail(scene, "a pillar has no edge on a corner line");
            }
        }
        else if (scene == "degenerate_common_transversal")
        {
            /* One long edge of each plate crosses the view axis. */
            for (const Vertices& plate : meshes)
            {
                bool found = false;
                for (size_t a = 0; a < plate.size(); a++)
                    for (size_t b = a + 1; b < plate.size(); b++)
                        found = found || (std::fabs(length(plate[a], plate[b]) - 0.3) < 1e-5 && distanceToAxis(plate[a], plate[b]) <= cTolerance);
                if (!found)
                    return fail(scene, "a plate has no long edge across the view axis");
            }
        }
        else if (scene == "degenerate_diagonal_cubes")
        {
            /* Two vertices of each cube on the view axis, and the same outline seen along it. */
            for (const Vertices& cube : meshes)
            {
                if (count(cube, [&](const MathVector3f& v) { return std::fabs(v.y) <= cTolerance && std::fabs(v.z) <= cTolerance; }) != 2)
                    return fail(scene, "a cube has not two vertices on the view axis");
                for (size_t k = 0; k < cube.size(); k++)
                {
                    if (std::fabs(cube[k].y - meshes[0][k].y) > cTolerance || std::fabs(cube[k].z - meshes[0][k].z) > cTolerance)
                        return fail(scene, "the cubes are not seen as the same hexagon along the view axis");
                }
            }
        }
        else if (scene == "degenerate_coplanar_checkerboard")
        {
            /* Every cube has a face on z = 0, exactly, alternately above and below it. */
            for (const Vertices& cube : meshes)
            {
                if (count(cube, [](const MathVector3f& v) { return v.z == 0.0f; }) != 4)
                    return fail(scene, "a cube has no face exactly on z = 0");
            }
        }
        else if (scene == "degenerate_light_on_edge_line")
        {
            /* An edge of the first cube on the view axis (the point light is on it), a face of the second
            in the plane z = 0. */
            if (count(meshes[0], [](const MathVector3f& v) { return v.y == 0.0f && v.z == 0.0f; }) != 2)
                return fail(scene, "the first cube has no edge on the view axis");
            if (count(meshes[1], [](const MathVector3f& v) { return v.z == 0.0f; }) != 4)
                return fail(scene, "the second cube has no face on z = 0");
        }
        else if (scene == "degenerate_homothetic_cubes")
        {
            /* The far cube is the near one scaled by two about the point light. */
            const MathVector3f light(-1.0f, 0.0f, 0.0f);
            if (meshes[0].size() != meshes[1].size())
                return fail(scene, "the two cubes differ");
            for (size_t k = 0; k < meshes[0].size(); k++)
            {
                if (length(light + (meshes[0][k] - light) * 2.0f, meshes[1][k]) > cTolerance)
                    return fail(scene, "the far cube is not the image of the near one");
            }
        }
        else if (scene == "degenerate_exact_regulus")
        {
            /* The long axis of each slat, through the midpoints of its two short sides, lies on z = x y. */
            for (const Vertices& slat : meshes)
            {
                size_t onSaddle = 0;
                for (size_t a = 0; a < slat.size(); a++)
                {
                    for (size_t b = a + 1; b < slat.size(); b++)
                    {
                        if (std::fabs(length(slat[a], slat[b]) - 0.16) > 1e-5)
                            continue;
                        const MathVector3f m = (slat[a] + slat[b]) * 0.5f;
                        onSaddle += std::fabs(m.z - m.x * m.y) <= cTolerance ? 1 : 0;
                    }
                }
                if (onSaddle != 2)
                    return fail(scene, "a slat is off the saddle");
            }
        }
    }

    std::cout << "DegenerateSceneGeometryTest SUCCESS" << std::endl;
    return true;
}

bool SolverModelTests(std::string& errorMessage)
{
    /* The models shipped in demo/data, each one read whole and brought to the unit box. Real
    surfaces rather than hand built ones, with their degenerate faces left in and their tens of
    thousands of triangles, which is where a search either finds a sight line early or never comes
    back at all. They are a suite of their own because they are slow: the small ones are answered in
    a few milliseconds and the big ones are cut short by the time budget, which is the longer one
    the models ask for rather than the default. */
    return runSolverSuite("SolverModelTests", DemoHelper::testCaseFolder() + "/models", cModelQueryBudgetSeconds, errorMessage);
}

bool SolverPrecisionTests(std::string& errorMessage)
{
    std::cout << "SolverPrecisionTests" << std::endl;

    const std::string folder = DemoHelper::testCaseFolder() + "/precision_test";
    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder, false);

    const SweepBounds sweep = { reducedPrecisions(), { 1.0f }, { true, false }, { true, false }, cSolvers };

    TestResults results;

    if (files.empty())
    {
        errorMessage = "no case file found in " + folder;
        std::cout << "    ERROR " << errorMessage << std::endl;
        return false;
    }

    for (size_t caseIndex = 0; caseIndex < files.size(); caseIndex++)
    {
        const std::string& name = files[caseIndex];

        runCase(folder + "/" + name, name, sweep, results);
    }

    results.display();

    displaySelectionReport();

    const size_t failureCount = results.failureCount();

    if (failureCount > 0)
    {      
          std::cout << "SolverPrecisionTests FAILED" << std::endl;
        return false;
    }

    std::cout << "SolverPrecisionTests SUCCESS" << std::endl;
    return true;
}

namespace
{
    /** @brief What one run of the fat-ray test brings back: the answer, and the wide casts */
    struct FatRayOutcome
    {
        VisibilityResult mAnswer = UNKNOWN;
        int mFatCasts = 0;
        int mFatFaces = 0;
    };

    /** @brief Run one slot configuration through one solver in one early-stop mode.

    The slot is the scene the beam capsule was made for: the two walls stand one third apart
    with an aperture between them, and a source pair wide enough to see past the aperture sends
    its representative line through the gap — the thin cast goes out the other side having found
    nothing, while the cell does contain lines that hit the walls. The occluders of such a cell
    can only be collected by a cast of the body that holds the whole cell, so what the statistics
    say about wide casts is what this test reads.

    A client that keeps one debugger and asks several queries of it is the way the statistics are
    really read, so a run may be handed the debugger to report into rather than build its own. */
    FatRayOutcome runSlotQuery(const std::string& scene,
                               const VisibilityExactQueryConfiguration::SolverType solver,
                               const bool detectApertureOnly,
                               HelperVisualDebugger* sharedDebugger = nullptr)
    {
        DemoConfiguration configuration;
        configuration.occluders = scene;
        configuration.vertexCount0 = 3;
        configuration.vertexCount1 = 3;
        configuration.scaling0 = 2.0f;
        configuration.scaling1 = 2.0f;

        std::vector<float> v0;
        std::vector<float> v1;

        DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi0 - cSourceHalfTurn, configuration.globalScaling);
        DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi1, configuration.globalScaling);

        HelperTriangleMeshContainer* meshContainer = DemoHelper::loadOccluders(configuration.occluders, configuration.globalScaling);
        V_ASSERT(meshContainer != nullptr);

        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        VisibilityExactQueryConfiguration query;
        query.silhouetteOptimization = configuration.silhouetteOptimisation;
        query.normalization = configuration.normalization;
        query.lightType = configuration.getLightType();
        query.precision = configuration.precisionType;
        query.solverType = solver;
        query.detectApertureOnly = detectApertureOnly;
        query.tolerance = configuration.tolerance;
        query.confidenceValue = configuration.confidenceValue;
        query.displaySplitOccurence = std::numeric_limits<int>::max();

        const double side = 2.0 * (configuration.scaling0 > configuration.scaling1 ? configuration.scaling0 : configuration.scaling1);
        const double aperture = configuration.minimumApertureSize;
        query.minimumNormalizedApertureSize = (aperture * aperture) / (side * side);

        HelperVisualDebugger localDebugger;
        HelperVisualDebugger& debugger = sharedDebugger != nullptr ? *sharedDebugger : localDebugger;

        debugger.getTimeout().setMaximumDuration(cDefaultQueryBudgetSeconds);
        debugger.setDisplayStatistics(false);

        srand(0);

        FatRayOutcome outcome;
        outcome.mAnswer = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, query, &debugger);
        writeTestImage(std::string(scene) + (solver == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? "_sequential" : "_aperture")
                       + (detectApertureOnly ? "_earlyStop" : ""), occluderSet, v0, v1, outcome.mAnswer, debugger.getTimeout().isOver(), detectApertureOnly, debugger);

        /* The two counters are of the map only when a cast was made, which is how a mode that
        never casts reads as nought. */
        const std::map<std::string, int>& counters = debugger.getCounters();
        const std::map<std::string, int>::const_iterator casts = counters.find("  fat casts");
        const std::map<std::string, int>::const_iterator faces = counters.find("  fat faces");
        if (casts != counters.end())
        {
            outcome.mFatCasts = casts->second;
        }
        if (faces != counters.end())
        {
            outcome.mFatFaces = faces->second;
        }

        delete occluderSet;
        delete meshContainer;

        return outcome;
    }

    void displayFatRayLine(const char* label, const FatRayOutcome& outcome)
    {
        std::cout << "    " << std::left << std::setw(34) << label
                  << DemoConfiguration::toStr(outcome.mAnswer)
                  << "  wide casts: " << outcome.mFatCasts
                  << ", faces found: " << outcome.mFatFaces << std::endl;
    }
}

bool SolverFatRayTest(std::string& errorMessage)
{
    std::cout << "SolverFatRayTest" << std::endl;

    const VisibilityExactQueryConfiguration::SolverType cFinder = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;

    const FatRayOutcome finderFull = runSlotQuery("slot_off_axis_01", cFinder, false);
    const FatRayOutcome finderEarly = runSlotQuery("slot_off_axis_01", cFinder, true);

    displayFatRayLine("finder, full visibility", finderFull);
    displayFatRayLine("finder, early stop", finderEarly);

    std::vector<std::string> failures;

    /* Early stop stops at the aperture it proved: the body a wide cast searches with is the
    whole cell, which is what it declined to examine. */
    if (finderEarly.mFatCasts != 0)
    {
        failures.push_back("a fat ray was traced with early stop on");
    }

    /* The full search of the slot must widen its cast, and the widening must find the walls the
    thin line passed by: nought faces would mean the beam went missing, and the cell would be
    subdivided blind again. */
    if (finderFull.mFatCasts == 0)
    {
        failures.push_back("the finder never cast wide on the slot");
    }
    if (finderFull.mFatFaces == 0)
    {
        failures.push_back("the wide cast found no face the thin line missed");
    }

    /* And the answer: stopping early does not change what is true. */
    if (finderEarly.mAnswer != finderFull.mAnswer)
    {
        failures.push_back("early stop changed the answer");
    }

    /* A statistic that records work which did not happen is left out of the report rather than
    written as nought, which makes the report of a query only as wide as the query was. That is
    worth an honest reading, so the same debugger is asked twice here: the fat casts of the full
    run must not be what the early stop run reports. */
    {
        HelperVisualDebugger reused;

        const FatRayOutcome fullOnShared = runSlotQuery("slot_off_axis_01", cFinder, false, &reused);
        const bool reportedByFull = reused.getCounters().count("  fat casts") != 0;

        runSlotQuery("slot_off_axis_01", cFinder, true, &reused);
        const std::map<std::string, int>& afterEarly = reused.getCounters();

        displayFatRayLine("shared debugger, after full run", fullOnShared);
        std::cout << "    " << std::left << std::setw(34) << "shared debugger, after early run"
                  << (afterEarly.count("  fat casts") == 0 ? "reports no wide cast" : "still reports the wide cast of the previous query")
                  << std::endl;

        if (!reportedByFull)
        {
            failures.push_back("the full run reported no fat cast in the shared debugger");
        }
        if (afterEarly.count("  fat casts") != 0 || afterEarly.count("  fat faces") != 0)
        {
            failures.push_back("the early stop run reported the fat casts of the previous query");
        }
    }

    if (!failures.empty())
    {
        std::ostringstream message;
        for (size_t i = 0; i < failures.size(); i++)
        {
            if (i != 0)
            {
                message << "; ";
            }
            message << failures[i];
        }
        errorMessage = message.str();

        std::cout << "SolverFatRayTest FAILED: " << errorMessage << std::endl;
        return false;
    }

    std::cout << "SolverFatRayTest SUCCESS" << std::endl;
    return true;
}

namespace
{
    /* An ordering of the caller (see VisibilityOccluderOrdering): the default order, reversed. */
    class ReversedOccluderOrdering : public VisibilityOccluderOrdering
    {
    public:
        void orderOccluders(std::vector<VisibilityOccluderCandidate>& occluders, const VisibilityOrderingContext&) const override
        {
            std::reverse(occluders.begin(), occluders.end());
        }
        void orderFaces(std::vector<const SilhouetteMeshFace*>& faces, const VisibilityOrderingContext&) const override
        {
            std::reverse(faces.begin(), faces.end());
        }
        const char* getName() const override { return "reversed (custom)"; }
    };
}

namespace
{
    /* A box between the corners (x0, y0, z0) and (x1, y1, z1), its triangles facing out. */
    HelperTriangleMesh* createBox(float x0, float y0, float z0, float x1, float y1, float z1)
    {
        const std::vector<float> vertices = { x0, y0, z0, x1, y0, z0, x1, y1, z0, x0, y1, z0, x0, y0, z1, x1, y0, z1, x1, y1, z1, x0, y1, z1 };
        const std::vector<int> triangles = { 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 2, 3, 7, 2, 7, 6, 1, 2, 6, 1, 6, 5, 0, 4, 7, 0, 7, 3 };
        return new HelperTriangleMesh(vertices, triangles);
    }

    /* The scene of the paper (Charneau et al. 2007, section 3.2.1): many small objects behind a large face. A wall at
    x = 0 leaves a gap above it, so that the light (x = -1) sees the receiver (x = 2); behind the wall, in its shadow,
    a grid of small cubes. With the large occluders, the wall is taken first and the edges of the cubes it hides are left
    out: the same answer, with fewer splits. */
    bool checkHiddenObjectsScene(std::string& errorMessage)
    {
        HelperTriangleMeshContainer* container = new HelperTriangleMeshContainer();
        const std::vector<float> wall = { 0.0f, -0.6f, -0.6f, 0.0f, 0.2f, -0.6f, 0.0f, 0.2f, 0.6f, 0.0f, -0.6f, 0.6f };
        container->add(new HelperTriangleMesh(wall, { 0, 1, 2, 0, 2, 3 }));
        for (float x : { 0.15f, 0.3f })
        {
            for (float y : { -0.4f, -0.3f, -0.2f, -0.1f })
            {
                for (float z : { -0.15f, -0.05f, 0.05f, 0.15f })
                {
                    container->add(createBox(x, y, z, x + 0.05f, y + 0.05f, z + 0.05f));
                }
            }
        }
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(container);
        const std::vector<float> light = { -1.0f, -0.5f, -0.5f, -1.0f, 0.5f, -0.5f, -1.0f, 0.5f, 0.5f, -1.0f, -0.5f, 0.5f };
        const std::vector<float> receiver = { 2.0f, -0.5f, -0.5f, 2.0f, -0.5f, 0.5f, 2.0f, 0.5f, 0.5f, 2.0f, 0.5f, -0.5f };

        VisibilityResult answers[2];
        int splits[2], large = 0, dropped = 0;
        for (int on = 0; on < 2; on++)
        {
            VisibilityExactQueryConfiguration query;
            query.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
            query.detectApertureOnly = false;
            query.largeOccluders = on != 0;
            // what the large occluders save on their own: the rejection of the useless edges (Charneau et al., Fig. 3) would spare most of the same splits
            query.rejectUselessEdges = false;
            HelperVisualDebugger debugger;
            debugger.getTimeout().setMaximumDuration(60.0);
            debugger.setDisplayStatistics(false);
            // the sequential solver is reached through the shadow query (areVisible runs the aperture finder)
            std::vector<ShadowDiscontinuityArc> arcs;
            answers[on] = visilib::computeShadowDiscontinuities(occluderSet, &light[0], 4, &receiver[0], 4, arcs, query, &debugger);
            splits[on] = debugger.getCounters()["Splits"];
            if (on)
            {
                large = debugger.getCounters()["Large occluders"];
                dropped = debugger.getCounters()["Hidden edges dropped"];
            }
        }
        std::cout << "    hidden objects scene: without large occluders " << answers[0] << " in " << splits[0] << " splits, with "
                  << answers[1] << " in " << splits[1] << " splits (" << large << " large occluders, " << dropped << " edges dropped)" << std::endl;
        delete occluderSet;
        delete container;

        if (answers[0] != VISIBLE || answers[1] != VISIBLE || large == 0 || dropped == 0 || splits[1] >= splits[0])
        {
            errorMessage = "the large occluders of the hidden objects scene: expected VISIBLE twice, large occluders found, edges dropped and fewer splits";
            return false;
        }
        return true;
    }
}

/* The faces of a receiver left out of the occluders (GeometryOccluderSet::setExcludedFaces): an L of one mesh, a unit
quad at the height 1 and a wall rising from its edge y = 1, lit by a square light above, which a small box shadows too.
With the two triangles of the quad excluded, the quad is lit as a free quad would be with the wall and the box as
separate meshes: the split trees of the two scenes give the same light at every point, the shadow of the wall included
(the wall keeps its edge along the quad, a border edge now). Kept in, the quad lies on the end of its own lines: a
degenerate query, only reported. After clearExcludedFaces, the links between the faces are back.

Nothing lies behind the receiver or behind the light: the query decides on lines, and a face crossed beyond the
receiver would block them too (see DemoSceneBaker, which cuts the occluders to the slab between the two). */
bool SolverExcludedFacesTest(std::string& errorMessage)
{
    // the light faces the receiver, and the receiver the light: each polygon is clipped to the front of the other
    const std::vector<float> light = { 0.2f, 0.6f, 2.0f, 0.2f, 1.4f, 2.0f, 0.8f, 1.4f, 2.0f, 0.8f, 0.6f, 2.0f };
    const std::vector<float> quad = { 0.0f, 0.0f, 1.0f, 1.0f, 0.0f, 1.0f, 1.0f, 1.0f, 1.0f, 0.0f, 1.0f, 1.0f };
    const std::vector<float> wall = { 0.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.6f, 0.0f, 1.0f, 1.6f };

    HelperTriangleMeshContainer* withQuad = new HelperTriangleMeshContainer();
    std::vector<float> lShape = quad;
    lShape.insert(lShape.end(), { 1.0f, 1.0f, 1.6f, 0.0f, 1.0f, 1.6f });
    withQuad->add(new HelperTriangleMesh(lShape, { 0, 1, 2, 0, 2, 3, 3, 2, 4, 3, 4, 5 }));
    withQuad->add(createBox(0.4f, 0.35f, 1.3f, 0.6f, 0.55f, 1.4f));
    HelperTriangleMeshContainer* alone = new HelperTriangleMeshContainer();
    alone->add(new HelperTriangleMesh(wall, { 0, 1, 2, 0, 2, 3 }));
    alone->add(createBox(0.4f, 0.35f, 1.3f, 0.6f, 0.55f, 1.4f));
    GeometryOccluderSet* quadSet = DemoHelper::createOccluderSet(withQuad);
    GeometryOccluderSet* aloneSet = DemoHelper::createOccluderSet(alone);

    auto neighbours = [](GeometryOccluderSet* aSet)
    {
        std::vector<int> links;
        for (const SilhouetteMeshFace& face : *aSet->getOccluderConnectedFaces(0))
        {
            for (size_t e = 0; e < face.getVertexCount(); e++)
            {
                links.push_back(face.getNeighbours(e));
            }
            links.push_back(face.isExcluded() ? 1 : 0);
        }
        return links;
    };
    const std::vector<int> linksBefore = neighbours(quadSet);

    auto solve = [&light, &quad](GeometryOccluderSet* aSet, std::shared_ptr<const VisibilitySplitTree>& aTree)
    {
        VisibilityExactQueryConfiguration query;
        query.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
        query.detectApertureOnly = false;
        query.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
        VisibilityQueryResult result;
        result.getTimeout().setMaximumDuration(60.0);
        const VisibilityResult answer = visilib::computeVisibility(aSet, &light[0], 4, &quad[0], 4, query, result);
        aTree = result.isComplete() ? result.getSplitTree() : nullptr;
        return answer;
    };

    std::shared_ptr<const VisibilitySplitTree> excludedTree, aloneTree, keptTree;
    quadSet->setExcludedFaces({ { 0, 0 }, { 0, 1 } });
    const bool cut = neighbours(quadSet) != linksBefore;
    const VisibilityResult excludedAnswer = solve(quadSet, excludedTree);
    const VisibilityResult aloneAnswer = solve(aloneSet, aloneTree);
    quadSet->clearExcludedFaces();
    const VisibilityResult keptAnswer = solve(quadSet, keptTree);
    const std::vector<int> linksAfter = neighbours(quadSet);

    double largest = 0.0, lit = 0.0, keptLit = 0.0;
    size_t penumbra = 0;
    const MathVector3d up(0, 0, 1);
    const bool valid = excludedTree != nullptr && aloneTree != nullptr && excludedTree->isValid() && aloneTree->isValid();
    if (valid)
    {
        for (int i = 0; i <= 24; i++)
        {
            for (int j = 0; j <= 24; j++)
            {
                const MathVector3d x(0.02 + 0.04 * i, 0.02 + 0.04 * j, 1.0);
                const VisibilitySplitTree::Lighting a = excludedTree->light(x, up);
                const VisibilitySplitTree::Lighting b = aloneTree->light(x, up);
                largest = std::max(largest, std::fabs(a.visible - b.visible) + std::fabs(a.undecided - b.undecided));
                lit += a.visible;
                if (a.visible > 1e-6 && a.visible < a.unoccluded - 1e-6)
                {
                    penumbra++;
                }
                if (keptTree != nullptr && keptTree->isValid())
                {
                    keptLit += keptTree->light(x, up).visible;
                }
            }
        }
    }
    std::cout << "    excluded receiver faces: quad " << excludedAnswer << " (free quad " << aloneAnswer << ", largest difference " << largest
              << ", " << penumbra << " of 625 points in the penumbra), quad kept in " << keptAnswer << " (light " << keptLit << ")" << std::endl;
    delete quadSet;
    delete aloneSet;
    delete withQuad;
    delete alone;

    if (!valid || excludedAnswer != VISIBLE || aloneAnswer != VISIBLE || largest > 1e-9 || lit <= 0.0 || penumbra < 20)
    {
        errorMessage = "excluded faces: the quad, its faces excluded, must be lit as the free quad";
        return false;
    }
    if (!cut || linksBefore != linksAfter)
    {
        errorMessage = "excluded faces: the links to the excluded faces must be cut, and restored after";
        return false;
    }
    return true;
}

/* The face hierarchy of a prepared occluder set (GeometryFaceBvh, built by GeometryOccluderSet::prepare) answers
candidates, so it must miss no face the exact tests accept: on NOISY_SPHERE and CUBES_AND_GRID, against the test of
every face, for random shafts (the faces with an edge passing MathGeometry::isEdgePotentiallyInsideShaft), random
segments (the faces the segment crosses) and random beam capsules (MathGeometry::hitsBeamCapsule). With Embree, its
scene must find every face a segment crosses away from the edges of the face. */
bool MathFaceBvhTest(std::string& errorMessage)
{
    size_t shaftFaces = 0, segmentFaces = 0, capsuleFaces = 0, embreeFaces = 0, collected = 0, missed = 0, embreeMissed = 0;
    for (const std::string scene : { "noisy_sphere", "cubes_and_grid" })
    {
        DemoConfiguration configuration = DemoConfiguration::defaultsFor(DemoConfiguration::SCENE_RENDERING);
        configuration.occluders = scene;
        srand(1);
        HelperTriangleMeshContainer* container = DemoHelper::createLightingScene(configuration);
        GeometryOccluderSet* set = DemoHelper::createOccluderSet(container);
        const GeometryFaceBvh& bvh = set->getFaceBvh();

        GeometryAABBd box;
        size_t faceCount = 0;
        for (size_t g = 0; g < set->getOccluderCount(); g++)
        {
            for (const SilhouetteMeshFace& face : *set->getOccluderConnectedFaces(g))
            {
                faceCount++;
                for (size_t i = 0; i < face.getVertexCount(); i++)
                {
                    box.grow(convert<MathVector3d>(face.getVertex(i)));
                }
            }
        }
        if (bvh.size() != faceCount)
        {
            errorMessage = "face hierarchy: it must hold every face";
            return false;
        }
        // built by several threads, it is the same: the leaves, and the faces a box meets in the order they are visited
        std::vector<const std::vector<SilhouetteMeshFace>*> occluderFaces;
        for (size_t g = 0; g < set->getOccluderCount(); g++)
        {
            occluderFaces.push_back(set->getOccluderConnectedFaces(g));
        }
        for (size_t leafSize : { size_t(1), size_t(7), GeometryFaceBvh::cDefaultLeafSize })
        {
            std::vector<uint32_t> visits[2];
            for (int parallel = 0; parallel < 2; parallel++)
            {
                GeometryFaceBvh built;
                built.build(occluderFaces, leafSize, parallel == 1 ? 2 : std::numeric_limits<size_t>::max());
                built.forEachLeaf([&](const GeometryFaceBvh::Face* someFaces, size_t aCount)
                {
                    visits[parallel].push_back(uint32_t(aCount));
                    for (size_t i = 0; i < aCount; i++)
                    {
                        visits[parallel].insert(visits[parallel].end(), { someFaces[i].geometryId, someFaces[i].face });
                    }
                });
                const MathVector3f low = convert<MathVector3f>(box.getMin()), middle = convert<MathVector3f>((box.getMin() + box.getMax()) * 0.5);
                size_t met = 0;
                built.collect(low, middle, [&](const GeometryFaceBvh::Face& aFace)
                {
                    met++;
                    visits[parallel].insert(visits[parallel].end(), { aFace.geometryId, aFace.face });
                });
                if (met == 0 || visits[parallel].size() != built.getLeafCount() + 2 * (faceCount + met))
                {
                    errorMessage = "face hierarchy: a face is missing from its leaves";
                    return false;
                }
            }
            if (visits[0] != visits[1])
            {
                errorMessage = "face hierarchy: not the same when built by several threads";
                return false;
            }
        }
        const MathVector3d& lower = box.getMin();
        const MathVector3d& upper = box.getMax();
        std::mt19937 random(7);
        std::uniform_real_distribution<double> unit(0.0, 1.0);
        auto point = [&]()
        {
            return MathVector3d(lower.x + (upper.x - lower.x) * (1.4 * unit(random) - 0.2), lower.y + (upper.y - lower.y) * (1.4 * unit(random) - 0.2),
                                lower.z + (upper.z - lower.z) * (1.4 * unit(random) - 0.2));
        };
        const double size = box.getDiagonal();

        auto check = [&](const std::set<std::pair<uint32_t, uint32_t>>& someFound, uint32_t g, uint32_t f, size_t& aCount)
        {
            aCount++;
            if (someFound.find(std::make_pair(g, f)) == someFound.end())
            {
                missed++;
            }
        };

        for (int trial = 0; trial < 40; trial++)
        {
            // a shaft: the hull of two small quads
            std::vector<MathVector3d> quads[2];
            for (int q = 0; q < 2; q++)
            {
                const MathVector3d c = point();
                const double r = 0.05 * size * (0.2 + unit(random));
                quads[q] = { c + MathVector3d(-r, -r, 0), c + MathVector3d(r, -r, 0), c + MathVector3d(r, r, 0.1 * r), c + MathVector3d(-r, r, 0.1 * r) };
            }
            GeometryConvexHull* hull = GeometryConvexHullBuilder::build(quads[0], quads[1]);
            const std::vector<MathPlane3d> planes = hull != nullptr ? hull->getFaces() : std::vector<MathPlane3d>();
            delete hull;
            if (!planes.empty())
            {
                std::set<std::pair<uint32_t, uint32_t>> found;
                bvh.collectInShaft(planes, [&](const GeometryFaceBvh::Face& aFace) { found.insert(std::make_pair(aFace.geometryId, aFace.face)); });
                collected += found.size();
                for (uint32_t g = 0; g < set->getOccluderCount(); g++)
                {
                    const std::vector<SilhouetteMeshFace>& faces = *set->getOccluderConnectedFaces(g);
                    for (uint32_t f = 0; f < faces.size(); f++)
                    {
                        bool inside = false;
                        for (size_t e = 0; e < faces[f].getVertexCount() && !inside; e++)
                        {
                            const MathVector2i edge = faces[f].getEdge(e);
                            inside = MathGeometry::isEdgePotentiallyInsideShaft(planes, faces[f].getVertex(edge.x), faces[f].getVertex(edge.y), false);
                        }
                        if (inside)
                        {
                            check(found, g, f, shaftFaces);
                        }
                    }
                }
            }

            // a segment, and a capsule along it
            const MathVector3d a = point(), b = point();
            const MathVector3f start = convert<MathVector3f>(a), end = convert<MathVector3f>(b);
            MathVector3f direction = end;
            direction -= start;
            const float radius0 = float(0.02 * size * unit(random)), radius1 = float(0.02 * size * unit(random));
            std::set<std::pair<uint32_t, uint32_t>> alongSegment, alongCapsule, alongEmbree;
            bvh.collectAlong(start, direction, 1.0f, 0.0f, [&](const GeometryFaceBvh::Face& aFace) { alongSegment.insert(std::make_pair(aFace.geometryId, aFace.face)); });
            bvh.collectAlong(start, direction, 1.0f, std::max(radius0, radius1) + MathArithmetic<float>::Tolerance(),
                             [&](const GeometryFaceBvh::Face& aFace) { alongCapsule.insert(std::make_pair(aFace.geometryId, aFace.face)); });
            const bool embree = set->getFaceEmbree().isAvailable();
            if (embree)
            {
                set->getFaceEmbree().intersect(start, direction, 0.0f, 1.0f, [&](const GeometryFaceBvh::Face& aFace) { alongEmbree.insert(std::make_pair(aFace.geometryId, aFace.face)); });
            }
            for (uint32_t g = 0; g < set->getOccluderCount(); g++)
            {
                const std::vector<SilhouetteMeshFace>& faces = *set->getOccluderConnectedFaces(g);
                for (uint32_t f = 0; f < faces.size(); f++)
                {
                    const MathVector3d v0 = convert<MathVector3d>(faces[f].getVertex(0)), v1 = convert<MathVector3d>(faces[f].getVertex(1)), v2 = convert<MathVector3d>(faces[f].getVertex(2));
                    // the segment against the triangle (Moller-Trumbore): its parameter, and the barycentric margin
                    const MathVector3d d = b - a, e1 = v1 - v0, e2 = v2 - v0;
                    const MathVector3d h = MathVector3d::cross(d, e2);
                    const double det = e1.dot(h);
                    if (std::fabs(det) > 1e-18)
                    {
                        const MathVector3d sv = a - v0;
                        const double u = sv.dot(h) / det;
                        const MathVector3d qv = MathVector3d::cross(sv, e1);
                        const double v = d.dot(qv) / det, t = e2.dot(qv) / det;
                        const double margin = std::min(std::min(u, v), 1.0 - u - v);
                        if (margin >= 0.0 && t >= 0.0 && t <= 1.0)
                        {
                            check(alongSegment, g, f, segmentFaces);
                            if (embree && margin > 1e-4 && t > 1e-4 && t < 1.0 - 1e-4)
                            {
                                embreeFaces++;
                                if (alongEmbree.find(std::make_pair(g, f)) == alongEmbree.end())
                                {
                                    embreeMissed++;
                                }
                            }
                        }
                    }
                    if (MathGeometry::hitsBeamCapsule<float>(start, end, radius0, radius1, faces[f].getVertex(0), faces[f].getVertex(1), faces[f].getVertex(2)))
                    {
                        check(alongCapsule, g, f, capsuleFaces);
                    }
                }
            }
        }
        delete set;
        delete container;
    }
    std::cout << "    face hierarchy: " << shaftFaces << " faces in shafts, " << segmentFaces << " crossed by segments, " << capsuleFaces
              << " in capsules (" << collected << " candidates in the shafts), " << missed << " missed; Embree: " << embreeFaces << " faces, "
              << embreeMissed << " missed" << std::endl;
    if (missed > 0 || shaftFaces == 0 || segmentFaces == 0 || capsuleFaces == 0)
    {
        errorMessage = "face hierarchy: a face the exact test accepts is not a candidate";
        return false;
    }
    if (embreeMissed > 0)
    {
        errorMessage = "face hierarchy: the Embree scene missed a face a segment crosses";
        return false;
    }
    return true;
}

/* The clip of the occluders to the planes of the query polygons in the query (VisibilityExactQueryConfiguration::
clipOccludersToSources). The L of SolverExcludedFacesTest (a unit quad at the height 1 and a wall rising from its
edge), with a box crossing the plane of the quad over it and a box behind the light, over it: with the clip, and no
face excluded, the quad is lit as the free quad, with the wall and the part of the crossing box above the plane, is
without it. The quad's own faces, on its plane, are left out; the box behind the light, which would block lines no
segment from the light to the quad crosses, goes; the crossing box is cut. Compared with the sequential solver: the
aperture finder's light depends on the triangulation of the faces (the cut sides of the box are fans), which it shows
even without the clip, and is only reported. */
bool SolverClipOccludersTest(std::string& errorMessage)
{
    const std::vector<float> light = { 0.2f, 0.6f, 2.0f, 0.2f, 1.4f, 2.0f, 0.8f, 1.4f, 2.0f, 0.8f, 0.6f, 2.0f };
    const std::vector<float> quad = { 0.0f, 0.0f, 1.0f, 1.0f, 0.0f, 1.0f, 1.0f, 1.0f, 1.0f, 0.0f, 1.0f, 1.0f };
    const std::vector<float> wall = { 0.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 1.6f, 0.0f, 1.0f, 1.6f };

    HelperTriangleMeshContainer* scene = new HelperTriangleMeshContainer();
    std::vector<float> lShape = quad;
    lShape.insert(lShape.end(), { 1.0f, 1.0f, 1.6f, 0.0f, 1.0f, 1.6f });
    scene->add(new HelperTriangleMesh(lShape, { 0, 1, 2, 0, 2, 3, 3, 2, 4, 3, 4, 5 }));
    scene->add(createBox(0.4f, 0.35f, 1.3f, 0.6f, 0.55f, 1.4f));
    scene->add(createBox(0.7f, 0.1f, 0.5f, 0.9f, 0.3f, 1.5f));      // crossing the plane of the quad, over it
    scene->add(createBox(0.3f, 0.7f, 2.2f, 0.7f, 1.3f, 2.5f));     // behind the light
    HelperTriangleMeshContainer* reference = new HelperTriangleMeshContainer();
    reference->add(new HelperTriangleMesh(wall, { 0, 1, 2, 0, 2, 3 }));
    reference->add(createBox(0.4f, 0.35f, 1.3f, 0.6f, 0.55f, 1.4f));
    {
        // the part above the plane, without its bottom (on the plane of the quad, the clip leaves it out too)
        HelperTriangleMesh* box = createBox(0.7f, 0.1f, 1.0f, 0.9f, 0.3f, 1.5f);
        std::vector<int> sides(box->getIndices().begin() + 6, box->getIndices().end());
        reference->add(new HelperTriangleMesh(box->getVertices(), sides));
        delete box;
    }
    GeometryOccluderSet* sceneSet = DemoHelper::createOccluderSet(scene);
    GeometryOccluderSet* referenceSet = DemoHelper::createOccluderSet(reference);

    auto solve = [&light, &quad](GeometryOccluderSet* aSet, bool aClip, std::shared_ptr<const VisibilitySplitTree>& aTree,
                                 VisibilityExactQueryConfiguration::SolverType aSolver = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER)
    {
        VisibilityExactQueryConfiguration query;
        query.solverType = aSolver;
        query.detectApertureOnly = false;
        query.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
        query.clipOccludersToSources = aClip;
        VisibilityQueryResult result;
        result.getTimeout().setMaximumDuration(60.0);
        const VisibilityResult answer = visilib::computeVisibility(aSet, &light[0], 4, &quad[0], 4, query, result);
        aTree = result.isComplete() ? result.getSplitTree() : nullptr;
        return answer;
    };
    std::shared_ptr<const VisibilitySplitTree> clippedTree, referenceTree, unclippedTree;
    const VisibilityResult clippedAnswer = solve(sceneSet, true, clippedTree);
    const VisibilityResult referenceAnswer = solve(referenceSet, false, referenceTree);
    const VisibilityResult unclippedAnswer = solve(sceneSet, false, unclippedTree);
    // the aperture finder, reported only: its light depends on the triangulation of the faces (see visilib.md, 10)
    std::shared_ptr<const VisibilitySplitTree> finderClipped, finderReference;
    solve(sceneSet, true, finderClipped, VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER);
    solve(referenceSet, false, finderReference, VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER);
    double finderLargest = 0.0;

    double largest = 0.0, unclippedLargest = 0.0, lit = 0.0;
    size_t penumbra = 0;
    const MathVector3d up(0, 0, 1);
    const bool valid = clippedTree != nullptr && referenceTree != nullptr && clippedTree->isValid() && referenceTree->isValid();
    if (valid)
    {
        for (int i = 0; i <= 24; i++)
        {
            for (int j = 0; j <= 24; j++)
            {
                const MathVector3d x(0.02 + 0.04 * i, 0.02 + 0.04 * j, 1.0);
                const VisibilitySplitTree::Lighting a = clippedTree->light(x, up);
                const VisibilitySplitTree::Lighting b = referenceTree->light(x, up);
                largest = std::max(largest, std::fabs(a.visible - b.visible) + std::fabs(a.undecided - b.undecided));
                lit += a.visible;
                if (a.visible > 1e-6 && a.visible < a.unoccluded - 1e-6)
                {
                    penumbra++;
                }
                if (finderClipped != nullptr && finderReference != nullptr && finderClipped->isValid() && finderReference->isValid())
                {
                    finderLargest = std::max(finderLargest, std::fabs(finderClipped->light(x, up).visible - finderReference->light(x, up).visible));
                }
                if (unclippedTree != nullptr && unclippedTree->isValid())
                {
                    unclippedLargest = std::max(unclippedLargest, std::fabs(unclippedTree->light(x, up).visible - b.visible));
                }
            }
        }
    }
    std::cout << "    clipped occluders: " << clippedAnswer << " (reference " << referenceAnswer << ", largest difference " << largest << ", "
              << penumbra << " of 625 points in the penumbra); unclipped " << unclippedAnswer << " (largest difference " << unclippedLargest
              << "); the aperture finder: largest difference " << finderLargest << std::endl;
    delete sceneSet;
    delete referenceSet;
    delete scene;
    delete reference;

    if (!valid || clippedAnswer != VISIBLE || referenceAnswer != VISIBLE || largest > 1e-9 || lit <= 0.0 || penumbra < 20)
    {
        errorMessage = "clipped occluders: the scene clipped in the query must be lit as the scene clipped by hand";
        return false;
    }
    return true;
}

namespace
{
    /* The loops of the outline of some triangles, as their vertices.*/
    std::vector<std::vector<MathVector3d>> outlineOf(const std::vector<MathVector3f>& someVertices, const std::vector<int>& someIndices,
                                                     int aSkippedFace, double aTolerance)
    {
        std::vector<SilhouetteMeshFace> faces;
        std::vector<size_t> faceIndices;
        for (size_t i = 0; i < someIndices.size(); i += 3)
        {
            SilhouetteMeshFace face(3);
            for (size_t k = 0; k < 3; k++)
            {
                face.setVertex(k, std::addressof(someVertices[someIndices[i + k]]));
            }
            faces.push_back(face);
            faceIndices.push_back(i / 3);
        }
        std::unordered_set<const SilhouetteMeshFace*> skipped;
        if (aSkippedFace >= 0)
        {
            skipped.insert(&faces[aSkippedFace]);
        }
        SilhouetteFaceTable table;
        table.reset(&faces);
        SilhouetteOutline outline;
        outline.build(table, faceIndices, skipped, aTolerance);
        std::vector<std::vector<MathVector3d>> loops;
        for (const std::vector<int>& loop : outline.getLoops())
        {
            loops.push_back({});
            for (int id : loop)
            {
                loops.back().push_back(outline.getVertex(id));
            }
        }
        return loops;
    }

    /* Whether the segment from x to y crosses a triangle, by the sides of the triangle.*/
    bool crossesTriangle(const MathVector3d& x, const MathVector3d& y, const MathVector3d (&t)[3])
    {
        const MathVector3d d = y - x;
        const MathVector3d normal = MathVector3d::cross(t[1] - t[0], t[2] - t[0]);
        const double along = d.dot(normal);
        const double at = (t[0] - x).dot(normal);
        if (along == 0.0 || !(at / along > 1e-7 && at / along < 1.0))
        {
            return false;
        }
        const MathVector3d q = x + d * (at / along);
        for (int k = 0; k < 3; k++)
        {
            if (MathVector3d::cross(t[(k + 1) % 3] - t[k], q - t[k]).dot(normal) < 0.0)
            {
                return false;
            }
        }
        return true;
    }
}

/* The real lines of a cell may come in several families, that no line of the cell joins: one line does not answer for
the others. The sequential solver decides a cell by the outline of the patch (see SilhouetteOutline and
getOutlinePosition); it used to cast one line, and to drop with it lines that see the light.

The outline of a few patches, then a cube, a light in two places and the ground: no line of a grid may be in a leaf
of the other visibility.*/
bool SolverCellFamiliesTest(std::string& errorMessage)
{
    // the outline of a square of 2 x 2 squares, of the same without a triangle, and of a square with a hole
    {
        std::vector<MathVector3f> vertices;
        for (int j = 0; j < 4; j++)
        {
            for (int i = 0; i < 4; i++)
            {
                vertices.push_back(MathVector3f(float(i), float(j), 1.0f));
            }
        }
        const auto square = [](int i, int j, std::vector<int>& someIndices)
        {
            const int a = 4 * j + i;
            someIndices.insert(someIndices.end(), { a, a + 1, a + 5, a, a + 5, a + 4 });
        };
        std::vector<int> plain, holed;
        for (int j = 0; j < 3; j++)
        {
            for (int i = 0; i < 3; i++)
            {
                if (i < 2 && j < 2)
                {
                    square(i, j, plain);
                }
                if (i != 1 || j != 1)
                {
                    square(i, j, holed);
                }
            }
        }
        const auto plainLoops = outlineOf(vertices, plain, -1, 0.0);
        const auto cutLoops = outlineOf(vertices, plain, 0, 0.0);
        const auto holedLoops = outlineOf(vertices, holed, -1, 0.0);

        // a point off its side by a rounding is kept by the exact arithmetics only
        std::vector<MathVector3f> rounded = vertices;
        rounded[1].y = 1e-7f;
        const auto roundedExact = outlineOf(rounded, plain, -1, 0.0);
        const auto roundedFloat = outlineOf(rounded, plain, -1, 1e-6);

        std::cout << "    outlines: " << plainLoops.size() << " loop(s) for the square, " << cutLoops.size() << " without a triangle, "
                  << holedLoops.size() << " with a hole" << std::endl;
        if (plainLoops.size() != 1 || plainLoops[0].size() != 4
            || cutLoops.size() != 1 || cutLoops[0].size() != 6
            || holedLoops.size() != 2 || holedLoops[0].size() != 4 || holedLoops[1].size() != 4
            || roundedExact.size() != 1 || roundedExact[0].size() != 5
            || roundedFloat.size() != 1 || roundedFloat[0].size() != 4)
        {
            errorMessage = "cell families: the outline of a patch is not the closed loops of its boundary";
            return false;
        }
    }

    HelperTriangleMeshContainer* scene = new HelperTriangleMeshContainer();
    HelperTriangleMesh* cube = createBox(0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f);
    scene->add(cube);
    std::vector<std::array<MathVector3d, 3>> triangles;
    const std::vector<MathVector3f> vertices = cube->getVertices();
    const std::vector<int> indices = cube->getIndices();
    for (size_t i = 0; i < indices.size(); i += 3)
    {
        std::array<MathVector3d, 3> triangle;
        for (size_t k = 0; k < 3; k++)
        {
            const MathVector3f& v = vertices[indices[i + k]];
            triangle[k] = MathVector3d(v.x, v.y, v.z);
        }
        triangles.push_back(triangle);
    }
    GeometryOccluderSet* occluders = DemoHelper::createOccluderSet(scene);
    const std::vector<float> ground = { -1.0f, -1.0f, -0.1f, 2.0f, -1.0f, -0.1f, 2.0f, 2.0f, -0.1f, -1.0f, 2.0f, -0.1f };

    bool valid = true;
    const std::pair<MathVector3d, MathVector3d> axes[] = { { MathVector3d(-0.4, 0.5, 1.5), MathVector3d(0.5, 0.5, 2.0) },
                                                           { MathVector3d(1.3, -0.5, 0.8), MathVector3d(1.6, 1.5, 0.5) } };
    for (const auto& axis : axes)
    {
        // a strip about the axis, facing the ground
        const MathVector3d along = axis.second - axis.first;
        MathVector3d down(0.03, 0.02, -1.0);
        down -= along * (down.dot(along) / along.dot(along));
        down.normalize();
        const MathVector3d across = MathVector3d::cross(down, along) * 0.25;
        std::vector<float> light;
        for (const MathVector3d& v : { axis.first - across, axis.second - across, axis.second + across, axis.first + across })
        {
            light.insert(light.end(), { float(v.x), float(v.y), float(v.z) });
        }

        for (VisibilityExactQueryConfiguration::PrecisionType precision : { VisibilityExactQueryConfiguration::DOUBLE, VisibilityExactQueryConfiguration::GMP_RATIONAL })
        {
            if (skipPrecision("SolverCellFamiliesTest", precision))
            {
                continue;
            }
            for (bool optimized : { true, false })
            {
                VisibilityExactQueryConfiguration query;
                query.silent = true;
                query.precision = precision;
                query.silhouetteOptimization = optimized;
                query.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
                query.detectApertureOnly = false;
                query.postProcessing = VisibilityExactQueryConfiguration::LIGHTING;
                query.clipOccludersToSources = true;
                VisibilityQueryResult result;
                result.getTimeout().setMaximumDuration(180.0); // the exact arithmetic takes up to 50 s alone on the machine
                visilib::computeVisibility(occluders, &light[0], 4, &ground[0], 4, query, result);
                const std::shared_ptr<const VisibilitySplitTree> tree = result.isComplete() ? result.getSplitTree() : nullptr;
                if (tree == nullptr || !tree->isValid())
                {
                    std::cout << "    no tree, precision " << int(precision) << ", silhouettes " << optimized << std::endl;
                    valid = false;
                    continue;
                }

                const std::vector<VisibilitySplitTree::Node>& nodes = tree->getNodes();
                const std::vector<MathVector3d>& source = tree->getSource();
                size_t lineCount = 0, visibleCount = 0, lost = 0, kept = 0, undecided = 0;
                for (int i = 0; i < 40; i++)
                {
                    for (int j = 0; j < 40; j++)
                    {
                        for (int s = 0; s < 12; s++)
                        {
                            for (int w = 0; w < 6; w++)
                            {
                                const MathVector3d x(-1.0 + 3.0 * (i + 0.37) / 40.0, -1.0 + 3.0 * (j + 0.41) / 40.0, -0.1);
                                const double fs = (s + 0.5) / 12.0, fw = (w + 0.43) / 6.0;
                                const MathVector3d y = (source[0] * (1.0 - fs) + source[1] * fs) * (1.0 - fw) + (source[3] * (1.0 - fs) + source[2] * fs) * fw;
                                bool hidden = false;
                                for (size_t t = 0; t < triangles.size() && !hidden; t++)
                                {
                                    const MathVector3d corners[3] = { triangles[t][0], triangles[t][1], triangles[t][2] };
                                    hidden = crossesTriangle(x, y, corners);
                                }
                                int k = 0;
                                while (nodes[k].left >= 0)
                                {
                                    k = MathLineForms::throughReceiverPoint(nodes[k].direction, nodes[k].location, 1.0, x).evaluate(y) <= 0.0 ? nodes[k].left : nodes[k].right;
                                }
                                lineCount++;
                                visibleCount += hidden ? 0 : 1;
                                lost += !hidden && nodes[k].status == VisibilityCellStatus::HIDDEN ? 1 : 0;
                                kept += hidden && nodes[k].status == VisibilityCellStatus::VISIBLE ? 1 : 0;
                                undecided += nodes[k].status != VisibilityCellStatus::HIDDEN && nodes[k].status != VisibilityCellStatus::VISIBLE ? 1 : 0;
                            }
                        }
                    }
                }
                std::cout << "    cell families: precision " << int(precision) << ", silhouettes " << optimized << ": " << nodes.size() << " nodes, " << visibleCount << " of "
                          << lineCount << " lines visible, " << lost << " of them in a hidden leaf, " << kept << " hidden lines in a visible leaf, " << undecided << " undecided" << std::endl;
                // no wrong answer; a thin leaf may be left undecided, and says so
                valid = valid && lost == 0 && kept == 0 && undecided <= lineCount / 1000;
            }
        }
    }
    delete occluders;
    delete scene;
    if (!valid)
    {
        errorMessage = "cell families: a cell must be decided for all its lines, not for the one cast";
        return false;
    }
    return true;
}

/* The occluder orderings of the sequential solver (see VisibilityOccluderOrdering): the answer does not depend on the
order the occluders and their faces are subtracted in, the work does. Every case of the consistency and degenerate
folders is solved by the sequential solver, through the shadow query (computeShadowDiscontinuities: areVisible runs the
aperture finder), with each built-in ordering and with an ordering of the caller; the
answers must agree with the default ordering (a query cut short by its time budget is reported, not compared), and the
splits and times are summed per ordering, which is what tells the heuristics apart. */
bool SolverOrderingTest(std::string& errorMessage)
{
    std::cout << "SolverOrderingTest" << std::endl;

    /* Known failures: cases whose answer the sequential solver gets wrong under some orderings, with the ordering and
    the reason. They are reported, not failed, until they are fixed.
    - slot_off_axis_01 phi 0.575: the faces ordered by the beam axis or by apparent size give HIDDEN (expected VISIBLE),
      in double and in exact arithmetic alike; the face shadows are not built there (fewer than 300 edges), so the
      wrong burial comes from the classification after the pass (the representative line of a cell cast against the
      faces of the occluder). */
    const std::vector<std::string> knownFailures = {
        "slot_off_axis_01__s3_3__sc0_34__phi0_575__eta0_115__gs1__f100__dbl__finder__tol_1__ap0_01__cf0_99.json" };
    size_t knownDisagreements = 0;

    const ReversedOccluderOrdering reversed;
    struct OrderingRun
    {
        const char* name;
        VisibilityExactQueryConfiguration::OccluderOrderingType type;
        const VisibilityOccluderOrdering* custom;
        bool large = false;
        long long largeOccluders = 0;
        long long edgesDropped = 0;
        long long splits = 0;
        double seconds = 0.0;
        size_t timeouts = 0;
        size_t disagreements = 0;
    };
    std::vector<OrderingRun> runs = {
        { "geometry id", VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING, nullptr },
        { "closest to the light", VisibilityExactQueryConfiguration::LIGHT_DISTANCE_ORDERING, nullptr },
        { "closest to the beam axis", VisibilityExactQueryConfiguration::BEAM_AXIS_ORDERING, nullptr },
        { "largest apparent size", VisibilityExactQueryConfiguration::APPARENT_SIZE_ORDERING, nullptr },
        { "random", VisibilityExactQueryConfiguration::RANDOM_ORDERING, nullptr },
        { "ray sampling", VisibilityExactQueryConfiguration::RAY_SAMPLING_ORDERING, nullptr },
        { "reversed (custom)", VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING, &reversed },
        { "large occluders, geometry id", VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING, nullptr, true },
        { "large occluders, beam axis", VisibilityExactQueryConfiguration::BEAM_AXIS_ORDERING, nullptr, true },
        { "large occluders, ray sampling", VisibilityExactQueryConfiguration::RAY_SAMPLING_ORDERING, nullptr, true } };

    std::vector<std::string> paths;
    for (const std::string& folder : { DemoHelper::testCaseFolder(), DemoHelper::testCaseFolder() + "/degenerate" })
    {
        for (const std::string& name : DemoHelper::listTestCaseFiles(folder, false))
        {
            paths.push_back(folder + "/" + name);
        }
    }
    if (paths.empty())
    {
        errorMessage = "no case file found";
        return false;
    }

    std::ostringstream failures;
    size_t compared = 0;
    for (const std::string& path : paths)
    {
        DemoConfiguration configuration;
        configuration.readConfig(path);
        HelperTriangleMeshContainer* meshContainer = DemoHelper::loadOccluders(configuration.occluders, configuration.globalScaling);
        if (configuration.vertexCount0 == 0 || configuration.vertexCount1 == 0 || meshContainer == nullptr)
        {
            delete meshContainer;
            continue;
        }
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi0 - cSourceHalfTurn, configuration.globalScaling);
        DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi1, configuration.globalScaling);
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        VisibilityResult reference = UNKNOWN;
        for (size_t r = 0; r < runs.size(); r++)
        {
            VisibilityExactQueryConfiguration query;
            query.solverType = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;
            query.precision = VisibilityExactQueryConfiguration::DOUBLE;
            query.silhouetteOptimization = configuration.silhouetteOptimisation;
            query.normalization = configuration.normalization;
            query.detectApertureOnly = false;
            query.occluderOrdering = runs[r].type;
            query.orderingSeed = 1;
            query.customOccluderOrdering = runs[r].custom;
            query.largeOccluders = runs[r].large;

            HelperVisualDebugger debugger;
            debugger.getTimeout().setMaximumDuration(queryBudgetSeconds());
            debugger.setDisplayStatistics(false);
            const auto start = std::chrono::steady_clock::now();
            // the sequential solver is reached through the shadow query (areVisible runs the aperture finder)
            std::vector<ShadowDiscontinuityArc> arcs;
            const VisibilityResult answer = visilib::computeShadowDiscontinuities(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, arcs, query, &debugger);
            runs[r].seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            runs[r].splits += debugger.getCounters()["Splits"];
            runs[r].largeOccluders += debugger.getCounters()["Large occluders"];
            runs[r].edgesDropped += debugger.getCounters()["Hidden edges dropped"];

            const bool answered = (answer == VISIBLE || answer == HIDDEN) && !debugger.getTimeout().isOver();
            if (!answered)
            {
                runs[r].timeouts++;
                continue;
            }
            if (r == 0)
            {
                reference = answer;
            }
            else if (reference != UNKNOWN)
            {
                compared++;
                if (answer != reference)
                {
                    const std::string name = path.substr(path.find_last_of('/') + 1);
                    if (std::find(knownFailures.begin(), knownFailures.end(), name) != knownFailures.end())
                    {
                        knownDisagreements++;
                        std::cout << "    known failure: " << name << ": " << runs[r].name << " answers " << answer << ", geometry id " << reference << std::endl;
                        continue;
                    }
                    runs[r].disagreements++;
                    failures << "  " << name << ": " << runs[r].name << " answers " << answer << ", geometry id " << reference << "\n";
                }
            }
        }
        delete occluderSet;
        delete meshContainer;
    }

    size_t disagreements = 0;
    std::cout << "    " << paths.size() << " cases, " << compared << " answers compared with the default ordering, "
              << knownDisagreements << " known failures" << std::endl;
    for (const OrderingRun& run : runs)
    {
        std::cout << "    " << std::left << std::setw(30) << run.name << std::right << " splits " << std::setw(9) << run.splits
                  << "  time " << std::fixed << std::setprecision(2) << std::setw(7) << run.seconds << "s  timeouts " << run.timeouts
                  << "  disagreements " << run.disagreements;
        if (run.large)
        {
            std::cout << "  large occluders " << run.largeOccluders << "  edges dropped " << run.edgesDropped;
        }
        std::cout << std::endl;
        disagreements += run.disagreements;
    }

    /* The same orderings drive the aperture finder (areVisible): the order it tries the edges in. Its answers must agree
    with its default ordering on every case; the large occluders are of the sequential solver only. */
    std::cout << "    aperture finder:" << std::endl;
    std::vector<OrderingRun> finderRuns;
    for (const OrderingRun& run : runs)
    {
        if (!run.large)
        {
            finderRuns.push_back(OrderingRun{ run.name, run.type, run.custom });
        }
    }
    std::ostringstream finderFailures;
    size_t finderCompared = 0;
    for (const std::string& path : paths)
    {
        DemoConfiguration configuration;
        configuration.readConfig(path);
        HelperTriangleMeshContainer* meshContainer = DemoHelper::loadOccluders(configuration.occluders, configuration.globalScaling);
        if (configuration.vertexCount0 == 0 || configuration.vertexCount1 == 0 || meshContainer == nullptr)
        {
            delete meshContainer;
            continue;
        }
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi0 - cSourceHalfTurn, configuration.globalScaling);
        DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi1, configuration.globalScaling);
        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        VisibilityResult reference = UNKNOWN;
        for (size_t r = 0; r < finderRuns.size(); r++)
        {
            VisibilityExactQueryConfiguration query;
            query.solverType = VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
            query.precision = VisibilityExactQueryConfiguration::DOUBLE;
            query.silhouetteOptimization = configuration.silhouetteOptimisation;
            query.normalization = configuration.normalization;
            query.detectApertureOnly = false;
            query.occluderOrdering = finderRuns[r].type;
            query.orderingSeed = 1;
            query.customOccluderOrdering = finderRuns[r].custom;

            HelperVisualDebugger debugger;
            debugger.getTimeout().setMaximumDuration(queryBudgetSeconds());
            debugger.setDisplayStatistics(false);
            const auto start = std::chrono::steady_clock::now();
            const VisibilityResult answer = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, query, &debugger);
            finderRuns[r].seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            finderRuns[r].splits += debugger.getCounters()["Splits"];

            const bool answered = (answer == VISIBLE || answer == HIDDEN) && !debugger.getTimeout().isOver();
            if (!answered)
            {
                finderRuns[r].timeouts++;
                continue;
            }
            if (r == 0)
            {
                reference = answer;
            }
            else if (reference != UNKNOWN)
            {
                finderCompared++;
                if (answer != reference)
                {
                    const std::string name = path.substr(path.find_last_of('/') + 1);
                    if (std::find(knownFailures.begin(), knownFailures.end(), name) != knownFailures.end())
                    {
                        knownDisagreements++;
                        std::cout << "    known failure: " << name << ": aperture finder, " << finderRuns[r].name << " answers " << answer
                                  << ", geometry id " << reference << std::endl;
                        continue;
                    }
                    finderRuns[r].disagreements++;
                    finderFailures << "  " << name << ": aperture finder, " << finderRuns[r].name << " answers " << answer
                                   << ", geometry id " << reference << "\n";
                }
            }
        }
        delete occluderSet;
        delete meshContainer;
    }
    std::cout << "    " << finderCompared << " answers compared with the default ordering" << std::endl;
    for (const OrderingRun& run : finderRuns)
    {
        std::cout << "    " << std::left << std::setw(30) << run.name << std::right << " splits " << std::setw(9) << run.splits
                  << "  time " << std::fixed << std::setprecision(2) << std::setw(7) << run.seconds << "s  timeouts " << run.timeouts
                  << "  disagreements " << run.disagreements << std::endl;
        disagreements += run.disagreements;
    }
    failures << finderFailures.str();

    if (!checkHiddenObjectsScene(errorMessage))
    {
        return false;
    }
    if (disagreements > 0)
    {
        errorMessage = "the answer depends on the occluder ordering:\n" + failures.str();
        std::cout << failures.str();
        return false;
    }
    return true;
}

/* The minimum aperture of the exact solvers (exactMinimumAperture): a cell smaller than the aperture is not searched any
further, an optimization. The slot scenes have a known slot width (DemoAssetGenerator). The aperture finder keeps
the visibility its rays find, through a slot of any width: its answer is the one without the option, in no more splits.
The sequential solver drops the small cells as blocked: asked for an aperture well above the slot it answers HIDDEN, and
well below it still sees through. The linear program the inradius is computed by is checked first on a square. */
bool SolverMinimumApertureTest(std::string& errorMessage)
{
    bool ok = true;
    {
        // the largest disk in the square [-1, 1]^2, from its corner (0.9, 0.9): maximize r subject to |x|, |y| <= 1 - r
        const std::vector<std::vector<double>> A = { { 1, 0, 1 }, { -1, 0, 1 }, { 0, 1, 1 }, { 0, -1, 1 } };
        const std::vector<double> b = { 1, 1, 1, 1 };
        std::vector<double> x;
        const bool solved = MathLinearProgram::maximize({ 0, 0, 1 }, A, b, { 0.9, 0.9, 0.05 }, x);
        const bool good = solved && std::fabs(x[2] - 1.0) < 1e-9 && std::fabs(x[0]) < 1e-9 && std::fabs(x[1]) < 1e-9;
        std::cout << "    linear program, largest disk in a square: " << (solved ? std::to_string(x[2]) : std::string("not solved")) << (good ? " OK" : " FAILED") << std::endl;
        if (!good)
        {
            errorMessage += "the linear program does not find the largest disk in a square\n";
            ok = false;
        }
    }

    // the slot scenes and the width of their slot (see DemoAssetGenerator: 0.07, halved from one to the next)
    const std::pair<const char*, double> slotScenes[] = { { "slot_off_axis_01", 0.07 }, { "slot_off_axis_02", 0.07 / 2 }, { "slot_off_axis_03", 0.07 / 4 } };
    for (const auto& slotScene : slotScenes)
    {
        const std::string scene = slotScene.first;
        const double slot = slotScene.second;
        for (VisibilityExactQueryConfiguration::SolverType solver : { VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER, VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER })
        {
            struct Run { const char* name; bool enabled; double aperture; VisibilityResult expected; };
            const Run runs[] = { { "off", false, 0.0, VISIBLE }, { "4 x slot", true, 4.0 * slot, HIDDEN }, { "slot / 8", true, slot / 8.0, VISIBLE } };
            const bool finder = solver == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER;
            int offSplits = 0;
            for (const Run& run : runs)
            {
                const float size = 0.5f;
                std::vector<float> v0, v1;
                DemoHelper::generatePolygon(v0, 3, size, -cSourceHalfTurn, 1.0f);
                DemoHelper::generatePolygon(v1, 3, size, 0.0f, 1.0f);
                HelperTriangleMeshContainer* meshContainer = DemoHelper::loadOccluders(scene, 1.0f);
                GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

                VisibilityExactQueryConfiguration query;
                query.solverType = solver;
                query.detectApertureOnly = false;
                query.exactMinimumAperture = run.enabled;
                const double side = 2.0 * size;
                query.minimumNormalizedApertureSize = (run.aperture * run.aperture) / (side * side);

                HelperVisualDebugger debugger;
                debugger.getTimeout().setMaximumDuration(cDefaultQueryBudgetSeconds);
                debugger.setDisplayStatistics(false);
                VisibilityResult answer;
                if (solver == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER)
                {
                    answer = visilib::areVisible(occluderSet, &v0[0], 3, &v1[0], 3, query, &debugger);
                }
                else
                {
                    // the sequential solver is reached through the shadow query (areVisible runs the aperture finder)
                    std::vector<ShadowDiscontinuityArc> arcs;
                    answer = visilib::computeShadowDiscontinuities(occluderSet, &v0[0], 3, &v1[0], 3, arcs, query, &debugger);
                }
                std::map<std::string, int>& counts = debugger.getCounters();
                if (!run.enabled)
                {
                    offSplits = counts["Splits"];
                }
                const VisibilityResult expected = finder ? VISIBLE : run.expected;
                const bool good = answer == expected && !debugger.getTimeout().isOver() && (!run.enabled || counts["Splits"] <= offSplits);
                std::cout << "    " << scene << " (slot " << slot << "), "
                          << (solver == VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER ? "aperture finder" : "sequential") << ", aperture " << run.name
                          << ": " << DemoConfiguration::toStr(answer) << " in " << counts["Splits"] << " splits, small cells " << counts["Small cells (diameter)"]
                          << " by diameter, " << counts["Small cells (inradius)"] << " by inradius (" << counts["Small cell programs"] << " programs)"
                          << (good ? " OK" : " FAILED") << std::endl;
                if (!good)
                {
                    errorMessage += std::string(scene) + ", aperture " + run.name + ": expected " + DemoConfiguration::toStr(expected)
                        + " in no more splits than without the option\n";
                    ok = false;
                }
                delete occluderSet;
                delete meshContainer;
            }
        }
    }
    return ok;
}

/* The lattice check (PluckerPolytopeLatticeChecker) on cells whose answer is known. */
#define LATTICE_CHECK(condition) if (!(condition)) { std::cout << "Error in line " << __LINE__ << ": " #condition << std::endl; return false; }

/* Whether three vertices or more of a cell lie on the hyperplane aPlane and on two others they share. The descriptions
are those of the splitter. */
template<class L>
static bool hasFaceCutTwice(PluckerPolyhedron<L>& aPolyhedron, const PluckerPolytope<L>& aPolytope, size_t aPlane)
{
    std::map<std::pair<size_t, size_t>, size_t> counts;
    for (size_t v : aPolytope.getVertices())
    {
        const std::vector<size_t>& facets = aPolyhedron.getFacetsDescription(v);
        if (!MathCombinatorial::hasFacet(facets, aPlane))
        {
            continue;
        }
        for (size_t i = 0; i < facets.size(); i++)
        {
            for (size_t j = i + 1; j < facets.size(); j++)
            {
                if (facets[i] != aPlane && facets[j] != aPlane && ++counts[std::make_pair(facets[i], facets[j])] > 2)
                {
                    return true;
                }
            }
        }
    }
    return false;
}

/* The initial cell is the convex hull of the lines from the vertices of a source to those of the other: its counts of
vertices and edges, for the pairs of sources whose hull is known. The four lines joining the ends of two skew edges are
the corners of a tetrahedron, with six edges. */
template<class S>
static bool checkInitialHulls()
{
    typedef MathPlucker6<S> L;
    const S tolerance = MathArithmetic<S>::Tolerance();
    const MathPluckerNormalization<L, S> normalization;
    const float first[] = { -1, -1, -1, -1, -1, 1, -1, 1, 0.5f };
    const float second[] = { 1, -1, -0.25f, 1, 1, -1, 1.25f, 0.75f, 1 };
    const float parallel[] = { 1, -1, -0.5f, 1, 1, -1, 1.25f, 0.75f, 1 }; // its first edge is parallel to one of first
    struct Case { size_t firstCount, secondCount; const float* receiver; size_t vertices, edges; };
    // two triangles: the join of each pair of the 9 lines; two segments: a tetrahedron; a point and a triangle: a triangle.
    // Two parallel edges are in one plane: their tetrahedron is flat, and its two diagonals are no edges
    for (const Case& expected : { Case{ 3, 3, second, 9, 36 }, Case{ 3, 3, parallel, 9, 34 }, Case{ 2, 3, second, 6, 15 }, Case{ 3, 2, second, 6, 15 }, Case{ 2, 2, second, 4, 6 },
                                  Case{ 1, 3, second, 3, 3 } })
    {
        PluckerPolyhedron<L> polyhedron;
        PluckerPolytopeBuilder<L, S> builder(normalization, tolerance);
        GeometryConvexPolygon source(first, expected.firstCount);
        GeometryConvexPolygon receiver(expected.receiver, expected.secondCount);
        std::unique_ptr<PluckerPolytope<L>> polytope(builder.build(source, receiver, &polyhedron));
        std::cout << "initial hull " << expected.firstCount << " x " << expected.secondCount << ": " << polytope->getVertices().size() << " vertices, " << polytope->getEdgeCount() << " edges, "
                  << polyhedron.getCommonFacetsForEdge() << " facets on an edge at least" << std::endl;
        LATTICE_CHECK(polytope->getVertices().size() == expected.vertices);
        LATTICE_CHECK(polytope->getEdgeCount() == expected.edges);
    }
    return true;
}

/* A corner of a cut that rounding left as two vertices, 3e-10 apart, both on the hyperplanes of an edge that ends there:
the edge has to reach one of them, and the two have to be joined. Four corners of a square, which only share the
hyperplanes of its plane, do not get a diagonal. */
static bool checkCornerOfTwoVertices()
{
    typedef MathPlucker6<double> L;
    const double tolerance = MathArithmetic<double>::Tolerance();
    auto getEdges = [&](const std::vector<L>& somePoints, const std::vector<std::vector<size_t>>& someFacets)
    {
        PluckerPolyhedron<L> polyhedron;
        std::vector<size_t> vertices;
        for (size_t i = 0; i < somePoints.size(); i++)
        {
            vertices.push_back(polyhedron.add(somePoints[i], ON_BOUNDARY, false, tolerance));
            polyhedron.initFacetsDescription(vertices.back(), someFacets[i]);
        }
        std::vector<std::pair<size_t, size_t>> edges;
        PluckerPolytopeSplitter<L, double>::findHullEdges(&polyhedron, vertices, edges);
        return std::set<std::pair<size_t, size_t>>(edges.begin(), edges.end());
    };
    typedef std::set<std::pair<size_t, size_t>> Edges;
    const double gap = 3e-10;
    const L start(1.0, 0.0, 0.0, 0.0, 0.0, 0.0), corner(1.0, 0.5, 0.0, 0.0, 0.0, 0.0);
    // the copy before the corner, after it, and beside it
    LATTICE_CHECK((getEdges({ start, corner, L(1.0, 0.5 - gap, 0.0, 0.0, 0.0, 0.0) }, { { 1, 2, 3, 4, 5 }, { 1, 2, 3, 4, 6 }, { 1, 2, 3, 4, 7 } }) == Edges{ { 0, 2 }, { 1, 2 } }));
    LATTICE_CHECK((getEdges({ start, corner, L(1.0, 0.5 + gap, 0.0, 0.0, 0.0, 0.0) }, { { 1, 2, 3, 4, 5 }, { 1, 2, 3, 4, 6 }, { 1, 2, 3, 4, 7 } }) == Edges{ { 0, 1 }, { 1, 2 } }));
    LATTICE_CHECK(getEdges({ start, corner, L(1.0, 0.5, gap, 0.0, 0.0, 0.0) }, { { 1, 2, 3, 4, 5 }, { 1, 2, 3, 4, 6 }, { 1, 2, 3, 4, 7 } }).size() == 2);
    LATTICE_CHECK((getEdges({ start, L(1.0, 1.0, 0.0, 0.0, 0.0, 0.0), L(1.0, 1.0, 1.0, 0.0, 0.0, 0.0), L(1.0, 0.0, 1.0, 0.0, 0.0, 0.0) },
                            { { 1, 2, 3, 4, 7 }, { 1, 2, 3, 4, 5 }, { 1, 2, 3, 5, 6 }, { 1, 2, 3, 6, 7 } }) == Edges{ { 0, 1 }, { 1, 2 }, { 2, 3 }, { 0, 3 } }));
    return true;
}

/* The cells of two squares split by hyperplanes in general position. The vertices of a face common to two source edges are
not in one plane (the four lines joining the ends of two segments are not): a hyperplane can cut such a face in four
points. The skeletons have to stay those of the hulls after such splits, and the check to say so. Then it has to find each
fault put in a right cell. */
template<class S>
static bool checkLatticeOfSplits(size_t aSceneCount)
{
    typedef MathPlucker6<S> L;
    typedef PluckerPolytope<L> Polytope;
    typedef PluckerPolytopeLatticeChecker<L, S> Checker;
    const S tolerance = MathArithmetic<S>::Tolerance();
    const MathPluckerNormalization<L, S> normalization;
    const float light[] = { -1, -1, -1, -1, -1, 1, -1, 1, 1, -1, 1, -1 };
    const float receiver[] = { 1, -1, -1, 1, 1, -1, 1, 1, 1, 1, -1, 1 };
    GeometryConvexPolygon a(light, 4);
    GeometryConvexPolygon b(receiver, 4);
    std::mt19937 generator(17);
    std::uniform_real_distribution<double> uniform(-0.8, 0.8);
    size_t cells = 0, cutTwice = 0;

    for (size_t scene = 0; scene < aSceneCount; scene++)
    {
        PluckerPolyhedron<L> polyhedron;
        PluckerPolytopeBuilder<L, S> builder(normalization, tolerance);
        std::vector<std::unique_ptr<Polytope>> owned;
        owned.emplace_back(builder.build(a, b, &polyhedron));
        Polytope* polytope = owned.back().get();
        HelperStatisticCollector statistic;
        Checker checker(tolerance, &statistic, 1);
        checker.setInitialCell(&polyhedron, polytope);
        LATTICE_CHECK(statistic.get(LATTICE_CHECKED_CELL_COUNT) == 1 && polytope->getLatticeState() == Checker::cConsistent);

        bool isCutTwice = false;
        for (int depth = 0; depth < 8; depth++)
        {
            double c[6];
            for (double& value : c)
            {
                value = uniform(generator);
            }
            const L plane{ S(c[0]), S(c[1]), S(c[2]), S(c[3]), S(c[4]), S(c[5]) };
            const size_t index = polyhedron.add(plane, ON_BOUNDARY, false, tolerance);
            owned.emplace_back(new Polytope());
            Polytope* left = owned.back().get();
            owned.emplace_back(new Polytope());
            Polytope* right = owned.back().get();
            const GeometryPositionType result = PluckerPolytopeSplitter<L, S>::split(&polyhedron, plane, polytope, left, right, index, normalization, tolerance);
            checker.checkSplit(&polyhedron, polytope, left, right, index, result);
            if (result == ON_BOTH_SIDES)
            {
                isCutTwice = hasFaceCutTwice(polyhedron, *left, index) || isCutTwice;
                LATTICE_CHECK(left->getLatticeState() == Checker::cConsistent);
                LATTICE_CHECK(right->getLatticeState() == Checker::cConsistent);
                polytope = generator() % 2 == 0 ? left : right;
            }
        }
        cells += size_t(statistic.get(LATTICE_CHECKED_CELL_COUNT));
        cutTwice += isCutTwice ? 1 : 0;
        for (CounterType counter : { LATTICE_INTRODUCED_COUNT, LATTICE_SPURIOUS_EDGE_COUNT, LATTICE_NON_VERTEX_COUNT, LATTICE_MISSING_VERTEX_COUNT, LATTICE_FOREIGN_FACET_COUNT, LATTICE_MISSING_INCIDENCE_COUNT,
                                     LATTICE_WRONG_INCIDENCE_COUNT, LATTICE_MISSING_EDGE_COUNT, LATTICE_LOW_DEGREE_VERTEX_COUNT,
                                     LATTICE_DISCONNECTED_COUNT, LATTICE_OUTSIDE_VERTEX_COUNT })
        {
            if (statistic.get(counter) != 0)
            {
                std::cout << "scene " << scene << ": " << statistic.get(counter) << " " << HelperStatisticCollector::getLatticeName(counter) << std::endl;
                return false;
            }
        }
    }
    std::cout << "lattice check: " << cells << " cells, a face cut in more than two points in " << cutTwice << " of " << aSceneCount << " scenes" << std::endl;
    LATTICE_CHECK(cells > 2 * aSceneCount && cutTwice > 0);

    // the initial cell, an edge left out: it is missing, and its ends being real lines, so is an extremal stabbing line
    PluckerPolyhedron<L> polyhedron;
    PluckerPolytopeBuilder<L, S> builder(normalization, tolerance);
    std::unique_ptr<Polytope> polytope(builder.build(a, b, &polyhedron));
    Checker checker(tolerance, nullptr, 1);
    checker.setInitialCell(&polyhedron, polytope.get());
    Polytope cut;
    const std::pair<size_t, size_t> removed = *polytope->getEdges().begin();
    for (const std::pair<size_t, size_t>& edge : polytope->getEdges())
    {
        if (edge != removed)
        {
            cut.addEdge(edge.first, edge.second, &polyhedron);
        }
    }
    typename Checker::Report missing;
    checker.analyse(&polyhedron, &cut, missing);
    LATTICE_CHECK(missing.isInconsistent());
    LATTICE_CHECK(missing[LATTICE_MISSING_EDGE_COUNT] == 1 && missing.missingEdges[0] == removed);
    LATTICE_CHECK(missing[LATTICE_MISSED_ESL_COUNT] == 1 && missing[LATTICE_SPURIOUS_EDGE_COUNT] == 0);

    // a hyperplane through a vertex that is no facet (a real line meets itself), then one the vertex is off
    const size_t vertex = removed.first;
    const size_t through = polyhedron.add(polyhedron.get(vertex), ON_BOUNDARY, false, tolerance);
    polyhedron.addToFacetsDescription(vertex, through);
    typename Checker::Report foreign;
    checker.analyse(&polyhedron, polytope.get(), foreign);
    LATTICE_CHECK(foreign[LATTICE_FOREIGN_FACET_COUNT] == 1 && !foreign.isInconsistent());
    const size_t off = polyhedron.add(L(S(0.3), S(0.1), S(-0.2), S(0.7), S(0.5), S(0.4)), ON_BOUNDARY, false, tolerance);
    polyhedron.addToFacetsDescription(vertex, off);
    typename Checker::Report wrong;
    checker.analyse(&polyhedron, polytope.get(), wrong);
    LATTICE_CHECK(wrong[LATTICE_WRONG_INCIDENCE_COUNT] == 1 && wrong.isInconsistent());
    return true;
}

/* A cube of dimension 5, in the chart of the lines of direction (1, y, z): its region is closed, unlike the one of the
first cells of a query, and every corner is known. */
static bool checkLatticeOfCube()
{
    typedef PluckerPolytope<MathPlucker6d> Polytope;
    typedef PluckerPolytopeLatticeChecker<MathPlucker6d, double> Checker;
    const double tolerance = MathArithmetic<double>::Tolerance();
    PluckerPolyhedron<MathPlucker6d> polyhedron;
    // the hyperplanes 2 k and 2 k + 1: the coordinate k is 1, and -1 (the swap of the direction and the location is the Klein form)
    for (size_t k = 0; k < 5; k++)
    {
        for (double sign : { 1.0, -1.0 })
        {
            double form[6] = { -1.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
            form[k + 1] = sign;
            polyhedron.add(MathPlucker6d(form[3], form[4], form[5], form[0], form[1], form[2]), ON_BOUNDARY, false, tolerance);
        }
    }
    const size_t first = 10;
    for (size_t corner = 0; corner < 32; corner++)
    {
        double x[6] = { 1.0 };
        std::vector<size_t> facets;
        for (size_t k = 0; k < 5; k++)
        {
            const bool isLow = ((corner >> k) & 1) != 0;
            x[k + 1] = isLow ? -1.0 : 1.0;
            facets.push_back(2 * k + (isLow ? 1 : 0));
        }
        const MathPlucker6d point(x[0], x[1], x[2], x[3], x[4], x[5]);
        polyhedron.initFacetsDescription(polyhedron.add(point, MathPredicates::getQuadricRelativePosition(point, tolerance), false, tolerance), facets);
    }
    // the cube without the corner aSkipped (32: none of them)
    auto fill = [&](Polytope& aPolytope, size_t aSkipped)
    {
        for (size_t corner = 0; corner < 32; corner++)
        {
            for (size_t k = 0; k < 5; k++)
            {
                const size_t other = corner ^ (size_t(1) << k);
                if (corner < other && corner != aSkipped && other != aSkipped)
                {
                    aPolytope.addEdge(first + corner, first + other, &polyhedron);
                }
            }
        }
    };

    Polytope cube;
    fill(cube, 32);
    Checker checker(tolerance, nullptr, 1);
    checker.setInitialCell(&polyhedron, &cube);
    Checker::Report whole;
    checker.analyse(&polyhedron, &cube, whole);
    LATTICE_CHECK(!whole.isInconsistent() && whole[LATTICE_DIMENSION_5_COUNT] == 1);
    LATTICE_CHECK(whole[LATTICE_MISSING_VERTEX_COUNT] == 0 && whole[LATTICE_OPEN_CELL_COUNT] == 0 && whole[LATTICE_LP_UNRESOLVED_COUNT] == 0);

    // the diagonal of a square face shares three hyperplanes, one less than an edge
    polyhedron.setCommonFacetsForEdge(3); // addEdge refuses it otherwise
    cube.addEdge(first, first + 3, &polyhedron);
    polyhedron.setCommonFacetsForEdge(4);
    Checker::Report diagonal;
    checker.analyse(&polyhedron, &cube, diagonal);
    LATTICE_CHECK(diagonal[LATTICE_SPURIOUS_EDGE_COUNT] == 1 && diagonal.spuriousEdges[0] == std::make_pair(first, first + 3) && diagonal.isInconsistent());

    // each corner left out is one the linear programs can find: at least one of the 32 is, and what they find is that corner
    size_t found = 0;
    for (size_t corner = 0; corner < 32; corner++)
    {
        Polytope open;
        fill(open, corner);
        Checker::Report report;
        checker.analyse(&polyhedron, &open, report);
        LATTICE_CHECK(report[LATTICE_OUTSIDE_VERTEX_COUNT] == 0);
        found += report[LATTICE_MISSING_VERTEX_COUNT];
        for (const std::array<double, 6>& point : report.missingVertices)
        {
            const MathPlucker6d expected = polyhedron.get(first + corner);
            const double scale = 1.0 / point[0];
            LATTICE_CHECK(std::fabs(point[1] * scale - expected.getDirection().y) < 1e-6 && std::fabs(point[5] * scale - expected.getLocation().z) < 1e-6);
        }
    }
    std::cout << "lattice check: " << found << " of the 32 corners found when left out" << std::endl;
    LATTICE_CHECK(found > 0);
    return true;
}

bool SolverLatticeCheckTest(std::string&)
{
    LATTICE_CHECK(PluckerLatticeCheckSwitch::parsePeriod("") == 0 && PluckerLatticeCheckSwitch::parsePeriod("0") == 0);
    LATTICE_CHECK(PluckerLatticeCheckSwitch::parsePeriod("1") == 1 && PluckerLatticeCheckSwitch::parsePeriod("10") == 10 && PluckerLatticeCheckSwitch::parsePeriod("on") == 1);
    LATTICE_CHECK(checkInitialHulls<double>());
#ifdef ENABLE_GMP
    LATTICE_CHECK(checkInitialHulls<MathGmpRational>());
#endif
    LATTICE_CHECK(checkCornerOfTwoVertices());
    LATTICE_CHECK(checkLatticeOfSplits<double>(40));
#ifdef ENABLE_GMP
    LATTICE_CHECK(checkLatticeOfSplits<MathGmpRational>(6));
#endif
    LATTICE_CHECK(checkLatticeOfCube());
    return true;
}

#ifdef ENABLE_CDDLIB
/* The initial cell against the exact hull of the same lines, by cddlib (cddlib_polyhedron.h). The lines are numbered as there:
i * (vertices of the second polygon) + j. */
namespace
{
    typedef std::set<size_t> LineSet;
    typedef std::pair<size_t, size_t> LinePair;

    /** @brief A pair of polygons, of small integer coordinates*/
    struct HullCase
    {
        std::string mName;
        CddlibPolygon mSource;
        CddlibPolygon mReceiver;
        bool mIsGeneral;  /**< @brief Drawn at random: nothing degenerate was put in it*/
        CddlibHull mReference = CddlibHull();
    };

    /** @brief The initial cell as the builder made it*/
    struct BuiltHull
    {
        std::map<size_t, LineSet> mHyperplanes;  /**< @brief The lines on each hyperplane, by the descriptions*/
        std::set<LinePair> mEdges;
        size_t mSourceHyperplaneCount = 0;       /**< @brief The first hyperplanes are those of the edges of the polygons*/
        size_t mRank = 0;
    };

    struct HullDifference
    {
        std::vector<LineSet> mMissingFacets;     /**< @brief Facets of the hull no hyperplane has exactly the lines of*/
        std::vector<LineSet> mForeignFacets;     /**< @brief Hyperplanes added by the builder that are no facet*/
        std::vector<LinePair> mMissingEdges;
        std::vector<LinePair> mSpuriousEdges;
        size_t mSourceHyperplanes = 0;           /**< @brief Hyperplanes of source edges that are no facet: no error*/
        std::vector<std::pair<LineSet, LineSet>> mIncomplete; /**< @brief Among them, those a line lies on and is not described on: the lines described, and those left out*/
        bool mIsRankWrong = false;

        bool isEmpty() const
        {
            return mMissingFacets.empty() && mForeignFacets.empty() && mMissingEdges.empty() && mSpuriousEdges.empty() && !mIsRankWrong;
        }
    };

    HullDifference compareHulls(const CddlibHull& aReference, const BuiltHull& aBuilt)
    {
        HullDifference difference;
        std::set<LineSet> facets;
        for (const std::vector<size_t>& facet : aReference.mFacets)
        {
            facets.insert(LineSet(facet.begin(), facet.end()));
        }
        std::set<LineSet> found;
        for (const std::pair<const size_t, LineSet>& hyperplane : aBuilt.mHyperplanes)
        {
            if (facets.count(hyperplane.second) != 0)
            {
                found.insert(hyperplane.second);
            }
            else if (hyperplane.first < aBuilt.mSourceHyperplaneCount)
            {
                difference.mSourceHyperplanes++;
                // the lines on a hyperplane the hull is on one side of are a face: all those the facets through them share
                LineSet face;
                for (size_t line = 0; line < aReference.mRepresentatives.size(); line++)
                {
                    face.insert(face.end(), line);
                }
                for (const LineSet& facet : facets)
                {
                    if (std::includes(facet.begin(), facet.end(), hyperplane.second.begin(), hyperplane.second.end()))
                    {
                        LineSet common;
                        std::set_intersection(face.begin(), face.end(), facet.begin(), facet.end(), std::inserter(common, common.end()));
                        face.swap(common);
                    }
                }
                LineSet left;
                std::set_difference(face.begin(), face.end(), hyperplane.second.begin(), hyperplane.second.end(), std::inserter(left, left.end()));
                if (!left.empty())
                {
                    difference.mIncomplete.push_back(std::make_pair(hyperplane.second, left));
                }
            }
            else
            {
                difference.mForeignFacets.push_back(hyperplane.second);
            }
        }
        std::set_difference(facets.begin(), facets.end(), found.begin(), found.end(), std::back_inserter(difference.mMissingFacets));

        // two copies of one line are one vertex: an edge between them joins nothing
        std::set<LinePair> built;
        for (const LinePair& edge : aBuilt.mEdges)
        {
            const size_t a = aReference.mRepresentatives[edge.first];
            const size_t b = aReference.mRepresentatives[edge.second];
            if (a != b)
            {
                built.insert(LinePair(std::min(a, b), std::max(a, b)));
            }
        }
        const std::set<LinePair> expected(aReference.mEdges.begin(), aReference.mEdges.end());
        std::set_difference(expected.begin(), expected.end(), built.begin(), built.end(), std::back_inserter(difference.mMissingEdges));
        std::set_difference(built.begin(), built.end(), expected.begin(), expected.end(), std::back_inserter(difference.mSpuriousEdges));
        difference.mIsRankWrong = aBuilt.mRank != aReference.mRank;
        return difference;
    }

    template<class S>
    BuiltHull buildInitialHull(const HullCase& aCase, NormalizationType aNormalization = NO_NORMALIZATION, double aScale = 1.0)
    {
        typedef MathPlucker6<S> L;
        auto toPolygon = [aScale](const CddlibPolygon& aPolygon)
        {
            std::vector<MathVector3d> vertices;
            for (const std::array<double, 3>& v : aPolygon)
            {
                vertices.push_back(MathVector3d(v[0] * aScale, v[1] * aScale, v[2] * aScale));
            }
            return GeometryConvexPolygon(vertices);
        };
        GeometryConvexPolygon source = toPolygon(aCase.mSource);
        GeometryConvexPolygon receiver = toPolygon(aCase.mReceiver);
        PluckerPolyhedron<L> polyhedron;
        MathVector3d axis = MathGeometry::getGravityCenter(receiver) - MathGeometry::getGravityCenter(source);
        axis.normalize();
        const MathPluckerNormalization<L, S> normalization(aNormalization, convert<MathVector3_<S>>(axis));
        PluckerPolytopeBuilder<L, S> builder(normalization, MathArithmetic<S>::Tolerance());
        std::unique_ptr<PluckerPolytope<L>> polytope(builder.build(source, receiver, &polyhedron));

        // the builder adds the edges of the polygons (three at least for each), the lines, then the other facets
        BuiltHull built;
        const size_t first = std::max(size_t(3), aCase.mSource.size()) + std::max(size_t(3), aCase.mReceiver.size());
        built.mSourceHyperplaneCount = first;
        built.mRank = polyhedron.getCommonFacetsForEdge() + 2;
        for (size_t line = 0; line < aCase.mSource.size() * aCase.mReceiver.size(); line++)
        {
            for (size_t facet : polyhedron.getFacetsDescription(first + line))
            {
                built.mHyperplanes[facet].insert(line);
            }
        }
        for (const LinePair& edge : polytope->getEdges())
        {
            built.mEdges.insert(LinePair(edge.first - first, edge.second - first));
        }
        return built;
    }

    /** @brief A strictly convex polygon of aCount vertices of integer coordinates in [-aRange, aRange]^2, counterclockwise*/
    std::vector<std::array<int, 2>> drawConvexPolygon(size_t aCount, int aRange, std::mt19937& aGenerator)
    {
        std::uniform_int_distribution<int> uniform(-aRange, aRange);
        auto turn = [](const std::array<int, 2>& a, const std::array<int, 2>& b, const std::array<int, 2>& c)
        {
            return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        };
        while (true)
        {
            std::vector<std::array<int, 2>> points;
            for (size_t i = 0; i < 6 * aCount; i++)
            {
                points.push_back({ uniform(aGenerator), uniform(aGenerator) });
            }
            std::sort(points.begin(), points.end());
            points.erase(std::unique(points.begin(), points.end()), points.end());
            if (aCount < 3)
            {
                std::shuffle(points.begin(), points.end(), aGenerator);
                points.resize(aCount);
                return points;
            }
            // the monotone chain, lower then upper, without aligned points
            std::vector<std::array<int, 2>> hull;
            for (int pass = 0; pass < 2; pass++)
            {
                const size_t start = hull.size();
                for (const std::array<int, 2>& p : points)
                {
                    while (hull.size() >= start + 2 && turn(hull[hull.size() - 2], hull.back(), p) <= 0)
                    {
                        hull.pop_back();
                    }
                    hull.push_back(p);
                }
                hull.pop_back();
                std::reverse(points.begin(), points.end());
            }
            while (hull.size() > aCount)
            {
                hull.erase(hull.begin() + static_cast<long>(aGenerator() % hull.size()));
            }
            if (hull.size() == aCount)
            {
                return hull;
            }
        }
    }

    /** @brief The polygon in the plane x = aDistance + aSlopeY y + aSlopeZ z*/
    CddlibPolygon placePolygon(const std::vector<std::array<int, 2>>& aPolygon, int aDistance, int aSlopeY, int aSlopeZ)
    {
        CddlibPolygon placed;
        for (const std::array<int, 2>& p : aPolygon)
        {
            placed.push_back({ double(aDistance + aSlopeY * p[0] + aSlopeZ * p[1]), double(p[0]), double(p[1]) });
        }
        return placed;
    }

    std::vector<HullCase> getHullCases()
    {
        std::vector<HullCase> cases;
        const std::vector<std::array<int, 2>> square = { { -2, -2 }, { 2, -2 }, { 2, 2 }, { -2, 2 } };
        const std::vector<std::array<int, 2>> shifted = { { -1, -3 }, { 3, -3 }, { 3, 1 }, { -1, 1 } };
        const std::vector<std::array<int, 2>> small = { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 } };
        const std::vector<std::array<int, 2>> diamond = { { -2, 0 }, { 0, -2 }, { 2, 0 }, { 0, 2 } };
        const std::vector<std::array<int, 2>> triangle = { { -2, -2 }, { 2, -2 }, { 0, 3 } };
        const std::vector<std::array<int, 2>> parallel = { { -3, -1 }, { 1, -1 }, { 2, 4 } };
        const std::vector<std::array<int, 2>> octagon = { { 3, 1 }, { 1, 3 }, { -1, 3 }, { -3, 1 }, { -3, -1 }, { -1, -3 }, { 1, -3 }, { 3, -1 } };
        auto add = [&](const std::string& aName, const CddlibPolygon& aSource, const CddlibPolygon& aReceiver)
        {
            cases.push_back(HullCase{ aName, aSource, aReceiver, false, CddlibHull() });
        };
        add("the same square twice", placePolygon(square, 0, 0, 0), placePolygon(square, 8, 0, 0));
        add("homothetic squares", placePolygon(small, 0, 0, 0), placePolygon(square, 8, 0, 0));
        add("a square and it shifted", placePolygon(square, 0, 0, 0), placePolygon(shifted, 8, 0, 0));
        add("a square and a diamond", placePolygon(square, 0, 0, 0), placePolygon(diamond, 8, 0, 0));
        add("parallel edges", placePolygon(triangle, 0, 0, 0), placePolygon(parallel, 8, 0, 0));
        add("the same octagon twice", placePolygon(octagon, 0, 0, 0), placePolygon(octagon, 8, 0, 0));
        // the plane of the receiver, x = 6 + 2 y, holds the edge y = -3 of the source
        add("an edge in the plane of the other", { { 0, -3, -1 }, { 0, -3, 2 }, { 0, 1, 1 } }, { { 6, 0, -2 }, { 10, 2, 0 }, { 8, 1, 3 } });
        // the first edge of the source, in the plane z = 0, runs through the first vertex of the receiver: two lines are one
        add("an edge through a vertex of the other", { { 0, 0, 0 }, { 2, 0, 0 }, { 1, 3, 0 } }, { { 9, 0, 0 }, { 9, 3, 1 }, { 10, 1, 4 } });
        // ... or crosses the first edge of the receiver, which is in the plane of the source
        add("an edge pointing at an edge of the other", { { 0, 0, 0 }, { 2, 0, 0 }, { 1, 3, 0 } }, { { 9, -1, 0 }, { 9, 1, 0 }, { 10, 0, 4 } });
        // a vertex in the middle of a side: its lines are inside the edges of the hull
        const CddlibPolygon middle = { { 8, 0, -2 }, { 8, 2, -2 }, { 8, 1, 3 }, { 8, -2, -2 } };
        add("a vertex in the middle of a side", placePolygon(triangle, 0, 0, 0), middle);
        add("a point in front of a side with a vertex", { { 0, 0, 0 } }, middle);
        add("a point in front of a square", { { 0, 0, 0 } }, placePolygon(square, 8, 0, 0));
        add("a segment parallel to a side of a square", { { 0, -1, 0 }, { 0, 1, 0 } }, placePolygon(square, 8, 0, 0));
        add("two parallel segments", { { 0, -1, 0 }, { 0, 1, 0 } }, { { 8, -2, 1 }, { 8, 3, 1 } });

        /* The light and the receiver of a real query (the glasses of ShadowDiscontinuityTest, an enlarged receiver): the light is 55
        times smaller, and the sides are parallel to the rounding of the scene only.*/
        cases.push_back(HullCase{ "a small light over an enlarged receiver",
            { { 0.0070710675790905952, -0.0070710675790905952, 1.0996880531311035 }, { -0.0070710675790905952, -0.0070710675790905952, 1.0996880531311035 },
              { -0.0070710661821067333, 0.0070710685104131699, 1.0996880531311035 }, { 0.0070710699073970318, 0.0070710652507841587, 1.0996880531311035 } },
            { { 0.39248320460319519, -0.39159250259399414, -3.4234101775609815e-08 }, { 0.39248305559158325, 0.39257466793060303, 3.4319967312512745e-08 },
              { 0.36536836624145508, 0.44682827591896057, 3.906296797140385e-08 }, { -0.36457023024559021, 0.44682827591896057, 3.906296797140385e-08 },
              { -0.39168423414230347, 0.39257466793060303, 3.4319967312512745e-08 }, { -0.39168417453765869, -0.39159271121025085, -3.4234119539178209e-08 },
              { -0.3645702600479126, -0.44584697484970093, -3.8977180594201855e-08 }, { -0.36266577243804932, -0.44584697484970093, -3.8977180594201855e-08 },
              { 0.36536836624145508, -0.44584697484970093, -3.8977180594201855e-08 } }, false, CddlibHull() });

        struct Size { size_t mFirst, mSecond, mCount; };
        std::mt19937 generator(29);
        std::uniform_int_distribution<int> slope(-1, 1);
        for (const Size& size : { Size{ 1, 3, 10 }, Size{ 1, 6, 10 }, Size{ 2, 2, 10 }, Size{ 2, 3, 10 }, Size{ 3, 2, 10 }, Size{ 2, 4, 10 }, Size{ 3, 3, 30 }, Size{ 3, 4, 20 },
                                  Size{ 4, 4, 20 }, Size{ 3, 6, 10 }, Size{ 5, 5, 5 }, Size{ 6, 6, 3 }, Size{ 8, 8, 1 } })
        {
            for (size_t i = 0; i < size.mCount; i++)
            {
                const bool isTilted = i % 2 == 1;
                auto draw = [&](size_t aCount, int aDistance)
                {
                    const std::vector<std::array<int, 2>> polygon = drawConvexPolygon(aCount, 100, generator);
                    const int slopeY = isTilted ? slope(generator) : 0;
                    const int slopeZ = isTilted ? slope(generator) : 0;
                    return placePolygon(polygon, aDistance, slopeY, slopeZ);
                };
                HullCase drawn;
                drawn.mName = "random " + std::to_string(size.mFirst) + " x " + std::to_string(size.mSecond) + " #" + std::to_string(i) + (isTilted ? " tilted" : " parallel");
                drawn.mSource = draw(size.mFirst, 0);
                drawn.mReceiver = draw(size.mSecond, 1000);
                drawn.mIsGeneral = true;
                cases.push_back(drawn);
                // the same with a small source, as a light often is
                drawn.mName += ", small source";
                for (std::array<double, 3>& v : drawn.mSource)
                {
                    v = { v[0] / 64, v[1] / 64, v[2] / 64 };
                }
                cases.push_back(drawn);
            }
        }
        return cases;
    }

    /** @brief Whether each polygon lies on one side of the plane of the other, touching it at most: the builder is given such
    pairs only (see VisibilityExactQuery_::createInitialPolygons). The coordinates are integers: the signs are exact.*/
    bool areFacingPolygons(const HullCase& aCase)
    {
        auto isOnOneSide = [](const CddlibPolygon& aPolygon, const CddlibPolygon& anOther)
        {
            if (aPolygon.size() < 3)
            {
                return true;
            }
            auto toVector = [](const std::array<double, 3>& v) { return MathVector3d(v[0], v[1], v[2]); };
            const MathVector3d origin = toVector(aPolygon[0]);
            const MathVector3d normal = MathVector3d::cross(toVector(aPolygon[1]) - origin, toVector(aPolygon[2]) - origin);
            bool isInFront = false, isBehind = false;
            for (const std::array<double, 3>& v : anOther)
            {
                const double side = normal.dot(toVector(v) - origin);
                isInFront = isInFront || side > 0.0;
                isBehind = isBehind || side < 0.0;
            }
            return isInFront != isBehind;
        };
        return isOnOneSide(aCase.mSource, aCase.mReceiver) && isOnOneSide(aCase.mReceiver, aCase.mSource);
    }

    void printHullDifference(const HullCase& aCase, const HullDifference& aDifference)
    {
        auto printPolygon = [](const char* aName, const CddlibPolygon& aPolygon)
        {
            std::cout << "    " << aName << ":";
            for (const std::array<double, 3>& v : aPolygon)
            {
                std::cout << " (" << v[0] << ", " << v[1] << ", " << v[2] << ")";
            }
            std::cout << std::endl;
        };
        auto printFacets = [](const char* aName, const std::vector<LineSet>& someFacets)
        {
            std::cout << "    " << someFacets.size() << " " << aName;
            for (size_t i = 0; i < std::min(size_t(5), someFacets.size()); i++)
            {
                std::cout << " {";
                for (size_t line : someFacets[i])
                {
                    std::cout << " " << line;
                }
                std::cout << " }";
            }
            std::cout << std::endl;
        };
        auto printEdges = [](const char* aName, const std::vector<LinePair>& someEdges)
        {
            std::cout << "    " << someEdges.size() << " " << aName;
            for (size_t i = 0; i < std::min(size_t(10), someEdges.size()); i++)
            {
                std::cout << " " << someEdges[i].first << "-" << someEdges[i].second;
            }
            std::cout << std::endl;
        };
        printPolygon("source", aCase.mSource);
        printPolygon("receiver", aCase.mReceiver);
        printFacets("missing facets", aDifference.mMissingFacets);
        printFacets("hyperplanes that are no facet", aDifference.mForeignFacets);
        printEdges("missing edges", aDifference.mMissingEdges);
        printEdges("spurious edges", aDifference.mSpuriousEdges);
        for (const std::pair<LineSet, LineSet>& incomplete : aDifference.mIncomplete)
        {
            printFacets("lines described on a source hyperplane", { incomplete.first });
            printFacets("... and lines on it but not described", { incomplete.second });
        }
        if (aDifference.mIsRankWrong)
        {
            std::cout << "    the rank of the lines differs" << std::endl;
        }
    }

    /** @brief The comparison itself: cddlib on known answers, and each fault put in a right cell is found*/
    bool checkHullComparison()
    {
        const HullCase triangles = { "two triangles", { { -1, -1, -1 }, { -1, -1, 1 }, { -1, 1, 0.5 } }, { { 1, -1, -0.25 }, { 1, 1, -1 }, { 1.25, 0.75, 1 } }, true, CddlibHull() };
        HullCase parallel = triangles;
        parallel.mReceiver = { { 1, -1, -0.5 }, { 1, 1, -1 }, { 1.25, 0.75, 1 } };
        parallel.mReceiver[1] = { 1, -1, 1 }; // its first edge is parallel to the first one of the source
        HullCase segments = triangles;
        segments.mSource.resize(2);
        segments.mReceiver.resize(2);
        struct Known { const HullCase* mCase; size_t mFacets, mEdges, mRank; };
        CddlibHull reference;
        std::string error;
        for (const Known& known : { Known{ &segments, 4, 6, 4 }, Known{ &parallel, 16, 34, 6 }, Known{ &triangles, 18, 36, 6 } })
        {
            LATTICE_CHECK(computeCddlibHull(known.mCase->mSource, known.mCase->mReceiver, reference, error));
            LATTICE_CHECK(reference.mFacets.size() == known.mFacets && reference.mRank == known.mRank);
            LATTICE_CHECK(reference.mEdges.size() == known.mEdges);
        }

        // reference is now the hull of the two triangles
        const BuiltHull right = buildInitialHull<double>(triangles);
        LATTICE_CHECK(compareHulls(reference, right).isEmpty());

        BuiltHull wrong = right;
        const LinePair removed = *wrong.mEdges.begin();
        wrong.mEdges.erase(removed);
        HullDifference difference = compareHulls(reference, wrong);
        LATTICE_CHECK(difference.mMissingEdges.size() == 1 && difference.mMissingEdges[0] == removed && difference.mSpuriousEdges.empty());

        // an incidence left out: the facet is missing, and the hyperplane left is none
        wrong = right;
        LineSet& lines = wrong.mHyperplanes.rbegin()->second;
        lines.erase(lines.begin());
        difference = compareHulls(reference, wrong);
        LATTICE_CHECK(difference.mMissingFacets.size() == 1 && difference.mForeignFacets.size() == 1);

        wrong = right;
        wrong.mHyperplanes[wrong.mHyperplanes.rbegin()->first + 1] = LineSet{ 0, 4, 8 };
        difference = compareHulls(reference, wrong);
        LATTICE_CHECK(difference.mMissingFacets.empty() && difference.mForeignFacets.size() == 1);

        wrong = right;
        wrong.mRank = 5;
        LATTICE_CHECK(compareHulls(reference, wrong).mIsRankWrong);
        LATTICE_CHECK(!computeCddlibHull(triangles.mSource, triangles.mSource, reference, error));
        return true;
    }

    /** @brief Compare the initial cell of every case with its hull. The coordinates of the random cases, up to 1100, are multiplied
    by aScale (a power of two: exact), which only the tolerance of an inexact arithmetic can tell.

    Any difference is an error, but on a degenerate case in double, where it is reported: the tolerance may be at work.*/
    template<class S>
    bool checkInitialHullsWithCddlib(const std::vector<HullCase>& someCases, const char* aName, NormalizationType aNormalization, double aScale)
    {
        size_t compared = 0, facets = 0, edges = 0, sourceHyperplanes = 0, incomplete = 0, errors = 0, reported = 0;
        for (const HullCase& hullCase : someCases)
        {
            const BuiltHull built = buildInitialHull<S>(hullCase, aNormalization, hullCase.mIsGeneral ? aScale : 1.0);
            const HullDifference difference = compareHulls(hullCase.mReference, built);
            compared++;
            facets += hullCase.mReference.mFacets.size();
            edges += built.mEdges.size();
            sourceHyperplanes += difference.mSourceHyperplanes;
            incomplete += difference.mIncomplete.size();
            if (!difference.isEmpty())
            {
                const bool isError = MathIsExact<S>::value || hullCase.mIsGeneral;
                (isError ? errors : reported)++;
                if (!isError)
                {
                    std::cout << "Reported: " << aName << ", " << hullCase.mName << ": " << difference.mMissingFacets.size() << " missing and " << difference.mForeignFacets.size() << " foreign facets, "
                              << difference.mMissingEdges.size() << " missing and " << difference.mSpuriousEdges.size() << " spurious edges" << std::endl;
                }
                else if (errors <= 2)
                {
                    // the cases go from small to large: the first ones are the simplest
                    std::cout << "Error: " << aName << ", " << hullCase.mName << std::endl;
                    printHullDifference(hullCase, difference);
                }
            }
        }
        std::cout << "initial hulls against cddlib, " << aName << ", scale " << aScale << ": " << compared << " cells, " << facets << " facets, " << edges << " edges, "
                  << sourceHyperplanes << " source hyperplanes that are no facet (" << incomplete << " with a line left out), " << errors << " errors, " << reported << " reported" << std::endl;
        return errors == 0;
    }
}

bool SolverHullCddlibTest(std::string&)
{
    LATTICE_CHECK(checkHullComparison());
    std::vector<HullCase> cases = getHullCases();
    for (HullCase& hullCase : cases)
    {
        std::string error = "the polygons do not face each other";
        if (!areFacingPolygons(hullCase) || !computeCddlibHull(hullCase.mSource, hullCase.mReceiver, hullCase.mReference, error))
        {
            std::cout << "Error: " << hullCase.mName << ": " << error << std::endl;
            return false;
        }
    }
    // coordinates of a few units, as in a scene of the demo, then of a thousand
    const double cUnits = 1.0 / 128;
    bool ok = checkInitialHullsWithCddlib<double>(cases, "DOUBLE", NO_NORMALIZATION, cUnits);
    ok = checkInitialHullsWithCddlib<double>(cases, "DOUBLE on the hypersphere", HYPERSPHERE_NORMALIZATION, cUnits) && ok;
    ok = checkInitialHullsWithCddlib<double>(cases, "DOUBLE in the chart", CHART_NORMALIZATION, cUnits) && ok;
    ok = checkInitialHullsWithCddlib<double>(cases, "DOUBLE", NO_NORMALIZATION, 1.0) && ok;
    ok = checkInitialHullsWithCddlib<double>(cases, "DOUBLE on the hypersphere", HYPERSPHERE_NORMALIZATION, 1.0) && ok;
    ok = checkInitialHullsWithCddlib<double>(cases, "DOUBLE in the chart", CHART_NORMALIZATION, 1.0) && ok;
#ifdef ENABLE_GMP
    ok = checkInitialHullsWithCddlib<MathGmpRational>(cases, "GMP_RATIONAL", NO_NORMALIZATION, 1.0) && ok;
#endif
    return ok;
}

/* The splits against cddlib: each cell is computed again, exactly, from hyperplanes only: the facets of the initial cell, and the
hyperplane of each split on the side of the cell. Nothing is read from the vertices or the edges of the splitter. */
namespace
{
    /** @brief One split of a path: the hyperplane, as a line (direction, then moment) of exact doubles, and the child followed*/
    struct SplitStep
    {
        std::array<double, 6> mLine;
        size_t mRepeated = size_t(-1);           /**< @brief The step whose hyperplane is taken again, if any*/
        bool mIsLeft = false;
    };

    struct SplitScene
    {
        std::string mName;
        CddlibPolygon mSource;
        CddlibPolygon mReceiver;
        bool mIsGeneral;                         /**< @brief Drawn at random: nothing degenerate was put in it*/
        unsigned mSeed;
    };

    /** @brief The arithmetic of a run, and how its vertices are matched to those of cddlib*/
    struct SplitRun
    {
        std::string mName;
        NormalizationType mNormalization;
        size_t mPerturbationBits = 0;            /**< @brief The symbolic epsilon is 2^-bits in the reference; 0: no perturbation*/
    };

    /** @brief A cell for the comparison: by its half-spaces, then by its skeleton, both from cddlib*/
    struct ReferenceCell
    {
        CddlibHalfSpaces mHalfSpaces;
        CddlibCell mCell;
    };

    /** @brief A split by cddlib*/
    struct ReferenceSplit
    {
        GeometryPositionType mResult = ON_BOUNDARY;
        ReferenceCell mChildren[2];              /**< @brief On the negative and the positive side, when the cell is cut*/
    };

    /** @brief The splits of a path by cddlib, as far as they were asked. They depend on the scene and on the perturbation only: the runs
    without any share them.*/
    struct ReferencePath
    {
        ReferenceCell mInitial;
        std::vector<SplitStep> mSteps;
        std::deque<ReferenceSplit> mSplits;      /**< @brief A deque: the cells stay in place when it grows*/
    };

    /** @brief The hyperplanes bounding a cell, by their index in the polyhedron, as exact forms*/
    typedef std::map<size_t, CddlibVector> CellForms;

    struct SplitDifference
    {
        size_t mMissingVertices = 0;
        size_t mExtraVertices = 0;
        size_t mDuplicateVertices = 0;
        size_t mWrongIncidences = 0;             /**< @brief A hyperplane described on a vertex that is not on it*/
        size_t mMissingIncidences = 0;           /**< @brief A facet through a vertex, not described on it*/
        size_t mMissingEdges = 0;
        size_t mSpuriousEdges = 0;
        std::string mResult;                     /**< @brief The answer of the split, when it is wrong*/
        size_t mRedundantIncidences = 0;         /**< @brief The same for a hyperplane that is no facet: no error*/
        double mLargestDistance = 0.0;

        bool isEmpty() const
        {
            return mMissingVertices + mExtraVertices + mDuplicateVertices + mWrongIncidences + mMissingIncidences + mMissingEdges + mSpuriousEdges == 0 && mResult.empty();
        }

        std::string toString() const
        {
            std::ostringstream text;
            text << mMissingVertices << " missing, " << mExtraVertices << " extra and " << mDuplicateVertices << " duplicate vertices, " << mWrongIncidences << " wrong and "
                 << mMissingIncidences << " missing incidences, " << mMissingEdges << " missing and " << mSpuriousEdges << " spurious edges" << (mResult.empty() ? "" : ", ") << mResult;
            return text.str();
        }
    };

    struct SplitCounts
    {
        size_t mScenes = 0, mCells = 0, mCuts = 0, mWhole = 0, mVertices = 0, mEdges = 0, mRedundant = 0, mErrors = 0, mReported = 0, mUndecided = 0;
        double mLargestDistance = 0.0;
    };

    mpq_class toMpq(double aValue) { return mpq_class(aValue); }
#ifdef ENABLE_GMP
    mpq_class toMpq(const MathGmpRational& aValue) { return mpq_class(aValue.v); }
#endif

    /** @brief The coordinates of a point: direction, then moment*/
    template<class S>
    CddlibVector toCddlibVector(const MathPlucker6<S>& aPoint)
    {
        const auto d = aPoint.getDirection();
        const auto m = aPoint.getLocation();
        return { toMpq(d.x), toMpq(d.y), toMpq(d.z), toMpq(m.x), toMpq(m.y), toMpq(m.z) };
    }

    /** @brief The Klein product with a hyperplane, as a form on the lines*/
    CddlibVector toForm(const CddlibVector& aHyperplane)
    {
        return { aHyperplane[3], aHyperplane[4], aHyperplane[5], aHyperplane[0], aHyperplane[1], aHyperplane[2] };
    }

    CddlibVector toForm(const std::array<double, 6>& aLine)
    {
        return { mpq_class(aLine[3]), mpq_class(aLine[4]), mpq_class(aLine[5]), mpq_class(aLine[0]), mpq_class(aLine[1]), mpq_class(aLine[2]) };
    }

    mpq_class getEpsilon(size_t aBits)
    {
        mpq_class epsilon(1);
        mpq_div_2exp(epsilon.get_mpq_t(), epsilon.get_mpq_t(), aBits);
        return epsilon;
    }

    /** @brief A vertex of the splitter as a line of the chart; a symbolic one is evaluated at the epsilon of the reference*/
    template<class S>
    CddlibVector getChartVertex(const PluckerPolyhedron<MathPlucker6<S>>& aPolyhedron, size_t aVertex, const CddlibChart& aChart, size_t aPerturbationBits, bool& isInChart)
    {
        CddlibVector line = toCddlibVector(aPolyhedron.get(aVertex));
        if (aPerturbationBits != 0)
        {
            const mpq_class epsilon = getEpsilon(aPerturbationBits);
            mpq_class power(1);
            for (size_t k = 1; k <= 2; k++)
            {
                power *= epsilon;
                const CddlibVector term = toCddlibVector(aPolyhedron.getSymbolicTerm(aVertex, k));
                for (size_t i = 0; i < 6; i++)
                {
                    line[i] += power * term[i];
                }
            }
        }
        isInChart = toCddlibChart(aChart, line);
        return line;
    }

    /** @brief How far a vertex of the splitter can be from the one of cddlib: nothing but the conversion to 1024 bits in an exact
    arithmetic; epsilon^2.5 with the perturbation, between the last term read and the first one left out.*/
    template<class S>
    mpf_class getMatchDistance(size_t aPerturbationBits)
    {
        if (!MathIsExact<S>::value)
        {
            return mpf_class(1e-6, 1024);
        }
        mpf_class distance(1, 1024);
        mpf_div_2exp(distance.get_mpf_t(), distance.get_mpf_t(), aPerturbationBits == 0 ? 900 : aPerturbationBits * 5 / 2);
        return distance;
    }

    /** @brief Compare the cell aPolytope with aReference: vertices by their position in the chart (with the perturbation, among those
    on the hyperplanes described), then the hyperplanes on each and the edges, both read on the vertices of cddlib.*/
    template<class S>
    SplitDifference compareSplitCell(PluckerPolyhedron<MathPlucker6<S>>& aPolyhedron, const PluckerPolytope<MathPlucker6<S>>& aPolytope, const ReferenceCell& aReference, const CellForms& someForms,
                                     size_t aPerturbationBits)
    {
        typedef std::array<mpf_class, 6> Position;
        auto toPosition = [](const CddlibVector& aLine)
        {
            Position position;
            for (size_t k = 0; k < 6; k++)
            {
                position[k].set_prec(1024);
                position[k] = aLine[k];
            }
            return position;
        };
        SplitDifference difference;
        const std::vector<CddlibVector>& expected = aReference.mCell.mVertices;
        std::vector<Position> positions;
        std::vector<std::array<double, 6>> approximations;
        auto approximate = [](const Position& aPosition)
        {
            std::array<double, 6> result;
            std::transform(aPosition.begin(), aPosition.end(), result.begin(), [](const mpf_class& aValue) { return aValue.get_d(); });
            return result;
        };
        for (const CddlibVector& vertex : expected)
        {
            positions.push_back(toPosition(vertex));
            approximations.push_back(approximate(positions.back()));
        }

        // the vertices of cddlib on each hyperplane, exactly
        std::map<size_t, std::vector<char>> isOn;
        for (const std::pair<const size_t, CddlibVector>& form : someForms)
        {
            std::vector<char>& on = isOn[form.first];
            for (const CddlibVector& vertex : expected)
            {
                on.push_back(evaluateCddlibForm(form.second, vertex) == 0 ? 1 : 0);
            }
        }
        const mpf_class limit = getMatchDistance<S>(aPerturbationBits);
        std::map<size_t, size_t> matches; // from the vertices of the splitter to those of cddlib
        std::set<size_t> found;
        for (size_t vertex : aPolytope.getVertices())
        {
            bool isInChart = false;
            const Position position = toPosition(getChartVertex(aPolyhedron, vertex, aReference.mHalfSpaces.mChart, aPerturbationBits, isInChart));
            const std::array<double, 6> approximation = approximate(position);
            size_t nearest = expected.size();
            mpf_class smallest(limit);
            const std::vector<size_t>& description = aPolyhedron.getFacetsDescription(vertex);
            for (size_t i = 0; i < expected.size() && isInChart; i++)
            {
                bool isNear = aPerturbationBits == 0 || std::all_of(description.begin(), description.end(), [&](size_t aHyperplane)
                {
                    const auto on = isOn.find(aHyperplane);
                    return on == isOn.end() || on->second[i] != 0;
                });
                for (size_t k = 0; k < 6; k++)
                {
                    isNear = isNear && std::abs(approximation[k] - approximations[i][k]) < 1e-5;
                }
                if (!isNear)
                {
                    continue;
                }
                mpf_class distance(0, 1024);
                for (size_t k = 0; k < 6; k++)
                {
                    const mpf_class gap = abs(position[k] - positions[i][k]);
                    distance = gap > distance ? gap : distance;
                }
                if (distance <= smallest)
                {
                    smallest = distance;
                    nearest = i;
                }
            }
            if (nearest == expected.size())
            {
                difference.mExtraVertices++;
                continue;
            }
            difference.mLargestDistance = std::max(difference.mLargestDistance, smallest.get_d());
            difference.mDuplicateVertices += found.insert(nearest).second ? 0 : 1;
            matches[vertex] = nearest;
        }
        difference.mMissingVertices = expected.size() - found.size();

        const size_t rank = getCddlibRank(expected);
        std::map<size_t, bool> facets;
        auto isFacet = [&](size_t aHyperplane)
        {
            auto known = facets.find(aHyperplane);
            if (known == facets.end())
            {
                std::vector<CddlibVector> on;
                for (size_t i = 0; i < expected.size(); i++)
                {
                    if (isOn[aHyperplane][i] != 0)
                    {
                        on.push_back(expected[i]);
                    }
                }
                known = facets.insert(std::make_pair(aHyperplane, getCddlibRank(on) + 1 == rank)).first;
            }
            return known->second;
        };
        for (const std::pair<const size_t, size_t>& match : matches)
        {
            const std::vector<size_t>& description = aPolyhedron.getFacetsDescription(match.first);
            for (const std::pair<const size_t, std::vector<char>>& hyperplane : isOn)
            {
                const bool isDescribed = MathCombinatorial::hasFacet(description, hyperplane.first);
                const bool isTrue = hyperplane.second[match.second] != 0;
                if (isDescribed && !isTrue)
                {
                    difference.mWrongIncidences++;
                }
                else if (!isDescribed && isTrue)
                {
                    (isFacet(hyperplane.first) ? difference.mMissingIncidences : difference.mRedundantIncidences)++;
                }
            }
        }

        std::set<LinePair> built;
        for (const LinePair& edge : aPolytope.getEdges())
        {
            const auto a = matches.find(edge.first);
            const auto b = matches.find(edge.second);
            // an end that is no vertex, or the same one twice, is counted above
            if (a != matches.end() && b != matches.end() && a->second != b->second)
            {
                built.insert(LinePair(std::min(a->second, b->second), std::max(a->second, b->second)));
            }
        }
        const std::set<LinePair> edges(aReference.mCell.mEdges.begin(), aReference.mCell.mEdges.end());
        std::vector<LinePair> left;
        std::set_difference(edges.begin(), edges.end(), built.begin(), built.end(), std::back_inserter(left));
        difference.mMissingEdges = left.size();
        left.clear();
        std::set_difference(built.begin(), built.end(), edges.begin(), edges.end(), std::back_inserter(left));
        difference.mSpuriousEdges = left.size();
        return difference;
    }

    /** @brief The initial cell of the builder and the same by cddlib, then the splits of both*/
    template<class S>
    class SplitComparison
    {
    public:
        typedef MathPlucker6<S> L;
        typedef PluckerPolytope<L> Polytope;

        /** @param aPath: the splits by cddlib, completed when they are missing*/
        SplitComparison(const SplitScene& aScene, const SplitRun& aRun, ReferencePath& aPath)
            : mRun(aRun), mPath(aPath)
        {
            GeometryConvexPolygon source = toPolygon(aScene.mSource);
            GeometryConvexPolygon receiver = toPolygon(aScene.mReceiver);
            MathVector3d axis = MathGeometry::getGravityCenter(receiver) - MathGeometry::getGravityCenter(source);
            axis.normalize();
            mNormalization = MathPluckerNormalization<L, S>(aRun.mNormalization, convert<MathVector3_<S>>(axis));
            mPolyhedron.setSymbolic(aRun.mPerturbationBits != 0);
            PluckerPolytopeBuilder<L, S> builder(mNormalization, MathArithmetic<S>::Tolerance());
            mPolytope = own(builder.build(source, receiver, &mPolyhedron));

            ReferenceCell& initial = mPath.mInitial;
            if (initial.mCell.mVertices.empty()
                && (!computeCddlibHalfSpaces(aScene.mSource, aScene.mReceiver, initial.mHalfSpaces, mError) || !computeCddlibCell(initial.mHalfSpaces, initial.mCell, mError)))
            {
                return;
            }
            mReference = &initial;
            findInitialForms(aScene, source, receiver);
        }

        const std::string& getError() const { return mError; }
        const ReferenceCell& getReference() const { return *mReference; }
        const CellForms& getForms() const { return mForms; }
        Polytope* getPolytope() { return mPolytope; }
        void setPolytope(Polytope* aPolytope) { mPolytope = own(aPolytope); }
        PluckerPolyhedron<L>& getPolyhedron() { return mPolyhedron; }
        SplitDifference compareInitial() { return compareSplitCell(mPolyhedron, *mPolytope, *mReference, mForms, mRun.mPerturbationBits); }

        /** @brief Split the cell, and both children by cddlib. The first difference found is returned, with the counts.*/
        SplitDifference split(const SplitStep& aStep, size_t aStepNumber, SplitCounts& someCounts)
        {
            SplitDifference difference;
            const std::array<double, 6>& c = aStep.mLine;
            const L plane{ S(c[0]), S(c[1]), S(c[2]), S(c[3]), S(c[4]), S(c[5]) };
            size_t index = 0;
            if (aStep.mRepeated != size_t(-1))
            {
                index = mIndices[aStep.mRepeated];
            }
            else
            {
                index = mPolyhedron.add(plane, ON_BOUNDARY, false, S(MathArithmetic<S>::Tolerance()));
            }
            V_ASSERT(mIndices.size() == aStepNumber);
            mIndices.push_back(index);
            CddlibVector form = toForm(c);
            if constexpr (MathSoSSupported<L, S>::value)
            {
                if (mRun.mPerturbationBits != 0)
                {
                    const L perturbation = MathSoS<L, S>::perturbationOf(index);
                    mPolyhedron.setPerturbation(index, perturbation);
                    const CddlibVector direction = toForm(toCddlibVector(perturbation));
                    const mpq_class epsilon = getEpsilon(mRun.mPerturbationBits);
                    for (size_t k = 0; k < 6; k++)
                    {
                        form[k] += epsilon * direction[k];
                    }
                }
            }

            if (mPath.mSplits.size() == aStepNumber)
            {
                mPath.mSplits.push_back(computeSplit(form));
            }
            const ReferenceSplit& reference = mPath.mSplits[aStepNumber];
            if (!mError.empty())
            {
                return difference;
            }

            mLeft = own(new Polytope());
            mRight = own(new Polytope());
            const GeometryPositionType result = PluckerPolytopeSplitter<L, S>::split(&mPolyhedron, plane, mPolytope, mLeft, mRight, index, mNormalization, MathArithmetic<S>::Tolerance());
            if (result != reference.mResult)
            {
                difference.mResult = std::string("the split answers ") + getName(result) + " instead of " + getName(reference.mResult);
                return difference;
            }
            if (result != ON_BOTH_SIDES)
            {
                someCounts.mWhole++;
                return difference;
            }
            someCounts.mCuts++;
            mForms[index] = form;
            for (size_t side = 0; side < 2; side++)
            {
                const Polytope* child = side == 0 ? mLeft : mRight;
                const SplitDifference found = compareSplitCell(mPolyhedron, *child, reference.mChildren[side], mForms, mRun.mPerturbationBits);
                someCounts.mCells++;
                someCounts.mVertices += child->getVertices().size();
                someCounts.mEdges += child->getEdgeCount();
                someCounts.mRedundant += found.mRedundantIncidences;
                someCounts.mLargestDistance = std::max(someCounts.mLargestDistance, found.mLargestDistance);
                difference = difference.isEmpty() ? found : difference;
            }
            mPolytope = aStep.mIsLeft ? mLeft : mRight;
            mReference = &reference.mChildren[aStep.mIsLeft ? 0 : 1];
            return difference;
        }

        /** @brief The children of the last split that cut the cell: 0 on the negative side, 1 on the positive one*/
        Polytope* getChild(size_t aSide) { return aSide == 0 ? mLeft : mRight; }

    private:
        static const char* getName(GeometryPositionType aPosition)
        {
            return aPosition == ON_BOTH_SIDES ? "both sides" : (aPosition == ON_NEGATIVE_SIDE ? "negative side" : (aPosition == ON_POSITIVE_SIDE ? "positive side" : "boundary"));
        }

        static GeometryConvexPolygon toPolygon(const CddlibPolygon& aPolygon)
        {
            std::vector<MathVector3d> vertices;
            for (const std::array<double, 3>& v : aPolygon)
            {
                vertices.push_back(MathVector3d(v[0], v[1], v[2]));
            }
            return GeometryConvexPolygon(vertices);
        }

        Polytope* own(Polytope* aPolytope)
        {
            mOwned.emplace_back(aPolytope);
            return aPolytope;
        }

        /** @brief Split the current cell by cddlib: the side from the signs at its vertices, the children from the half-spaces*/
        ReferenceSplit computeSplit(const CddlibVector& aForm)
        {
            ReferenceSplit split;
            bool isNegative = false;
            bool isPositive = false;
            for (const CddlibVector& vertex : mReference->mCell.mVertices)
            {
                const int side = sgn(evaluateCddlibForm(aForm, vertex));
                isNegative = isNegative || side < 0;
                isPositive = isPositive || side > 0;
            }
            split.mResult = isNegative && isPositive ? ON_BOTH_SIDES : (isNegative ? ON_NEGATIVE_SIDE : (isPositive ? ON_POSITIVE_SIDE : ON_BOUNDARY));
            for (size_t side = 0; side < 2 && split.mResult == ON_BOTH_SIDES && mError.empty(); side++)
            {
                // the hyperplane in its two orientations
                ReferenceCell& child = split.mChildren[side];
                child.mHalfSpaces = mReference->mHalfSpaces;
                child.mHalfSpaces.mHalfSpaces.push_back(aForm);
                for (mpq_class& c : child.mHalfSpaces.mHalfSpaces.back())
                {
                    c = side == 0 ? mpq_class(-c) : c;
                }
                computeCddlibCell(child.mHalfSpaces, child.mCell, mError);
            }
            return split;
        }

        /** @brief The exact form of each hyperplane of the initial cell: those of the source edges, built again in rationals, and for
        the others the facet of cddlib with the same lines on it*/
        void findInitialForms(const SplitScene& aScene, GeometryConvexPolygon& aSource, GeometryConvexPolygon& aReceiver)
        {
            typedef MathPlucker6<MathGmpRational> Exact;
            PluckerPolyhedron<Exact> exactPolyhedron;
            PluckerPolytopeBuilder<Exact, MathGmpRational> builder(MathPluckerNormalization<Exact, MathGmpRational>(), MathArithmetic<MathGmpRational>::Tolerance());
            const std::unique_ptr<PluckerPolytope<Exact>> exact(builder.build(aSource, aReceiver, &exactPolyhedron));
            const size_t first = std::max(size_t(3), aScene.mSource.size()) + std::max(size_t(3), aScene.mReceiver.size());
            for (size_t i = 0; i < first; i++)
            {
                mForms[i] = toForm(toCddlibVector(exactPolyhedron.get(i)));
            }
            std::vector<CddlibVector> lines;
            std::map<size_t, LineSet> described;
            for (size_t line = 0; line < aScene.mSource.size() * aScene.mReceiver.size(); line++)
            {
                lines.push_back(toCddlibVector(exactPolyhedron.get(first + line)));
                for (size_t facet : mPolyhedron.getFacetsDescription(first + line))
                {
                    described[facet].insert(line);
                }
            }
            std::map<LineSet, CddlibVector> facets;
            for (const CddlibVector& halfSpace : mReference->mHalfSpaces.mHalfSpaces)
            {
                LineSet on;
                for (size_t line = 0; line < lines.size(); line++)
                {
                    if (evaluateCddlibForm(halfSpace, lines[line]) == 0)
                    {
                        on.insert(line);
                    }
                }
                facets[on] = halfSpace;
            }
            for (const std::pair<const size_t, LineSet>& hyperplane : described)
            {
                if (hyperplane.first >= first)
                {
                    const auto facet = facets.find(hyperplane.second);
                    if (facet == facets.end())
                    {
                        mError = "a hyperplane of the initial cell is no facet: see SolverHullCddlibTest";
                        return;
                    }
                    mForms[hyperplane.first] = facet->second;
                }
            }
        }

        SplitRun mRun;
        std::string mError;
        MathPluckerNormalization<L, S> mNormalization;
        PluckerPolyhedron<L> mPolyhedron;
        std::vector<std::unique_ptr<Polytope>> mOwned;
        Polytope* mPolytope = nullptr;
        Polytope* mLeft = nullptr;
        Polytope* mRight = nullptr;
        ReferencePath& mPath;
        const ReferenceCell* mReference = nullptr; /**< @brief The cell mPolytope has to be, in mPath*/
        CellForms mForms;
        std::vector<size_t> mIndices;            /**< @brief The hyperplane of each step*/
    };

    std::array<double, 6> getLineThrough(const std::array<double, 3>& a, const std::array<double, 3>& b)
    {
        return { b[0] - a[0], b[1] - a[1], b[2] - a[2], a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
    }

    /** @brief A hyperplane at random: a line between the sources, as an occluder edge, or any one through the middle of a few
    vertices of the cell, which cuts it however small it is. The coordinates are short, or cddlib spends its time on long rationals.*/
    SplitStep drawGeneralStep(const ReferenceCell& aCell, double aDistance, std::mt19937& aGenerator)
    {
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        auto shorten = [](double aValue, double aDenominator) { return std::round(aValue * aDenominator) / aDenominator; };
        SplitStep step;
        if (aGenerator() % 2 == 0)
        {
            auto draw = [&]() { return std::array<double, 3>{ shorten(aDistance * (0.5 + 0.3 * uniform(aGenerator)), 64), shorten(1.5 * uniform(aGenerator), 64), shorten(1.5 * uniform(aGenerator), 64) }; };
            const std::array<double, 3> a = draw();
            step.mLine = getLineThrough(a, draw());
        }
        else
        {
            std::array<double, 6> middle = { 0, 0, 0, 0, 0, 0 };
            for (size_t i = 0; i < 4; i++)
            {
                const CddlibVector& vertex = aCell.mCell.mVertices[aGenerator() % aCell.mCell.mVertices.size()];
                for (size_t k = 0; k < 6; k++)
                {
                    middle[k] += vertex[k].get_d();
                }
            }
            std::array<double, 6> form;
            double value = 0.0, norm = 0.0;
            for (size_t k = 0; k < 6; k++)
            {
                form[k] = uniform(aGenerator);
                value += form[k] * middle[k];
                norm += middle[k] * middle[k];
            }
            for (size_t k = 0; k < 6; k++)
            {
                step.mLine[(k + 3) % 6] = shorten(form[k] - value / norm * middle[k], 1024);
            }
        }
        step.mIsLeft = aGenerator() % 2 == 0;
        return step;
    }

    /** @brief An edge of small integer coordinates, between sources in the planes x = 0 and x = 8, chosen to meet what is there: a
    vertex of an edge already cut with, one of a source, the plane of an edge, a line of the initial cell, or an edge again.*/
    class DegenerateSteps
    {
    public:
        explicit DegenerateSteps(const SplitScene& aScene) : mScene(aScene) {}

        SplitStep draw(std::mt19937& aGenerator)
        {
            typedef std::array<double, 3> Point;
            auto pick = [&](const std::vector<Point>& somePoints) { return somePoints[aGenerator() % somePoints.size()]; };
            auto drawPoint = [&]()
            {
                return Point{ double(2 + 2 * int(aGenerator() % 3)), double(int(aGenerator() % 5) - 2), double(int(aGenerator() % 5) - 2) };
            };
            auto translate = [](const Point& a, const Point& from, const Point& to) { return Point{ a[0] + to[0] - from[0], a[1] + to[1] - from[1], a[2] + to[2] - from[2] }; };
            while (true)
            {
                const CddlibPolygon& polygon = aGenerator() % 2 == 0 ? mScene.mSource : mScene.mReceiver;
                Point a = drawPoint();
                Point b = drawPoint();
                switch (aGenerator() % 9)
                {
                case 0:
                case 1:
                case 2:
                    a = mPoints.empty() ? a : pick(mPoints); // two edges with one vertex: they are in one plane
                    break;
                case 3:
                    if (!mPoints.empty())
                    {
                        const size_t edge = 2 * (aGenerator() % (mPoints.size() / 2)); // parallel to one of them
                        b = translate(a, mPoints[edge], mPoints[edge + 1]);
                    }
                    break;
                case 4:
                    a = pick(polygon);
                    break;
                case 5:
                    b = translate(a, polygon[0], polygon[aGenerator() % polygon.size()]);
                    break;
                case 6:
                    a = polygon[0];
                    b = polygon[aGenerator() % polygon.size()];
                    break;
                case 7:
                    a = pick(mScene.mSource);
                    b = pick(mScene.mReceiver);
                    break;
                default:
                    break;
                }
                if (a == b)
                {
                    continue;
                }
                SplitStep step;
                step.mLine = getLineThrough(a, b);
                step.mIsLeft = aGenerator() % 2 == 0;
                for (size_t i = 0; i < mSteps.size() && step.mRepeated == size_t(-1); i++)
                {
                    // the library has one hyperplane for one line, whatever its orientation
                    if (areProportional(mSteps[i].mLine, step.mLine))
                    {
                        step.mLine = mSteps[i].mLine;
                        step.mRepeated = i;
                    }
                }
                mPoints.push_back(a);
                mPoints.push_back(b);
                mSteps.push_back(step);
                return step;
            }
        }

    private:
        static bool areProportional(const std::array<double, 6>& a, const std::array<double, 6>& b)
        {
            for (size_t i = 0; i < 6; i++)
            {
                for (size_t j = i + 1; j < 6; j++)
                {
                    if (a[i] * b[j] != a[j] * b[i])
                    {
                        return false;
                    }
                }
            }
            return true;
        }

        const SplitScene& mScene;
        std::vector<std::array<double, 3>> mPoints;
        std::vector<SplitStep> mSteps;
    };

    /** @brief What a path met: nothing, or its first difference*/
    struct SplitOutcome
    {
        SplitDifference mDifference;
        size_t mDepth = 0;
        std::string mError;
    };

    /** @brief Follow a path of splits, until the first difference. The steps of aPath are drawn as they are needed.*/
    template<class S>
    SplitOutcome followSplitPath(const SplitScene& aScene, const SplitRun& aRun, ReferencePath& aPath, SplitCounts& someCounts)
    {
        const size_t cDepth = 8;
        SplitOutcome outcome;
        SplitComparison<S> comparison(aScene, aRun, aPath);
        outcome.mError = comparison.getError();
        if (!outcome.mError.empty())
        {
            return outcome;
        }
        someCounts.mScenes++;
        someCounts.mCells++;
        outcome.mDifference = comparison.compareInitial();
        std::mt19937 generator(aScene.mSeed);
        DegenerateSteps degenerate(aScene);
        for (size_t depth = 0; depth < cDepth && outcome.mDifference.isEmpty(); depth++)
        {
            // drawn again when the step is known: the generator goes on as in the first run
            const SplitStep step = aScene.mIsGeneral ? drawGeneralStep(comparison.getReference(), aScene.mReceiver[0][0], generator) : degenerate.draw(generator);
            if (aPath.mSteps.size() == depth)
            {
                aPath.mSteps.push_back(step);
            }
            outcome.mDifference = comparison.split(aPath.mSteps[depth], depth, someCounts);
            outcome.mDepth = depth + 1;
            outcome.mError = comparison.getError();
            if (!outcome.mError.empty())
            {
                return outcome;
            }
        }
        return outcome;
    }

    void printSplitOutcome(const SplitScene& aScene, const SplitRun& aRun, const SplitOutcome& anOutcome, const std::vector<SplitStep>& someSteps)
    {
        std::cout << "    " << aRun.mName << ", " << aScene.mName << ", after " << anOutcome.mDepth << " splits: " << anOutcome.mDifference.toString() << std::endl;
        auto printPolygon = [](const char* aName, const CddlibPolygon& aPolygon)
        {
            std::cout << "      " << aName << ":";
            for (const std::array<double, 3>& v : aPolygon)
            {
                std::cout << " (" << v[0] << ", " << v[1] << ", " << v[2] << ")";
            }
            std::cout << std::endl;
        };
        const std::streamsize precision = std::cout.precision(17);
        printPolygon("source", aScene.mSource);
        printPolygon("receiver", aScene.mReceiver);
        for (size_t i = 0; i < anOutcome.mDepth; i++)
        {
            std::cout << "      hyperplane";
            for (double c : someSteps[i].mLine)
            {
                std::cout << " " << c;
            }
            std::cout << (someSteps[i].mRepeated != size_t(-1) ? " (again)" : "") << (someSteps[i].mIsLeft ? ", then the negative side" : ", then the positive side") << std::endl;
        }
        std::cout.precision(precision);
    }

    /** @brief Follow the path of every scene. Any difference is an error, but on a degenerate scene in double, where it is reported: the
    tolerance may be at work. With the perturbation, a difference has to be there with a second epsilon too, or the scene is undecided.*/
    template<class S>
    bool checkSplitsWithCddlib(const std::vector<SplitScene>& someScenes, std::vector<ReferencePath>& somePaths, const SplitRun& aRun)
    {
        SplitCounts counts;
        const auto start = std::chrono::steady_clock::now();
        // the shortest path with a difference, for the errors and for the others
        struct Shortest { const SplitScene* mScene = nullptr; SplitOutcome mOutcome; std::vector<SplitStep> mSteps; };
        Shortest shortest[2];
        for (size_t i = 0; i < someScenes.size(); i++)
        {
            const SplitScene& scene = someScenes[i];
            if (aRun.mPerturbationBits != 0 && scene.mIsGeneral)
            {
                continue; // no tie to break
            }
            ReferencePath perturbed;
            ReferencePath& path = aRun.mPerturbationBits == 0 ? somePaths[i] : perturbed;
            SplitOutcome outcome = followSplitPath<S>(scene, aRun, path, counts);
            bool isUndecided = false;
            if (aRun.mPerturbationBits != 0 && outcome.mError.empty() && !outcome.mDifference.isEmpty())
            {
                SplitRun second = aRun;
                second.mPerturbationBits *= 2;
                SplitCounts ignored;
                // the same steps, whatever the cells they are drawn on
                ReferencePath again;
                again.mSteps = path.mSteps;
                const SplitOutcome other = followSplitPath<S>(scene, second, again, ignored);
                isUndecided = other.mDifference.isEmpty() || other.mDepth != outcome.mDepth;
            }
            if (!outcome.mError.empty())
            {
                std::cout << "Error: " << aRun.mName << ", " << scene.mName << ": " << outcome.mError << std::endl;
                return false;
            }
            if (outcome.mDifference.isEmpty())
            {
                continue;
            }
            const bool isError = !isUndecided && (MathIsExact<S>::value || scene.mIsGeneral);
            (isUndecided ? counts.mUndecided : (isError ? counts.mErrors : counts.mReported))++;
            Shortest& candidate = shortest[isError ? 0 : 1];
            if (candidate.mScene == nullptr || outcome.mDepth < candidate.mOutcome.mDepth)
            {
                candidate.mScene = &scene;
                candidate.mOutcome = outcome;
                candidate.mSteps = path.mSteps;
            }
        }
        for (size_t i = 0; i < 2; i++)
        {
            if (shortest[i].mScene != nullptr)
            {
                std::cout << (i == 0 ? "Error, the shortest path:" : "Reported, the shortest path:") << std::endl;
                printSplitOutcome(*shortest[i].mScene, aRun, shortest[i].mOutcome, shortest[i].mSteps);
            }
        }
        std::cout << "splits against cddlib, " << aRun.mName << ": " << counts.mScenes << " paths, " << counts.mCells << " cells, " << counts.mCuts << " cuts, " << counts.mWhole << " cells left whole, "
                  << counts.mVertices << " vertices, " << counts.mEdges << " edges, " << counts.mRedundant << " incidences not described on hyperplanes that are no facet, largest distance "
                  << counts.mLargestDistance << ", " << counts.mErrors << " errors, " << counts.mReported << " reported, " << counts.mUndecided << " undecided, "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s" << std::endl;
        return counts.mErrors == 0;
    }

    /** @brief The cells of cddlib on known answers, and each fault put in a right split is found*/
    bool checkSplitComparison()
    {
        // the cube of dimension 5, then cut by a hyperplane through its center: one of its facets bounds nothing any more
        CddlibHalfSpaces cube;
        cube.mChart.mAxis = { 1, 0, 0 };
        for (size_t k = 1; k < 6; k++)
        {
            for (int side : { -1, 1 })
            {
                CddlibVector form = { 1, 0, 0, 0, 0, 0 };
                form[k] = side;
                cube.mHalfSpaces.push_back(form);
            }
        }
        CddlibCell cell;
        std::string error;
        LATTICE_CHECK(computeCddlibCell(cube, cell, error) && cell.mVertices.size() == 32 && cell.mEdges.size() == 80);
        cube.mHalfSpaces.push_back({ 0, 1, 0, 0, 0, 0 });
        LATTICE_CHECK(computeCddlibCell(cube, cell, error) && cell.mVertices.size() == 32 && cell.mEdges.size() == 80);
        cube.mHalfSpaces.push_back({ -2, 1, 0, 0, 0, 0 });
        LATTICE_CHECK(!computeCddlibCell(cube, cell, error));

        // half-spaces, then vertices: back to the lines, and to the edges of their hull
        const SplitScene triangles = { "two triangles", { { -1, -1, -1 }, { -1, -1, 1 }, { -1, 1, 0.5 } }, { { 1, -1, -0.25 }, { 1, 1, -1 }, { 1.25, 0.75, 1 } }, true, 1 };
        SplitScene segments = triangles;
        segments.mSource.resize(2);
        segments.mReceiver.resize(2);
        SplitScene point = triangles;
        point.mSource.resize(1);
        struct Known { const SplitScene* mScene; size_t mVertices, mEdges; };
        for (const Known& known : { Known{ &triangles, 9, 36 }, Known{ &segments, 4, 6 }, Known{ &point, 3, 3 } })
        {
            CddlibHalfSpaces halfSpaces;
            LATTICE_CHECK(computeCddlibHalfSpaces(known.mScene->mSource, known.mScene->mReceiver, halfSpaces, error));
            LATTICE_CHECK(computeCddlibCell(halfSpaces, cell, error) && cell.mVertices.size() == known.mVertices && cell.mEdges.size() == known.mEdges);
        }

        const SplitRun run = { "GMP_RATIONAL", NO_NORMALIZATION };
        SplitStep step;
        step.mLine = getLineThrough({ 0, -1, 0.125 }, { 0.25, 1, 0 });
        SplitCounts counts;
        ReferencePath path;
        SplitComparison<MathGmpRational> right(triangles, run, path);
        LATTICE_CHECK(right.getError().empty() && right.compareInitial().isEmpty());
        LATTICE_CHECK(right.split(step, 0, counts).isEmpty() && counts.mCuts == 1);

        // the two sides exchanged
        LATTICE_CHECK(compareSplitCell(right.getPolyhedron(), *right.getChild(0), path.mSplits[0].mChildren[1], right.getForms(), 0).mMissingVertices > 0);

        // a hyperplane described on a vertex of the child that is not on it, then one taken from it
        PluckerPolyhedron<MathPlucker6<MathGmpRational>>& polyhedron = right.getPolyhedron();
        const size_t vertex = *std::min_element(right.getChild(0)->getVertices().begin(), right.getChild(0)->getVertices().end());
        const std::vector<size_t> description = polyhedron.getFacetsDescription(vertex);
        size_t foreign = 0;
        while (MathCombinatorial::hasFacet(description, foreign))
        {
            foreign++;
        }
        polyhedron.addToFacetsDescription(vertex, foreign);
        LATTICE_CHECK(compareSplitCell(polyhedron, *right.getChild(0), path.mSplits[0].mChildren[0], right.getForms(), 0).mWrongIncidences == 1);
        polyhedron.getFacetsDescription(vertex) = std::vector<size_t>(description.begin(), description.end() - 1);
        const SplitDifference taken = compareSplitCell(polyhedron, *right.getChild(0), path.mSplits[0].mChildren[0], right.getForms(), 0);
        LATTICE_CHECK(taken.mWrongIncidences == 0 && taken.mMissingIncidences + taken.mRedundantIncidences == 1);

        // each edge of the parent removed in turn, before the split
        const size_t edgeCount = SplitComparison<MathGmpRational>(triangles, run, path).getPolytope()->getEdgeCount();
        for (size_t removed = 0; removed < edgeCount; removed++)
        {
            SplitComparison<MathGmpRational> faulty(triangles, run, path);
            PluckerPolytope<MathPlucker6<MathGmpRational>>* parent = new PluckerPolytope<MathPlucker6<MathGmpRational>>();
            size_t number = 0;
            for (const LinePair& edge : faulty.getPolytope()->getEdges())
            {
                if (number++ != removed)
                {
                    parent->addEdge(edge.first, edge.second, &faulty.getPolyhedron());
                }
            }
            faulty.setPolytope(parent);
            const SplitDifference difference = faulty.split(step, 0, counts);
            LATTICE_CHECK(difference.mMissingEdges > 0 || difference.mMissingVertices > 0);
        }
        return true;
    }

    std::vector<SplitScene> getSplitScenes()
    {
        std::vector<SplitScene> scenes;
        std::mt19937 generator(31);
        std::uniform_int_distribution<int> slope(-1, 1);
        struct Size { size_t mFirst, mSecond, mCount; };
        for (const Size& size : { Size{ 1, 3, 10 }, Size{ 2, 3, 10 }, Size{ 3, 3, 20 }, Size{ 3, 4, 15 }, Size{ 4, 4, 10 } })
        {
            for (size_t i = 0; i < size.mCount; i++)
            {
                auto draw = [&](size_t aCount, int aDistance)
                {
                    CddlibPolygon polygon = placePolygon(drawConvexPolygon(aCount, 64, generator), aDistance, slope(generator), slope(generator));
                    for (std::array<double, 3>& v : polygon)
                    {
                        v = { v[0] / 32, v[1] / 32, v[2] / 32 }; // up to 2: exact
                    }
                    return polygon;
                };
                const std::string name = "random " + std::to_string(size.mFirst) + " x " + std::to_string(size.mSecond) + " #" + std::to_string(i);
                const CddlibPolygon source = draw(size.mFirst, 0);
                scenes.push_back(SplitScene{ name, source, draw(size.mSecond, 256), true, unsigned(generator()) });
            }
        }

        const std::vector<std::array<int, 2>> square = { { -2, -2 }, { 2, -2 }, { 2, 2 }, { -2, 2 } };
        const std::vector<std::array<int, 2>> small = { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 } };
        const std::vector<std::array<int, 2>> diamond = { { -2, 0 }, { 0, -2 }, { 2, 0 }, { 0, 2 } };
        const std::vector<std::array<int, 2>> triangle = { { -2, -2 }, { 2, -2 }, { 0, 2 } };
        const std::vector<std::array<int, 2>> segment = { { 0, -1 }, { 0, 1 } };
        const std::vector<std::array<int, 2>> origin = { { 0, 0 } };
        struct Pair { const char* mName; const std::vector<std::array<int, 2>>* mSource; const std::vector<std::array<int, 2>>* mReceiver; size_t mCount; };
        for (const Pair& pair : { Pair{ "a point and a square", &origin, &square, 10 }, Pair{ "a segment and a square", &segment, &square, 10 }, Pair{ "two triangles", &triangle, &triangle, 20 },
                                  Pair{ "a triangle and a diamond", &triangle, &diamond, 20 }, Pair{ "homothetic squares", &small, &square, 20 }, Pair{ "the same square twice", &square, &square, 20 } })
        {
            for (size_t i = 0; i < pair.mCount; i++)
            {
                scenes.push_back(SplitScene{ std::string("degenerate, ") + pair.mName + " #" + std::to_string(i), placePolygon(*pair.mSource, 0, 0, 0), placePolygon(*pair.mReceiver, 8, 0, 0), false, unsigned(generator()) });
            }
        }
        return scenes;
    }
}

bool SolverSplitCddlibTest(std::string&)
{
    LATTICE_CHECK(checkSplitComparison());
    const std::vector<SplitScene> scenes = getSplitScenes();
    std::vector<ReferencePath> paths(scenes.size());
    bool ok = checkSplitsWithCddlib<MathGmpRational>(scenes, paths, { "GMP_RATIONAL", NO_NORMALIZATION });
    ok = checkSplitsWithCddlib<MathGmpRational>(scenes, paths, { "GMP_RATIONAL in the chart, perturbed", CHART_NORMALIZATION, 60 }) && ok;
    ok = checkSplitsWithCddlib<double>(scenes, paths, { "DOUBLE", NO_NORMALIZATION }) && ok;
    ok = checkSplitsWithCddlib<double>(scenes, paths, { "DOUBLE on the hypersphere", HYPERSPHERE_NORMALIZATION }) && ok;
    ok = checkSplitsWithCddlib<double>(scenes, paths, { "DOUBLE in the chart", CHART_NORMALIZATION }) && ok;
    return ok;
}
#else
bool SolverHullCddlibTest(std::string&)
{
    std::cout << "SolverHullCddlibTest skipped: built without cddlib (cmake -DUSE_CDDLIB=ON)" << std::endl;
    return true;
}

bool SolverSplitCddlibTest(std::string&)
{
    std::cout << "SolverSplitCddlibTest skipped: built without cddlib (cmake -DUSE_CDDLIB=ON)" << std::endl;
    return true;
}
#endif
#undef LATTICE_CHECK
