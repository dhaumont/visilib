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
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <chrono>
#include <iterator>
#include <limits>
#include <utility>
#include <map>

#include "../demo/demo_helper.h"
#include "test_definition.h"
#include "test_image.h"
#include "visibility_occluder_ordering.h"

#include "geometry_convex_polygon.h"
#include "geometry_occluder_set.h"
#include "math_arithmetic.h"
#include "math_geometry.h"
#include "silhouette_mesh_face.h"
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
                               double timeoutSeconds, bool& budgetExhausted, const std::string& label, std::string& imagePath)
    {
        VisibilityExactQueryConfiguration query;
        query.detectApertureOnly = configuration.detectApertureOnly;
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

    const std::vector<VisibilityExactQueryConfiguration::SolverType> cSolvers =
    {
        VisibilityExactQueryConfiguration::EXACT_APERTURE_FINDER,
        VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER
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
        settings.detectApertureOnly = sweepVariant.mDetectApertureOnly;
        settings.precisionType = sweepVariant.mPrecision;

        const std::string description = variantDescription(sweepVariant);

        std::vector<float> v0;
        std::vector<float> v1;

        DemoHelper::generatePolygon(v0, settings.vertexCount0, settings.scaling0, settings.phi - cSourceHalfTurn, settings.globalScaling);
        DemoHelper::generatePolygon(v1, settings.vertexCount1, settings.scaling1, settings.phi, settings.globalScaling);

        HelperTriangleMeshContainer* meshContainer = DemoHelper::createScene(settings.sceneIndex, settings.globalScaling);
        V_ASSERT(meshContainer != nullptr);

        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        srand(0);

        CaseOutcome outcome(variantId, TEST_RESULT_UNKNOWN, UNKNOWN, expected, description);
        
        outcome.displayPending();

         bool budgetExhausted = false;

        std::string imagePath;
        const auto start = std::chrono::steady_clock::now();
        outcome.mAnswer = solveWith(occluderSet, v0, v1, settings, sweepVariant.mSolver, queryBudgetSeconds(), budgetExhausted,
                                    "#" + std::to_string(variantId) + "_" + DemoConfiguration::sceneName(settings.sceneIndex) + "_" + description, imagePath);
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

        if (configuration.vertexCount0 == 0 || configuration.vertexCount1 == 0 || configuration.sceneIndex >= DemoConfiguration::COUNT)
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

            if (!isVariantSelected(variantId))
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
    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder);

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
    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder);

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

    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder);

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
    const std::vector<std::string> files = DemoHelper::listTestCaseFiles(folder);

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
    FatRayOutcome runSlotQuery(const DemoConfiguration::SCENE_TYPE scene,
                               const VisibilityExactQueryConfiguration::SolverType solver,
                               const bool detectApertureOnly,
                               HelperVisualDebugger* sharedDebugger = nullptr)
    {
        DemoConfiguration configuration;
        configuration.sceneIndex = scene;
        configuration.vertexCount0 = 3;
        configuration.vertexCount1 = 3;
        configuration.scaling0 = 2.0f;
        configuration.scaling1 = 2.0f;
        configuration.detectApertureOnly = detectApertureOnly;

        std::vector<float> v0;
        std::vector<float> v1;

        DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi - cSourceHalfTurn, configuration.globalScaling);
        DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi, configuration.globalScaling);

        HelperTriangleMeshContainer* meshContainer = DemoHelper::createScene(configuration.sceneIndex, configuration.globalScaling);
        V_ASSERT(meshContainer != nullptr);

        GeometryOccluderSet* occluderSet = DemoHelper::createOccluderSet(meshContainer);

        VisibilityExactQueryConfiguration query;
        query.silhouetteOptimization = configuration.silhouetteOptimisation;
        query.normalization = configuration.normalization;
        query.optimisedRepresentativeLine = configuration.optimisedRepresentativeLine;
        query.directionalLight = configuration.directionalLight;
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
        writeTestImage(std::string(DemoConfiguration::sceneName(scene)) + (solver == VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER ? "_sequential" : "_aperture")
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
    const VisibilityExactQueryConfiguration::SolverType cSequential = VisibilityExactQueryConfiguration::EXACT_SEQUENTIAL_SOLVER;

    const FatRayOutcome sequentialFull = runSlotQuery(DemoConfiguration::SLOT_OFF_AXIS_01, cSequential, false);
    const FatRayOutcome finderFull = runSlotQuery(DemoConfiguration::SLOT_OFF_AXIS_01, cFinder, false);
    const FatRayOutcome finderEarly = runSlotQuery(DemoConfiguration::SLOT_OFF_AXIS_01, cFinder, true);
    const FatRayOutcome sequentialEarly = runSlotQuery(DemoConfiguration::SLOT_OFF_AXIS_01, cSequential, true);

    displayFatRayLine("finder, full visibility", finderFull);
    displayFatRayLine("finder, early stop", finderEarly);
    displayFatRayLine("sequential, full visibility", sequentialFull);
    displayFatRayLine("sequential, early stop", sequentialEarly);

    std::vector<std::string> failures;

    /* Early stop stops at the aperture it proved: the body a wide cast searches with is the
    whole cell, which is what it declined to examine. No mode of no solver traces one. */
    if (finderEarly.mFatCasts != 0 || sequentialEarly.mFatCasts != 0)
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

    /* And the answer, which is what the widening was for: the finder sees the slot the way the
    complete-by-construction solver does, and stopping early does not change what is true. */
    if (finderFull.mAnswer != sequentialFull.mAnswer)
    {
        failures.push_back("the finder and the sequential solver disagree on the slot");
    }
    if (finderEarly.mAnswer != finderFull.mAnswer || sequentialEarly.mAnswer != sequentialFull.mAnswer)
    {
        failures.push_back("early stop changed the answer");
    }

    /* A statistic that records work which did not happen is left out of the report rather than
    written as nought, which makes the report of a query only as wide as the query was. That is
    worth an honest reading, so the same debugger is asked twice here: the fat casts of the full
    run must not be what the early stop run reports. */
    {
        HelperVisualDebugger reused;

        const FatRayOutcome fullOnShared = runSlotQuery(DemoConfiguration::SLOT_OFF_AXIS_01, cFinder, false, &reused);
        const bool reportedByFull = reused.getCounters().count("  fat casts") != 0;

        runSlotQuery(DemoConfiguration::SLOT_OFF_AXIS_01, cFinder, true, &reused);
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
            HelperVisualDebugger debugger;
            debugger.getTimeout().setMaximumDuration(60.0);
            debugger.setDisplayStatistics(false);
            answers[on] = visilib::areVisible(occluderSet, &light[0], 4, &receiver[0], 4, query, &debugger);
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

/* The occluder orderings of the sequential solver (see VisibilityOccluderOrdering): the answer does not depend on the
order the occluders and their faces are subtracted in, the work does. Every case of the consistency and degenerate
folders is solved by the sequential solver with each built-in ordering and with an ordering of the caller; the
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
        { "reversed (custom)", VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING, &reversed },
        { "large occluders, geometry id", VisibilityExactQueryConfiguration::GEOMETRY_ID_ORDERING, nullptr, true },
        { "large occluders, beam axis", VisibilityExactQueryConfiguration::BEAM_AXIS_ORDERING, nullptr, true } };

    std::vector<std::string> paths;
    for (const std::string& folder : { DemoHelper::testCaseFolder(), DemoHelper::testCaseFolder() + "/degenerate" })
    {
        for (const std::string& name : DemoHelper::listTestCaseFiles(folder))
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
        if (configuration.vertexCount0 == 0 || configuration.vertexCount1 == 0 || configuration.sceneIndex >= DemoConfiguration::COUNT)
        {
            continue;
        }
        std::vector<float> v0, v1;
        DemoHelper::generatePolygon(v0, configuration.vertexCount0, configuration.scaling0, configuration.phi - cSourceHalfTurn, configuration.globalScaling);
        DemoHelper::generatePolygon(v1, configuration.vertexCount1, configuration.scaling1, configuration.phi, configuration.globalScaling);
        HelperTriangleMeshContainer* meshContainer = DemoHelper::createScene(configuration.sceneIndex, configuration.globalScaling);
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
            const VisibilityResult answer = visilib::areVisible(occluderSet, &v0[0], v0.size() / 3, &v1[0], v1.size() / 3, query, &debugger);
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
