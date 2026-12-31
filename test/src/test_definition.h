/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2020 by Denis Haumont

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

#include "visilib.h"

/* Whether the solver was not compiled for aPrecision (see VISILIB_ARITHMETICS): the tests in that arithmetic do not run,
which is printed once for each suite.*/
bool skipPrecision(const char* aSuite, visilib::VisibilityExactQueryConfiguration::PrecisionType aPrecision);

bool MathCombinatorialTest(std::string&);
bool MathPluckerParallelTest(std::string&);
bool MathPluckerPerspectiveTest(std::string&);
bool MathBeamCapsuleTest(std::string&);
bool MathShadowGeometryTest(std::string&);
bool MathIncidenceTest(std::string&);
bool MathIntegerPredicateTest(std::string&);
bool MathNormalizationTest(std::string&);
bool MathSimulationOfSimplicityTest(std::string&);
bool MathLazyRationalTest(std::string&);
bool MathLazyGmpFloatTest(std::string&);
bool MathLazyMpfrTest(std::string&);
bool MathOccluderOrderingTest(std::string&);
bool MathLargeOccluderTest(std::string&);
bool MathLineMeasureTest(std::string&);
bool MathSplitTreeTest(std::string&);
bool LazyShadowTest(std::string&);
bool LazyAmbientOcclusionTest(std::string&);
bool AmbientOcclusionBakeTest(std::string&);
bool SoftShadowVolumeTest(std::string&);
bool MathExactToleranceTest(std::string&);
bool MathEdgeCrossedTwiceTest(std::string&);
bool MathRepresentativeLineTest(std::string&);
bool MathSingularValueTest(std::string&);
bool SolverOrderingTest(std::string&);
bool SolverMinimumApertureTest(std::string&);
bool testConfiguration(bool& retflag);
bool VisibilityTest(std::string&);
bool DirectionalVisibilityTest(std::string&);
bool PointVisibilityTest(std::string&);
bool RepeatedVertexTest(std::string&);
bool LazyFloatAgreementTest(std::string&);
bool SolverConsistencyTest(std::string&);
bool SolverFatRayTest(std::string&);
bool SolverExcludedFacesTest(std::string&);
bool SolverClipOccludersTest(std::string&);
bool SolverLatticeCheckTest(std::string& errorMessage);
bool SolverHullCddlibTest(std::string&);
bool SolverSplitCddlibTest(std::string&);
bool SolverCellFamiliesTest(std::string&);
bool MathFaceBvhTest(std::string&);
bool SolverEdgeCases(std::string&);
bool SolverDegenerateTests(std::string&);
bool DegenerateSceneGeometryTest(std::string&);
bool SolverModelTests(std::string&);
bool SolverPrecisionTests(std::string&);
bool ShadowDiscontinuityTest(std::string&);
bool SceneBakeTest(std::string&);
bool CreateAssets(std::string&);
bool AntipenumbraScenes(std::string&);
bool ImageFileTest(std::string&);
bool TraceLogTest(std::string&);
bool MonsterCaseTest(std::string&);
bool GltfReaderTest(std::string&);
bool HelperTriangleMeshTest(std::string&);
bool DemoCameraTest(std::string&);

void selectSolverTestVariants(const std::string& idList);

const double cDefaultQueryBudgetSeconds = 2.0;

/* The models of demo/data are read whole, and the big ones are answered by a search that has to
walk a polytope complex of tens of thousands of triangles before it can say anything. The two
seconds the small synthetic scenes are graded with stops them before the scene is even built, so
their suite asks for ten. */
const double cModelQueryBudgetSeconds = 10.0;

double queryBudgetSeconds();
void setQueryBudgetSeconds(double seconds);
void disableQueryBudget();
