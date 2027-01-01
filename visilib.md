c# Visilib: algorithms and code map

A working reference for investigating visilib: what each algorithm does, where it lives, and the traps found while
debugging it. Paths are relative to the repository root; the library is header only, under `visilib/`.

## 1. The problem and the entry points

Two convex sources (polygon, segment or point) and a set of triangle meshes (occluders). The question is whether some
line segment joins the two sources without crossing an occluder, and optionally the full set of such lines.

`visilib/visilib.h`:

- `computeVisibility(scene, v0, n0, v1, n1, config, result)`: Phase 1 into a `VisibilityQueryResult` (section 1.1);
  the post-processings then read the result.
- `areVisible(scene, v0, n0, v1, n1, config, debugger)`: returns VISIBLE / HIDDEN / UNKNOWN / FAILURE.
- `computeShadowDiscontinuities(scene, light, nl, receiver, nr, arcs, config, debugger)`: source 0 is the light,
  source 1 the receiver polygon; returns the discontinuity curves of the shadow on the receiver plane (section 7).
  Always runs without early stop.
- `VisibilityExactQueryConfiguration`: every option (solver, light type, precision, normalization, orderings,
  silhouette optimization, large occluders, rejection test, minimum aperture, integer predicates, SoS, monitor...).

`visilib/visibility_exact_query.h`, `VisibilityExactQuery_<P, S>` (P the Plücker point type, S the scalar):
`arePolygonsVisible` runs the whole pipeline:

1. optional snapping to an integer grid (`integerPredicates`, `MathIntegerGrid`);
2. the axis of the query (light centre to receiver centre), the normalization, the symbolic perturbation flag;
3. silhouette extraction (`SilhouetteProcessor`, section 3) into a `SilhouetteContainer`;
4. the initial cell: `PluckerPolytopeBuilder::build` (section 2.3);
5. the solver (section 4): `VisibilityApertureFinder`, `VisibilitySequentialSolver` or `VisibilityAggressiveSolver`
   (Monte Carlo).

### 1.1 Two phases: the query and its result

The query (Phase 1) computes visibility in Plücker space into a caller-owned, mandatory `VisibilityQueryResult`
(`visilib/visibility_query_result.h`). The post-processings (Phase 2) read the result after the query, as many times as
needed. The wrappers `areVisible` and `computeShadowDiscontinuities` run on a local result, with the old behaviour.

- **What the result holds:**
  - the verdict, and `isComplete()`: false after an early stop (`detectApertureOnly`), Monte Carlo, a timeout or a
    failure;
  - the light and receiver used (`getLight()`, a `VisibilityLightGeometry`);
  - the split tree (`getSplitTree()`, a `shared_ptr<const>`);
  - the cells, in a `VisibilityCellComplex`.
- **The cells:** `VisibilityCellComplex_<P, S>` (`visibility_cell_complex.h`) is created by the query when the run
  starts, because the arithmetic and the Plücker family are only chosen inside `runExactQuery`. It owns:
  - the query's `PluckerPolytopeComplex` (the polyhedron and the cells, not copies);
  - the event registry;
  - the line measure, and the shadow extraction's per-cell inputs.
- **The debugger and the timeout:** the result owns its `HelperVisualDebugger` (`enableDebugger()`), or uses the
  caller's (`attachDebugger`). `getTimeout()` is the debugger's when there is one, else the result's own, so a query
  can be stopped without a debugger.
- **Requests:** `VisibilityExactQueryConfiguration::postProcessing` is a combination of:
  - `SHADOW_DISCONTINUITIES`;
  - `FORM_FACTOR`;
  - `LIGHTING`;
  - `DISCONTINUITY_MESH` and `AMBIENT_OCCLUSION`: reserved, they only keep the cells.

  `isRequested` also honours the deprecated fields `computeShadowDiscontinuities`, `computeVisibilityMeasure` and
  `splitTree`; the last still gets a copy of the result's tree.
- **Cells in the complex:** every cell alive in the query is in the complex, with a status (`PluckerPolytope::
  getCellStatus`: WORKING, VISIBLE, UNDECIDED) and a slot (`getComplexIndex`).
  - The aperture finder appends both children at each split. `releasePolytope` removes them once the recursion
    returns, unless the cell was kept.
  - `keepCell` (called from `addVisibleCell` and `onCellUndecided`, only when a post-processing needs cells) marks the
    verdict.
  - `finish()` at the end of the query deletes the WORKING cells. Without requests, the result holds no cell.
- **Frozen readings:** the polyhedron's incidences keep changing after a cell's verdict (new hyperplanes, merged
  ones), so the same cell read at the end can get facets it never had in the search. When a cell is kept, two
  readings are frozen with it:
  - the measured facets (`PluckerPolytope::getKeptFacets`);
  - the extraction's input (`ShadowDiscontinuityExtractor::CellInput`, from the static `gatherCell`).

  Without the frozen facets, one hand AF cell went from 17 to 19 facets and the form factor lost 1e-5.

  Only **indices and sides** are frozen. The planes are read back from the polyhedron, which never changes a
  hyperplane once added: `movePoint` moves vertices only, and `resize` is unused.
  - `PluckerPolytope::KeptFacet` holds an index and a sign; `makeCellFacet` rebuilds the facet bit for bit.
  - `CellInput` holds the facet indices and signs, in registry order, and the candidates as flat hyperplane
    indices. `addCell` rebuilds the facets and event planes through a per-extractor cache (`getPlane`).
  - `finish()` releases what only the search read from the kept cells (`releaseSearchData`): cached facets and
    representative line, silhouettes, processed edges, live traces.
  - Hand, `eq_check` configuration (measure, shadows, tree, both solvers): the copies were about 60% of the heap at
    the end of the query (copied facets 41–50 MB, hyperplanes copied per candidate 9–11 MB). Peak memory went from
    169 MB at `e08b47d` to 72 MB, against 57 MB before the refactor; the time is unchanged (33–35 s).
- **Phase 2:**
  - (a) `computeShadowDiscontinuities(arcs)`: a new extractor replays the inputs in verdict order (`addCell`). It
    returns whether the result is complete; after a timeout it returns the arcs of the cells found visible so far.
    `addToDebugger(arcs)` draws them.
  - (c) lighting through `getSplitTree()`.
  - (e) `computeFormFactor(visible, undecided)`: the sum of the kept cells' measures over the total, in percent. It
    is refused unless the result is complete.
- **Debug only, during Phase 1:**
  - the search history (removed edges and triangles, sampling lines, stabbing lines, touch counts, timings);
  - the running measure: subtracted only when a debugger is attached; it feeds the convergence plot;
  - the live arcs: an extractor exists only when `shadowMonitor` is set; it runs `addCell` on the same inputs.
- **Checks:** scratch equivalence against c5bae2f. Arcs, measure, tree and lighting were bit-identical on the
  triangle (3 light kinds), occlusion fusion (3 light kinds), the hand and cracked cubes, both solvers. One exception:
  the triangle's AF arcs, whose endpoints moved by about 2e-8. Phase 2 replays against the final registry (pieces of
  an edge registered after the cell joined its ranges); the AF arcs now equal the SEQ arcs.
  - Kept cells = the tree's VISIBLE and UNDECIDED leaves, in every case.
  - ASan clean, including timeouts; only the convex hull builder's existing leak remains.
  - Phase 2 run twice on one result gives the same output.

## 2. Plücker space

### 2.1 Points, hyperplanes, the quadric

- `math_plucker_6.h`: an oriented line is a point (d, m) of the 5D oriented projective space: direction d, moment m.
  Built from two points a, b: `MathPlucker6(a, b)`.
- The **Klein / permuted inner product** `d1·m2 + m1·d2`: its sign says on which side line 1 passes line 2; zero means
  they meet (or are parallel). It is linear in each argument, so an edge E of an occluder is a **hyperplane** of the
  space, and "lines passing E on one side" is a half space.
- Real lines are the points of the **Plücker quadric** `d·m = 0`. Vertices of cells are generally *not* on it (they
  are imaginary lines); the real lines of a cell are found where its edges cross the quadric (the **extremal stabbing
  lines**, ESL).
- `MathGeometry::getProjectionOnQuadric` brings a point back to the quadric (double).

### 2.2 Line families (point and directional lights)

- `math_plucker_parallel_6.h`: rays of a directional light (fixed direction).
- **Directional light convention** (`VisibilityLightGeometry`, `VisibilityExactQuery_::prepareDirectionalLight`): the
  light is its center c alone. The rays run along d = −c/|c| (from the light toward the origin; no configuration
  field, no center-to-center axis), and the light polygon is the receiver (enlarged when asked) projected along d
  onto the light plane (through c, normal d): source and receiver have the same size, so the shadow is never cut by
  the light. The query sets that plane on the source itself (a nearly grazing receiver makes the projection a
  sliver whose vertex plane is lost). A receiver the rays graze (|n·d| ≤ 1e-9) or wholly behind the light plane:
  HIDDEN at once, with a one-leaf hidden tree. `mLightDirection` carries d (`getRayAxis`: d for the directional
  light, the center-to-center `mSourceAxis` for the others).
- `math_plucker_perspective_6.h`: rays of a point light (through a fixed point).
- Every value of these families is a real line. Their cells are 2D (on a "screen"), not 4D.
- `math_plucker_traits.h`, `MathPluckerCellTraits<P>`: `cAllLinesReal`, `cCommonFacetsForEdge` (3 in the general
  space, 1 in a family), `cPerspectiveScreen`. Much code branches on `if constexpr (cAllLinesReal)`. **Trap:**
  `convert<MathPlucker6d>` does not exist for the family types (link error); guard such code with that trait.

### 2.3 Polytopes, polyhedron, builder, splitter

- `plucker_polyhedron.h`, `PluckerPolyhedron<P>`: the global store of every point (vertex) and hyperplane, with each
  vertex's **facet description** (the hyperplanes it lies on), its normalization and its side of the quadric.
- `plucker_polytope.h`, `PluckerPolytope<P>`: a cell, the **convex hull of its vertices** (dimension 5 in the space of
  all lines), kept as a **skeleton only**: vertex indices and edges (pairs of vertices). Facets are implicit, from the
  facet descriptions.
  - `getCellFacets(polyhedron, tol, facets, flat)`: the hyperplanes of the hull of the vertices, each with the side
    the cell lies on (`sign` 1: the cell is where the plane is negative). An overload takes candidate hyperplanes
    (every registered edge the cell lies behind). These facets bound a **superset** of the cell's real lines.
  - `computeEdgesIntersectingQuadric`, `containsRealLines`, `computeExtremalStabbingLines` (every crossing of an
    edge with the quadric, unfiltered: the witnesses and the representative line are built on them). When no edge
    crosses it, the segments between the other pairs of vertices stand in: their lines are real, not extremal.
  - `getExtremalStabbingLinesBackTo3D(lines, polygon0, polygon1)`, what `extractStabbingLines` draws: only the ESL
    that cross both query planes inside both polygons (tolerance 1e-6 of the polygon size). A crossing that lies in
    the plane of a polygon (it meets the lines of all its edges) or crosses it outside is no line from the source to
    the receiver. The segments joining two ESL of one edge, once drawn in the planes of the source and the receiver
    as if they were ESL, are gone (41d1e8e).
  - caches the representative line, the facets, and the shadow traces of the cell.
- `plucker_polytope_builder.h`: the **minimal initial polytope** of all lines through the two sources (Charneau,
  Aveneau, Fuchs 2007). Registers the source edges in the event registry (light = polygon 0, receiver = polygon 1).
  - `addHullFacets`: the source edges give some of the facets of the hull only. The others are found by the double
    description method, in the arithmetic of the solver (in double, on the exact lines when a sign is in doubt), and added to the polyhedron and to the descriptions. They stand
    for no edge of the scene: the registry does not know them, and the shadow discontinuities skip them.
  - Two triangles: 9 vertices and 36 edges. The four lines joining the ends of two skew edges are a tetrahedron, six
    edges; when the two edges are in one plane it is flat, and its two diagonals are no edges.
  - A source that is a point or a segment gives a cell of lower dimension: `PluckerPolyhedron::getCommonFacetsForEdge`.
- `plucker_polytope_splitter.h`, `PluckerPolytopeSplitter::split`: splits a skeleton by a hyperplane, using the
  vertices' signs: new vertices where edges cross, new edges from the **combinatorial facet descriptions**
  (`findHullEdges`): two vertices of the cut are joined when no third one is on all the hyperplanes they share. The
  descriptions are read as bit sets, and no geometry is asked but in double, when there is a third one: the vertices of
  one segment (within 1e-8) are joined one after the other, as a corner can be held by several vertices
  (`areNeighboursOnSegment`). A side thinner than the tolerance is merged into the
  hyperplane, and the cell is then not cut. Returns ON_BOTH_SIDES, or the side the whole cell lies on.
- `plucker_polytope_lattice_check.h`, `PluckerPolytopeLatticeChecker`: with the environment variable
  `VISILIB_CHECK_LATTICE`, measures how often the skeletons differ from what the full face lattice would give: missing
  and spurious edges, cells wrongly taken for cells without a real line, vertices the region of the splitting
  hyperplanes has and the cell does not (section 9 for its use, section 10 for what it found). It only reads the cells.
- `plucker_polytope_complex.h`: the root polytope and the polyhedron.

### 2.4 Normalization and the representative line

- `math_plucker_normalization.h`: none, unit hypersphere (sqrt), or **chart** (`d·n = 1`, rational, exact for
  rational arithmetics; hyperplanes scaled by a power of two).
- `MathGeometry::representativeLine` (`math_geometry.h`): a line standing for the cell. First the gravity centre
  of the vertices projected on the quadric; with `optimisedRepresentativeLine` (default true), when it is not
  inside, a search for a point of the quadric as far as possible from the facets. The search is local and may stop
  outside a cell that holds lines: the last resort is the crossing of the quadric by the segment from the gravity centre
  to a point of the cell on its other side, inside by convexity (`findLineTowardsFarSide`; refused under
  `cGrazingMargin`). A cell without such a point only touches the quadric. Such a line (`constructed`) may be of a small
  family of the lines of the cell: the sequential solver does not classify a cell from it (tried: it hid visible lines in
  `SolverCellFamiliesTest` and `AmbientOcclusionBakeTest`), and a leaf it finds hidden is first given to
  `findLeafWitness`. Reports `insideCell`, `boundary`,
  `margin` ("Thinnest cell" statistic: `WORST_ACCEPTED_MARGIN`).

## 3. Silhouettes

`silhouette_processor.h`, `SilhouetteProcessor::extractSilhouette`:

- the **shaft** (`GeometryConvexHull`, the convex hull of the two sources): faces outside it are dropped
  (`MathGeometry::isEdgePotentiallyInsideShaft`);
- with `silhouetteOptimization`, only **potential silhouette edges** are kept: `isPotentialSilhouetteEdgeInternal`.
  For each source not cut by the planes of the two faces, if the source sees both faces on the same side, the edge is
  no silhouette. When both sources straddle a plane, a fallback decides (the sign of `plane.d` at the origin, then
  convexity): a heuristic from the original code, worth suspecting.
- a cache of that answer per edge (`mPotentialSilhouetteEdgeCache`), keyed by the **pair of faces**. (It used to be
  keyed by the sum of the two face addresses: edges with the same index sum collided. Fixed in 47c36e4.)
- a query of a large scene meets tens of thousands of faces and silhouettes (San Miguel: 60 000 faces, 20 000 lines), so
  what is looked up per face or per edge is in a `HelperIndexTable` (`helper_index_table.h`, one flat array): what is
  known of a face, that cache, the clipped faces, the cells of the line table, the vertices of the chains.
- `silhouette.h`: a `Silhouette` is a connected patch of faces with its edges, on two levels. The **pieces**
  (`SilhouetteMeshEdge`, `getMeshEdges`) are the edges of the mesh faces: face, edge index, the faces of the occluder
  (`mFaces`), their line and orientation, and the edge they belong to. The **edges** (`SilhouetteEdge`, `getEdges`)
  are the candidates of the CSG: their pieces, hyperplane index and sign, active/processed flags. Whatever reads the
  mesh (faces, neighbours, the (face, edge) keys of the orderings and caches) reads the pieces.
- **Simplification** (`VisibilityExactQuery_::simplifySilhouettes`, after `extractAllSilhouettes`, before
  `SilhouetteContainer::prepare`; `silhouette_line_table.h`, `SilhouetteLineTable`, one per query):
  - every piece of every silhouette of the query gets its **line**: the pieces whose hyperplanes are proportional
    (`MathPredicates::getProportionality`, the query's tolerance) share one, whatever their occluder. The candidates
    come from a hash of the unit direction and of the point nearest the origin, in cells four times the largest
    difference the test accepts (`reset`); a key near a cell boundary probes the neighbour cell, and the direction is
    probed both ways, so no pair the test accepts is missed (`MathIncidenceTest` checks it on random lines);
  - first, the **chains** (`silhouette_edge_chains.h`, `SilhouetteEdgeChains`, per silhouette): pieces following
    each other through a shared vertex (named by its address in the mesh), all within δ of the line through the
    chain's ends, are one segment for the table. δ = `edgeChainTolerance` · R, with R the largest norm of the piece
    vertices. The default (−1) is 8 `FLT_EPSILON`, the rounding of the float vertices, in `DOUBLE` only; the other
    precisions get no chain unless the tolerance is set. The test is against the line of the whole chain, not the last
    piece, so a fine tessellation of a curve does not drift into one line; a fold back or a vertex where two pieces
    could join stops the chain. Why: a straight side cut into pieces and rounded to float (SINGLE_TRIANGLE_04, the
    split of large polygons) puts every piece on its own line, 1e-8 to 4e-7 apart, which the exact test (1e-11)
    keeps apart: 24 pieces gave 16 to 19 lines instead of 3. Not exact: the inner vertices of a chain may be up to δ
    off its hyperplane, while the faces the representative lines are tested against stay where they are;
  - within a silhouette, the pieces on one line with one orientation are **one edge**
    (`Silhouette::mergeCollinearEdges`); the other way, another edge (an edge is one side of one hyperplane, as
    `isOccluded` reads it);
  - a line gets its hyperplane once, from its first segment (a chain: its ends), when a piece first needs it (`getLineHyperplane`, `createLineHyperplane`:
    `PluckerPolyhedron::addSplittingHyperplane`, input line on the grid, SoS perturbation). The diagonals of the
    outlines of the sequential solver go through the same table (`getSegmentHyperplane`, no input line). This
    replaced `PluckerPolyhedron::addHyperplane`, which scanned every hyperplane added before for a proportional one;
    a debug build asserts in `addSplittingHyperplane` that no two splitting hyperplanes carry one line;
  - the aperture finder splits with an edge when any of its pieces crosses the cell and is not useless for it
    (`isEdgeUselessForCell`, per piece); the hyperplane, the split tree and the logs take the first piece. The
    occluder ordering ranks an edge as its best ranked piece. The sequential solver walks the pieces, grouped by face
    (the three planes of a face in a row): a piece useless for a cell may have a collinear piece that is not, so a
    hyperplane is not skipped for having been used already in the pass. It is skipped per cell instead: a cell whose
    ancestors were split by that hyperplane lies on one side of it (`PluckerPolytope::getSplitPlaneSide`, the planes
    and sides of the splits kept by `inheritSplitPlanes`), so both solvers take that side without running the split
    (the aperture finder then marks the edge processed, the sequential solver tries the face shadow, as after a split
    that cuts nothing). On SINGLE_TRIANGLE_04 in the shadow mode, 38 of 44 attempts were such. The history also
    answers first in `MathPredicates::getRelativePosition` (polytope overload, given the plane index), so every
    predicate agrees with the skips. Without it, a vertex made by a later split at a degenerate point (exactly on the
    hyperplane, without it in its facet description) gets a symbolic (SoS) side that can contradict the history:
    `SolverCellFamiliesTest` (GMP_RATIONAL) lost 656 visible lines to a cell whose outline plane was skipped, then
    ignored after the pass (`skipStraddleScan`). A cell lying flat in the hyperplane answers its side, not
    `ON_BOUNDARY` (2026-12-27; findings in `plans/plan_split_skip.md`). All of this in the exact arithmetics only
    (`MathPredicates::getSplitHistorySide`, `MathIsExact`): in DOUBLE the computed signs decide as before, the splits
    run and only the counting changed. With the history in DOUBLE, the breakfast room (every 40th patch) flipped 4
    grazing sides, 3 of them away from the GMP_RATIONAL answer, and 3 queries that took 6–19 s went past 30 s;
  - "Splits" (`POLYTOPE_SPLIT_COUNT`) counts the cuts only (2026-12-26; it counted every split run before):
    `SPLIT_PLANE_SKIPPED_COUNT` the splits skipped as above, `SPLIT_MISSED_COUNT` those run that cut nothing;
  - statistics: `SILHOUETTE_PIECE_COUNT`, `SILHOUETTE_MERGED_EDGE_COUNT`, `SILHOUETTE_LINE_COUNT`,
    `SILHOUETTE_CHAINED_PIECE_COUNT`.
  - measured (2026-12-23): `VisibilityTest` fails the same non-`LEDA_REAL` configurations as before. On the breakfast
    room (`bugs/scene__model_breakfast_room...sil0`, every 40th patch, 10840 sides), the trees are the same, one side
    that timed out at 30 s completes, and the time is 5% lower (the scan of `addHyperplane` gone). No silhouette
    there has two pieces on one line the same way: a line holds the edge shared by two triangles, once each way, so
    the merge within a silhouette pays only on subdivided sides (T-junctions).
- **The prepared scene** (`GeometryOccluderSet::prepare`, built once and then only read, so queries of several
  threads share one set): the connected faces of every occluder (eager), the extent, a face BVH
  (`geometry_face_bvh.h`, `GeometryFaceBvh`: median split, float boxes, each box with the largest edge half-length of
  its faces; from 131072 faces its halves are built by up to 8 threads, the same tree) and, with `EMBREE`, one Embree 4 scene of all the faces (`geometry_face_embree.h`, one geometry per
  occluder, a filter that rejects every hit to collect them all). The integer predicates snap the set per query
  (`setGrid`): with a valid grid the BVH is not used (its boxes are of the unsnapped faces), and such queries must not
  share a set.
  - **Shaft filter**: `extractAllSilhouettes` seeds the extraction with `collectInShaft(hull planes)`: a node is
    dropped only if its box lies, for some plane, farther behind it than its largest edge half-length, so every face
    `isEdgePotentiallyInsideShaft` would accept is a candidate (the sphere test is conservative: an edge outside the
    box of the two polygons can pass it near an acute corner, so a box filter would change the answers). A silhouette
    is made only with its first face inside the shaft (each face outside used to make an empty one, and
    `addSilhouette` searched the list: quadratic).
  - **Faces of a query** (`silhouette_face_table.h`, `SilhouetteFaceTable`, one per occluder in
    `VisibilityExactQuery_::mFaceTables`): the shared faces, with the faces the query clipped in their place (a fan of
    triangles, the first one at the face's index, the others after the last face, `getOrigin` naming the face they
    come from) and the faces it left out (`skip`; a link to one reads as -1, `getNeighbour`). Every reader goes
    through it; `SilhouetteMeshEdge::mFaces` is where the solvers find an edge's neighbour (`isFlatEdge`), no more pointer
    arithmetic on one array.
- `silhouette_container.h`: ray / **beam capsule** casts against the silhouettes (`isOccluded`). On a prepared set
  (`setOccluders`) a cast is answered by the shared BVH (capsules: the axis segment grown by the larger radius; thin
  rays: by Embree when `useEmbree` and available), the faces found that are no face of a silhouette of the query left
  out, and the hits ordered as the visit of every silhouette face gives them (thin: per silhouette the first of its
  faces in `getSilhouetteFaces` order; capsule: all; by silhouette, then position). A thin ray's test
  (`hitsTriangle`) is that of the whole line: the line is cut to the box of the silhouette faces before the cast.
  Nothing is built per query (the per-query Embree container, `silhouette_container_embree.h`, is gone; it also kept
  only 16 hits).
- `VisibilitySolver::isFlatEdge`: an edge between coplanar faces (a triangulation diagonal) is a silhouette for no
  viewpoint; registered with `mFlat`, never an event.

## 4. Solvers

All derive from `VisibilitySolver<P, S>` (`visibility_solver.h`). Both exact solvers build the same kind of
arrangement: the initial cell is cut by the hyperplanes of silhouette edges; a cell is **hidden** when every line of
it crosses an occluder, **visible** when it is a leaf (no silhouette edge crosses it) whose lines are free.

### 4.1 Aperture finder (default for `areVisible`)

`visibility_aperture_finder.h`, `resolveInternal(cell, occluders, lines, depth)`, a DFS:

1. edges of the cell crossing the quadric; no real line → HIDDEN;
2. `collectAllOccluders`: cast the representative line (and a beam capsule around it,
   `computeOccluderSearchBeam`) to find the silhouettes the cell may need. 0 = the ray is free (VISIBLE noted),
   -1 = no usable line (in shadow mode the cell is split further by all silhouettes);
3. `isCellBelowMinimumAperture` (only with `exactMinimumAperture`; after the ray cast, so a free ray still counts);
4. `isOccluded`: every line of the cell blocked by the collected silhouettes → HIDDEN;
5. loop on `findNextEdge` (active edges of the silhouettes, in the ordering of section 5): an edge whose hyperplane
   does not cross the cell, or is rejected by the Fig. 3 test (section 5.3), is set aside; the first one that
   splits gives two children, searched recursively (occluders reused on the side of the line);
6. no edge left: a leaf; `validateLeafPolytope` (representative line inside the cell and both polygons, cast in the
   full scene) certifies it; visible leaves go to `addVisibleCell` (shadows) and `extractStabbingLines`.
   - when the representative line is no witness, `findLeafWitness` tries lines built from the ESL of the cell (sum,
     sum pulled to each, pairwise sums), projected, strictly inside the facets. Without this, thin visible leaves
     were silently dropped (c307d43).

### 4.2 Sequential solver

`visibility_sequential_solver.h`, `resolve()`: occluders one at a time (in the ordering), CSG-subtracting each from
the set of cells:

- `FaceShadow` / `cellAgainstFace`: a cell strictly inside the three edge planes of a triangle is wholly blocked by it
  (FACE_BLOCKS), strictly outside one is untouched (FACE_AVOIDS);
- the occluders are silhouette patches (`buildOccluderCandidates`, one candidate per `Silhouette`, keyed by its index
  in the query's list), never whole geometries: a pass subtracts one patch;
- `isBlockedBySilhouette`: the representative line cast against the faces of the patch only
  (`getSilhouetteFaces()`). A patch is bounded by every edge a query line can cross between it and the rest of its
  mesh (potential silhouette edges, border edges), all in its pass, so the lines of a split cell that can be moved
  into one another all meet it, or all miss it. Another patch of the same geometry is not cut into the cell yet and
  would answer wrongly;
- `SilhouetteOutline` / `getOutlinePosition` / `splitWithOutline`: the line cast answers for its own family of lines,
  and a cell (a polytope cut by the quadric) can hold several, that no line of the cell joins. Before the cell is
  dropped as blocked, the outline of the patch (the closed loops of the edges its faces walk one way only; the
  edges of the silhouette may leave gaps, outside of the shaft) must agree. A cell on the same side of every edge of
  a loop has it wound around its lines: all blocked, proved. Otherwise the cell is cut by diagonals of the loop, until
  the triangles of a fan are each crossed by all its lines or by none: a winding number that is not zero proves the
  cell blocked, zero proves nothing (a line can cross a patch twice, in opposite ways) and leaves the answer to the line cast.
  The vertices within 1e-6 of a side of the outline are left out (the subdivided sides, rounded to floats); only those exactly on
  it for the exact arithmetics. The diagonals are not registered as occluder edges: they give no discontinuity. Not
  used for a directional or a point light, whose cells are convex sets of lines;
- a line cast from within 1e-6 of the boundary of its cell (`MathGeometry::cGrazingMargin`) may hit, in floats, a face the
  cell only touches: such a hit yields to the outline, and in `validateLeafPolytope` to a leaf witness that sees;
- `splitWithAllSilhouetteEdges` / `treatIntersectedPolytopes`: the cells the occluder intersects are split by its
  edges; children blocked or empty are dropped (`earlyBlocked`), a pass that blocked nothing is reverted;
- at the end, each surviving cell is checked with `validateLeafPolytope` against the full scene, then
  `addVisibleCell`.
- `largeOccluders` (this solver only): `visibility_large_occluders.h`, Charneau et al. 2007 §3.2.1. The convex
  coplanar pieces of each geometry are only the proof of hiding (`isHiddenFrom`); a piece whose faces all lie in one
  silhouette patch (`patchOf`) credits that patch. The patches hiding the most edges are marked `large`, taken first
  (in the order chosen), and the edges they hide are skipped in the other candidates. No synthetic occluder.

### 4.3 Monte Carlo

`visibility_aggressive_solver.h`: random lines; the count comes from `minimumNormalizedApertureSize` and
`confidenceValue`. Aggressive, not exact; traces no shadow arc.

## 5. Accelerations and filters

### 5.1 Orderings

`visibility_occluder_ordering.h`: GEOMETRY_ID, LIGHT_DISTANCE, BEAM_AXIS, APPARENT_SIZE, RANDOM (seeded),
RAY_SAMPLING, or a caller's (`customOccluderOrdering`). They order the silhouette patches and their faces (the edges
of a face stay together); the answer must not depend on them, only the work. The library starts on GEOMETRY_ID, the demo
on RANDOM (and `visilibBench`, which reads the defaults of the demo). The aperture finder follows them in
`findNextEdge` (static `mEdgeOrder`): a cell reads it from where its parent stopped, the edges before being in use (reading it
from the start at each edge took most of the time of long queries, until 2026-12-31).

- RAY_SAMPLING counts the sample rays per patch (`VisibilitySampleRays`, hits mapped to patches through
  `findSilhouette`). The sequential solver picks the patch hit by the most live rays (`nextOccluder`), and adds the
  representative lines of the surviving cells after each pass.
- In the aperture finder it is per cell (`findNextCellEdge`): each cell holds its rays (`CellRay`), classified at
  each split (on the hyperplane: both children); the next edge is the first active one of the patch hit by the most
  rays of the cell, else the static order. A cell whose representative line is blocked adds it as a ray
  (`Ordering rays added`). Point and directional lights keep the static order.

### 5.2 Minimum aperture (`exactMinimumAperture`, off by default)

`MathGeometry::cellDiameter` (largest distance between unit 6D vertices) as a filter, then `cellInradius`: the
Chebyshev centre by a small dense simplex (`math_linear_program.h`, Bland's rule) on the chart through the centroid.
Threshold `sqrt(minimumNormalizedApertureSize) × diameter(initial cell)`. A small cell is treated as hidden (an
optimization; a ray that already went through still answers visible).

### 5.3 Useless edge rejection (`rejectUselessEdges`, default true; area light only)

Charneau et al. 2007, Fig. 3: `MathGeometry::isEdgeRejectedByCell`. The generators of an edge (lines from the source
and receiver vertices through its endpoints) all beyond one facet of the cell → no line of the cell meets the segment,
the edge does not split it (`EDGE_CELL_REJECTED_COUNT`). `isEdgeInsidePolytope` is the older, weaker test still run
first. Known cost: some arcs on SINGLE_TRIANGLE_03/04 with silhouettes on (accepted; not the collinear grouping
fixed in d1d6314, which was another loss of arcs the rejection exposed).

## 6. Robustness

- `math_arithmetic.h`: tolerances per scalar type (`MathArithmetic<S>::Tolerance()`), float/double/LEDA real/GMP
  float/GMP rational/MPFR.
- `math_lazy.h` (`MathLazy<Traits>`): values decided by double intervals, then MPFI, then the underlying arithmetic (a
  DAG of expressions, pruned once that value is computed). Three instances, each a precision type:
  - `MathLazyRational` (`LAZY_RATIONAL`, `math_lazy_rational.h` includes it): GMP rational, exact, so the answers are
    those of `GMP_RATIONAL` and a pruned node's intervals are tightened around its value;
  - `MathLazyGmpFloat` (`LAZY_GMP_FLOAT`) and `MathLazyMpfr` (`LAZY_MPFR`): the fallback replays the same operations
    at the default precision (`configureArithmeticPrecision`), so the value is bit for bit the eager float; they keep
    the float's tolerance, are not exact (`MathIsExact` false, no SoS) and take a square root (a `SQRT` node). An
    interval decision gives the sign of the real value, the eager float that of its rounded value: they can differ
    only when the rounding error exceeds the distance to the threshold while the double interval excludes it — not
    seen in practice, not a theorem. A pruned float node keeps its double interval (it encloses the real value, not
    the float). `MathLazyGmpFloatTest`/`MathLazyMpfrTest` check bit-for-bit agreement on random DAGs;
    `LazyFloatAgreementTest` compares the answers on VisibilityTest configurations (not in the VisibilityTest matrix).
  - One thread-local `MathLazyStatistics` for all three feeds the `LAZY_*_COUNT` collectors.
  - A comparison decided by MPFI narrows both nodes' double intervals to their MPFI ones: a value out of a cancellation
    is wider in double than itself, and without it everything built on it stays undecidable in double (the
    `1 / (|o1| + |o2|)` of `MathGeometry::interpolate` was unbounded, and so every vertex split from it).
    `to_double` takes the middle of the double interval only when it is narrow (1e-12 relative), the MPFI middle
    otherwise (that of [-w, w] is 0, whatever the value).
  - Measured on model_cone (2026-12-20): LAZY_RATIONAL 36 s where GMP_RATIONAL times out at 60 s; the lazy floats
    are about 2-3x slower than eager (LAZY_GMP_FLOAT 2.1 s vs 0.7 s). A lazy node (~65 ns) already costs more than the
    665-bit mpf operation it defers (~48 ns): the lazy floats cannot win, they are kept as an opt-in.
- `math_integer_predicates.h`: occluders and sources snapped to an integer grid; exact predicates on 128-bit integers
  between input lines.
- `math_sos.h`: Simulation of Simplicity (Edelsbrunner–Mücke) for the CSG in exact arithmetic: each hyperplane gets a
  symbolic perturbation `h + εu`; ties of signs are broken by the ε-series; `MathSignFilter` filters in double. A vertex
  stores its leading term, and the edge and the hyperplane it is the crossing of: the higher terms are computed from them when a tie asks
  (`PluckerPolyhedron::getSymbolicTerm`), exact at any order. Six orders tell a tie from an incidence for good (`MathSoS::cOrder`).
- `math_predicates.h`, `MathGeometry` (`math_geometry.h`, the largest file): incidence, side tests, watertight
  ray–triangle, beam capsule, back to 3D (`getBackTo3D`), cell measures.
- Mutual clipping of the two query polygons (`createInitialPolygons`, `visibility_exact_query.h`): each polygon is
  clipped to the front of the other's plane.
  - The guard band is `GuardBandClipping` (1e-12 in double). When a polygon actually crosses the other's plane, the
    band is 1e-4 of that polygon's size instead.
  - Before 2026-12-18, a light crossing a receiver's plane kept an edge 1e-12 above it. Lines through that edge lie
    in the receiver plane to about 1e-11, and their crossing points with it (the arc endpoints, from
    `ShadowDiscontinuityArc::getPoint`) were lost.
  - The symptom was VE arcs running from the receiver to the light: 146 of the 1108 arcs of the `degenerate_spike`
    scene bake (`test/test_cases/bugs/scene__degenerate_spike__ext1__gnd0.json`).
  - The sliver left out sees the other polygon at grazing angles, so its share of the light is negligible.

## 7. Shadow discontinuities

Pipeline: the solver runs without early stop. Every certified visible cell goes to
`VisibilityExactQuery_::addVisibleCell` → `ShadowDiscontinuityExtractor::gatherCell`
(`shadow_discontinuity_extractor.h`), which reads the live cell into a `CellInput` kept by the result. Phase 2
(`VisibilityQueryResult::computeShadowDiscontinuities`) replays the inputs (`addCell`), and `getArcs` joins the
ranges (section 1.1).

- `visibility_event_registry.h`: maps hyperplane indices to **features** (3D edges: LIGHT_EDGE, RECEIVER_EDGE,
  OCCLUDER_EDGE, with flat flag and face normals); collinear edges grouped; for directional/point lights, grouped by
  their projection. Collinearity (`isCollinear`): the four endpoints against the line through the two farthest apart,
  1e-6 relative to that span. The pieces of one straight edge are off by float rounding: a split group lets a piece's
  hyperplane clip its neighbours' events by that rounding, and their arcs are lost (a test relative to one short
  piece made the groups depend on the registration order, hence on the ordering and the rejection).
- Candidates: every subset of `cCommonFacetsForEdge` facets at each vertex of the cell. Each is read
  (`addEvent` → `addSegmentEvent`) as:
  - an edge of the receiver: no event;
  - two edges sharing a real vertex: **VE** (VE_LIGHT_VERTEX, VE_OCCLUDER_VERTEX), the pencil through the vertex
    over the third edge;
  - three pairwise skew edges: **EEE**, the transversals (a regulus; trace is a conic);
  - exactly one coplanar pair with no common vertex: **EE_COPLANAR** (`addCoplanarEvent`), the pencil of the plane
    of the pair through the point where the third edge crosses it (the walls of a crack); skipped when that plane is
    the plane of an occluder face. Coplanarity tolerance is 1e-6 relative (float input);
  - directional / point light: DIRECTIONAL, POINT_LIGHT (one edge).
- `shadow_event_family.h`, `ShadowEventFamily`: the event as a one-parameter family L(t), t in [0, 1]
  (`buildVertexPencil`, `buildTransversals`, `buildDirectional`); `getFreeIntervals` cuts [0,1] at the roots of the
  Klein polynomials of the cell facets, of the orientation and of the support segments, and keeps the pieces whose
  midpoint `isFree` (inside every facet, meeting the support segments).
- Ranges are gathered per event key across cells and joined; `traceArc` maps them to the receiver plane (SEGMENT or
  CONIC). **Consequence:** an event appears only if some visible cell has it on a vertex; anything that loses visible
  cells (dropped leaves, missing silhouette edges) loses arcs, often asymmetrically.
- Classification (`shadow_containment.h`, Teller's containment function): INTERNAL (penumbra) or UMBRA_BOUNDARY,
  INDETERMINATE, UNCLASSIFIED (light-vertex VE and EE_COPLANAR are left unclassified).
- `shadow_receiver.h`: the enlarged receiver; `shadow_discontinuity_monitor.h`: live traces readable from another
  thread (cells keep their traces, `PluckerPolytope::getShadowTraces`).
- Demo display: `demo/demo_helper.h` `isShown` groups EE_COPLANAR with EEE, every other kind with VE.

### 7.1 Visibility measure (`computeVisibilityMeasure`, off by default; the demo sets it in shadow mode)

- The visible share of the lines from the light to the receiver, under the line measure
  dG = cos θ0 cos θ1 / r² dA0 dA1 (the form-factor kernel): visible form factor over unoccluded form factor.
  Point light: solid angle; directional light: area on the receiver. Segment lights are not measured.
- `visibility_line_measure.h`, `VisibilityLineMeasure`. It starts from the measure of the initial cell and subtracts
  each cell when a solver drops it: `VisibilityExactQuery::onCellHidden` / `onCellUndecided`, called at every place
  the aperture finder and the sequential solver conclude HIDDEN or delete a blocked cell (and at the leaf validation:
  0 hidden, -1 undecided). It is published to the debugger after each subtraction (live, decreasing). This running
  value is debug only. The result's value is Phase 2 (`VisibilityQueryResult::computeFormFactor`): the sum of the
  kept visible cells, measured with their frozen facets (section 1.1).
- One cell: a line x0→x1 is (x1−x0, x0×x1), and a facet (D, L, sign) holds it when sign·((x1−x0)·L + (x0×x1)·D) < 0.
  With one endpoint fixed the constraint is affine in the other, so the slice of the cell through a quadrature point
  q is the other polygon clipped by half-planes (Sutherland–Hodgman), and its inner integral is exact (Lambert's
  contour formula). The outer integral is a fixed quadrature on the smaller polygon (`visibilityMeasureSamples`,
  default 256). The points are the same for every cell, so the slices partition exactly at each q: the only error is
  the quadrature of a continuous function.
- **The facets of a cell:** the vertex-tight facets (`getCellFacets` without candidates) bound more than the cell
  (planes that cut an ancestor leave every vertex strictly on one side); using them over-subtracts (+8% on the hand).
  The splitter records the split planes of the ancestors (`PluckerPolytope::getSplitPlanes`); the measure takes those,
  the facets of the initial cell and the cell's own as candidates. A candidate of sign 0 is ignored when its form
  vanishes on the whole polygon (an occluder edge parallel to a directional light holds every ray), else the cell is
  flat (measure 0).
- With the measure on, `isOccluded` is strict (as for the shadow discontinuities): the loose reading of the plain
  queries drops cells whose lines are visible (the aperture finder lost all 22% of occlusion fusion).
- Checks (scratch replay, brute force ray casting with the same weights): triangle 93.83% vs 93.87, occlusion fusion
  22.14 vs 22.24, hand 57.22 vs 57.24 (σ ≈ 0.1%); visible leaves + hidden + undecided = 100% to 1e-4 on both solvers.
  Cost: occlusion fusion AF 0.36 → 0.81 s, hand SEQ 7.4 → 9.9 s, hand AF 19.6 → 23 s.
- The Monte Carlo solver's sampling-line ratio is not the same measure for a directional light (96% vs 53% on the
  triangle, where brute force gives 53.5%).
- The half-space algebra (the forms with one endpoint fixed, Sutherland–Hodgman clip and split, Lambert's form
  factor) is in `math_line_halfspace.h`, `MathLineForms`, shared with the split tree.

### 7.2 Split tree and exact soft shadows (`splitTree`, Mora et al. 2012, lazyvisibility.pdf)

- `postProcessing` LIGHTING (or the deprecated `VisibilityExactQueryConfiguration::splitTree`, caller-owned, which
  gets a copy): the query records the history of its splits in the result (`VisibilityQueryResult::getSplitTree`). Root = the initial polytope; each ON_BOTH_SIDES split of the aperture finder or
  the sequential solver (`VisibilityExactQuery::onCellSplit`) makes the parent INTERNAL with its splitter (the unit
  hyperplane, as in `getCellFacets`, and the occluder edge) and two children: left = negative side (form < 0).
  Leaves get VISIBLE (`addVisibleCell`), HIDDEN (`onCellHidden`), UNDECIDED (`onCellUndecided`); `finish` turns the
  leaves dropped without a verdict into HIDDEN. Polytopes carry their node (`PluckerPolytope::getHistoryNode`).
- The sequential solver's revert (no new cell blocked by a face: the pieces go, the parent stays) calls
  `onSplitReverted` → `prune`: the subtree is removed and the node is a leaf again.
- Recorded only by the exact solvers without `detectApertureOnly`; `isOccluded` is strict while recording (as for
  the measure). The tree is invalid when the query failed or timed out.
- **Simplification** (`VisibilitySplitTree::simplify`, a pass on a finished tree): bottom up, a split goes when both sides
  hold one verdict, or when one side is a leaf and its hyperplane is redundant for the lines of the cell that reach the
  other verdicts below the sibling (the leaf's side is then found by the splits kept). The redundancy test is the value of
  a matrix game on the lines joining the vertices (`MathLinearProgram::maximizeMinimum`), which ignores the quadric: it
  may keep a useless split, never remove a useful one. The verdict of every line is kept, to 1e-9. An option,
  `removesEmptyLeaves`, also removes the cells the solver found without real lines (`onCellEmpty`, one bit in the file); off
  by default, see section 10. The scene bake does it on each tree before it is written ("Simplify the split trees", on by
  default, `sceneRendering.simplifyTrees`; not in the hash: a file may hold both kinds). `visilibBench simplify --config C --bake B --out FILE` does it on a whole bake and measures it
  (2026-12-31): nodes / 1.1 to 3.5 (/ 11.7 on four trees of the dandelion), nodes visited per point / 1.1 to 4.7, under 1% of
  the query time on the large cases, same images bit for bit. Checked against cddlib in `MathSplitTreeTest`. The light
  of a tree before and after may differ in the last digits of thin fragments (up to 6e-5 of an undecided share on the
  glasses): their areas agree to 5e-11, but the angles of `getFormFactor` round.
- From-point query (`queryFromPoint`): for a receiver point x the line s→x is affine in s
  (`MathLineForms::throughReceiverPoint`), so each node cuts the source polygon by a half-plane; the fragments that
  reach VISIBLE leaves are the part of the light seen from x. Iterative stack; ε = 1e-12·scale goes to the side the
  rest of the polygon is on. Point light: one line, one path. Directional: the line (axis, x×axis), for every point
  past the light plane (`isInBeam`: the light covers the receiver by construction).
- `light(x, n)`: visible / undecided / unoccluded form factor (area), cosθ/r² (point), cosθ (directional).
- Checks (scratch replay against brute-force ray casting at receiver points): triangle exact, hand max 0.59% (mean
  0.03%), occlusion fusion max 0.16% (200k samples); the integral over the receiver matches the analytical measure
  (hand 67.29 vs 67.27). ~0.5–2 µs per point. Unit test `MathSplitTreeTest`. Trees: triangle 93 nodes, occlusion
  fusion AF 4653 / SEQ 229, hand AF 11201 / SEQ 5315.
- Cost of recording (measure on in both): occlusion fusion AF 0.81 → 0.89 s, SEQ 0.059 → 0.065 s; hand SEQ 9.1 →
  10.4 s, hand AF 26.9 → 25.1 s (noise). Same arcs and measure with and without.
- Demo (shadow mode, "Soft shadow image" section): `demo/demo_raytracer.h` traces the current view (matrices captured
  in `display()`, inverted once per image) through a median-split BVH of the occluders plus the receiver polygon, lighting
  receiver hits with the tree; shadings irradiance (over the brightest unoccluded pixel) or visibility ratio. It runs
  in its own thread on copies (triangles, `shared_ptr` tree, camera). 400×400 in ~20 ms on the hand.
- The light and the receiver (kind, polygons, normals, light point, axis, `isInBeam`, unoccluded lighting) are
  `VisibilityLightGeometry` (`visibility_light_geometry.h`), held by the tree (`getLight()`) and shared with the
  Monte Carlo renderer.
- Monte Carlo method of the image ("Method" combo, "Samples per point"; no query needed): at each receiver hit, N
  stratified points of the source (√N×√N jittered strata; u picks the fan triangle by area), shadow rays through the
  BVH (any hit, occluders only); visible = exact unoccluded form factor × kernel-weighted free share (ratio estimator,
  kernel cosθx·cosθs/r²). Point / directional: one ray. Per-pixel `mt19937` seeded by the pixel (deterministic).
  ~10–30 M rays/s; 256 samples at 400×400: 0.2–0.7 s.
- Supersampling ("Rays per pixel", n×n on a regular grid of the pixel, both methods): a pixel sums its rays by what
  they met (surface shading, receiver visible / ratio / undecided, largest unoccluded); compose blends background,
  surfaces and receiver by coverage, the receiver gamma after its mean. Monte Carlo seeds each ray apart, so 16 rays
  per pixel also cut its noise ~4× (hand, 16 light samples: mean |diff| 0.0139 → 0.0039). Cost ∝ n².
- Exact vs Monte Carlo, visibility ratio per receiver pixel (`DemoRayTracer::getVisibilityRatios`, scratch
  render_check): triangle mean |diff| 0.0033 / 0.0012 / 0.00045 at 16 / 64 / 256 samples (1/√N), hand 0.014 /
  0.0053 / 0.0020, occlusion fusion SEQ tree 0.012 / 0.0045 / 0.0017 (max 0.032, means 0.23256 vs 0.23255).
- Split view (shadow and scene modes): the interactive view on the left, the image on the right at one pixel per
  pixel (its camera: the left view's modelview, the orthographic projection rebuilt for the right view at the same
  scale), a draggable border (`mSplit`). The "Ray tracing" menu beside Compute / Bake (embree, default, off) replaces
  the Render button and the floating image window: the image is traced again on its own after a settings change, a
  published query, the end of a bake, a resize, or the mouse released after the view moved
  (`zprTakeViewReleased`), never while a button is held or a query runs (`serveRenderRequest`).
- Ray casts (`demo/demo_ray_caster.*`): the image is traced by tiles of 8×8 pixels in phases (view rays of the tile,
  then the shadow rays of all its points), each phase one batch. Embree when built in (packets of the native width,
  8 with AVX2; margin 1e-5 of the scene, a view ray reaching past the receiver and the triangle checked against it
  in double, as the BVH decides), else the demo's BVH. Same image as before: the BVH in tiles is bit for bit, Embree
  0 differing pixels on the spike and the cubes-and-grid scenes (`agent_verification` RENDERCMP). Monte Carlo 256
  samples, 2×2 rays per pixel on centerplant: old renderer 6.5 s, BVH tiles 6.1 s, Embree ×1 2.2 s, Embree ×8
  1.8 s; on the flat grid of cubes-and-grid the BVH wins (1.9 s vs 4.3–5.1 s at 1024 samples).

### 7.3 Scene rendering (demo mode, `complete_scene.md`)

Exact direct light on every polygon of the scene of the lighting layout: one exact query per receiver side, baked to
disk, then ray traced. The demo's third mode ("Scene rendering"); buttons Bake / Stop bake and Compute (the image).
- **Receivers** (`demo/demo_scene_receivers.*`): `DemoSceneTriangles` gives the triangles one global order (mesh by
  mesh, face by face; bake, file and renderer all use it) and tells closed, outward-wound meshes (one-sided).
  `DemoReceiverGrouping`: per triangle, or planar patches (edge-adjacent by vertex index, same plane and side to a
  relative 1e-6 since the scene is turned in floats, grown greedily while the 2D hull keeps the summed area). A
  query's receiver must be one convex planar polygon holding its triangles: the hull. The ground (the receiver
  polygon of the layout) is one more patch. "Receivers baked" (`DemoConfiguration::sceneReceivers`: geometry +
  ground, geometry, ground only; case name `gnd0` / `gndonly`) picks the patches; a bake on disk freezes it with every other setting of the bake (below). `DemoReceiverPatch::kind` (EXACT only) is where a proxy plane
  for silhouettes would plug in.
- **Two sides**: the query clips the light and the receiver to the front of each other, so the receiver polygon must
  face the light, and a light the patch plane cuts lights each side by its own part. Each side is its own query
  (`DemoBakedScene::Side`); a side the light is wholly behind, or the back of a one-sided patch, is UNLIT without a
  query.
- **The query decides on lines, not segments**: the shaft of the silhouette extraction has no caps at the planes of
  the light and the receiver (`GeometryConvexHullBuilder` keeps only the vertex-edge planes), and the line tests do
  not look at the order along the line. A face crossed beyond the receiver (the rest of the object the receiver lies
  on) or behind the light blocks the line. Harmless in the other modes (nothing lies there); here every receiver has
  its object behind it. The bake turns on `clipOccludersToSources` (off by default): the query keeps of the
  occluders only their part between the planes of its two polygons (`VisibilityExactQuery_::clipOccluderFaces`, on
  the candidate faces of the shaft, tolerance 1e-6 times the extent): a face behind a plane or on it is left out (the
  receiver's own faces among them), a crossing face is cut by Sutherland-Hodgman into a fan in the face table (the
  kept edges keep their neighbour, a cut edge has none; the cut point is computed from the two ends in one order, so
  both faces of the edge find the same). The planes are those of the query polygons, which face each other (a point
  light: its plane from the approximate normal). Exact: the segments lie in the slab, and the ray casts
  (line tests) meet the clipped faces, which lie in it. The enlarged receiver bounds the
  clipped faces only too (`ShadowReceiver::computeEnlargedReceiver(..., aClipToSlab)`). It used to be the demo's
  `DemoSceneBaker::clipOccluders`, a new occluder set per query; `agent_verification/legacy_clip.h` keeps it for the
  comparisons (`CLIPCMP`).
- `GeometryOccluderSet::setExcludedFaces` / `clearExcludedFaces` (library): leaves faces out of the occluders (their
  neighbours' links to them cut, restored after; the silhouette extraction, the large occluders and the enlarged
  receiver skip them). Not needed by the bake since the clipping, kept and tested (`SolverExcludedFacesTest`).
- **Bake** (`demo/demo_scene_baker.*`): LIGHTING post-processing only, exact solver, no early stop, optional budget
  per receiver (TIMED_OUT). A pool of worker threads ("Threads", default one per core), one query each at a time, in
  this order: the receivers in the view frustum first (that of the image, else of the 3D view, taken when Bake is
  pressed: `DemoCamera::getFrustum`, a `GeometryConvexHull` of six planes; `DemoCamera::isInFrustum` culls the patch's
  bounding box with `GeometryConvexHull::isBoxPotentiallyInside` (`visilib/geometry_convex_hull.h`), the box test the face hierarchy culls against the
  shaft with: out only when the whole box is behind one plane), approximately front to back
  (`DemoCamera::getViewDepth`: the view depth of the nearest vertex, 0 across the camera plane, the
  largest first among equals); then the others, the ground (its tiles too) before the occluders, then the largest
  receivers first (the longest queries, so that none starts last on its own). A move of the camera does not reorder a bake that runs: stop and Bake
  again. The records are written one at a time, in any order (each holds its patch, light and side). Stop drops the queries in progress. The occluders are the whole scene in one prepared set
  (`DemoSceneBaker::createOccluders`, made at the start of the run, shared and only read by the workers; the clip is
  in each query's face table), each query its own result; the library keeps no shared state but the lazy
  statistics (thread_local) and the default precision of the GMP and MPFR floats;
  LEDA is built without `LEDA_MULTI_THREAD`, so its precision bakes on one thread. Directional light: one direction
  for all the receivers (light center → origin), each query projecting its own patch onto the light plane; a side
  facing away from the rays or grazed by them, or a patch behind the light plane, is UNLIT (`isUnlit`,
  `isBehindLight` with `aDirectional`).
- **Cost against the shadow mode** (centerplant case, ground, SEQ): the bake's query 81 s; the shadow mode 101 s
  (enlarged receiver, measure, arcs requested, debugger) plus 92 s of Phase 2 (20802 arcs), and with the live arcs
  (`liveShadowArcs`) 399 s plus 137 s: the live monitor is most of it.
- **Segment light** (an area light of two vertices): its line family has one dimension less, its cells are flat, and
  the solvers cannot certify them (strict representative line): its own query records no tree. `DemoSceneBaker::bakeSegment`
  queries a strip about the segment, facing the receiver, and grafts its tree (`VisibilitySplitTree::graft`) into one
  whose source is the segment: the strip's lines hold the segment's, so its width does not change the light. A receiver
  seen under more than 140 degrees along the segment, or pierced by its line, is first cut by planes through the
  segment, each a split of the tree (the hyperplane of a parallel to the segment). Width 0.7 of the length: at 0.01,
  the aperture finder left up to 35% of the lines of a receiver undecided and lost up to 89%; at 0.7 at most 1.4%.
  Part of it came from the cells it gave up when no line could be cast through them: a query that needs every visible
  cell (`isKeepingEveryVisibleCell`: arcs, measure or split tree) now splits them further instead (2026-12-27). On light 1
  of `checkBakeSegment`, the error at a point went from 0.081 at most to 0.0015, that of the sequential solver.
  The sequential solver used to mark visible lines hidden there (light 1 of `checkBakeSegment`, up to 0.43 of the
  light at a point, a quad light too): one line answered for cells of several families. Fixed by the outline (section 4.2),
  0.0015 at most now.
  Light: the integral of cos / r^2 along the segment (`MathLineForms::getSegmentIrradiance`),
  not on the scale of the form factor. Checked against brute force by `SceneBakeTest`. The arcs come from the
  segment's own query, which finds hardly any and fails on some receivers (open): the tree is then kept without them.
- **Extract** (`DemoConfiguration::sceneExtract`, case name `ext1` / `ext2`): what each receiver's query keeps —
  the split tree (shadow, the ray-traced image), the shadow discontinuities (`SHADOW_DISCONTINUITIES` post-processing,
  kept as `ShadowDiscontinuityTrace`s in the record and drawn in the 3D view as the bake goes, `pollBakeTraces`), or
  both. `DemoSceneBaker::makeConfiguration(config, aTree, anArcs)`; the hash takes the post-processing only when it
  is not the tree alone. Arcs alone: status TREE with no tree (the renderer shades it flat; the exact image is
  refused, Monte Carlo still works). Checked by `SceneBakeTest`: on a ground under boxes inside the slab, the baked arcs
  are the shadow mode's. The clip at the light plane adds no arcs (its edges lie in the light plane: no line from the
  light through them reaches the receiver); at the receiver plane its edges are true contact lines.
- **File** (`demo/demo_bake_file.*`, `<test cases>/bake/<case name>.vbake`): header VBAK, version 3, FNV-1a hash of the
  triangles, patches, light and query settings, the patch table; then appended records (patch, light, side, status,
  seconds; for a TREE a byte of flags, the tree via `VisibilitySplitTree::write`, the arcs), flushed one by one. A
  version-2 file (no flags, a tree only) is read and written again in version 3 on open. A truncated last record is
  cut off on open; a hash mismatch is STALE (Clear bake, then Bake). Resume = open + bake the pending sides.
- **GUI**: the top pane holds Bake (Stop bake while it runs) and Clear bake. Clear bake is enabled only when the
  current settings have a bake file and no bake runs (stop it first). While the file exists, every setting of its name
  and hash is frozen (`isBakeLocked`): the scene and occluders, the light and receiver, the aperture and Monte Carlo, the
  receivers, split and extract, the solver and its arithmetic in Advanced, and step/animate. Threads, the budget,
  retry, the simplification of the trees, backface culling, the display, the ray tracing and the mode stay free. Clear bake deletes the file and
  frees them. No discard: a STALE file is cleared, then baked again.
- **Render** (`DemoRayTracer::setScene`): every triangle and the ground; the side the view ray meets picks the tree;
  the light is clipped to the front of that side (the polygon form factor has no horizon). Pending: flat shading;
  timed out / failed: magenta. While a bake runs, the image is traced again every 5 s when sides were recorded since
  (`pollBakeRender`; not with Monte Carlo, and never over a render in progress: a slow render delays the next). Monte Carlo (no bake) lights every surface the same way and is the reference. A
  triangle in no patch (ground only, or `setScene(..., aLightGeometry = false)` for Monte Carlo) gets flat shading.
- Checks: `SceneBakeTest` (groupings; bake; the top of a cube equals a free quad to 0; resume after 4 stops, a cut
  record, stale hash), `MathSplitTreeTest` (write/read round trip, three kinds), `agent_verification/scene_check.cpp`
  (image against Monte Carlo, and each tree at its centroid against 256 shadow rays).

### 7.4 Lazy trees: soft shadows and ambient occlusion (lazyvisibility.pdf, analyticao.pdf)

Exact at each point without a query nor a CSG: `VisibilityLazyTree` (`visibility_lazy_tree.h`) is a BSP tree of the lines
from a polygon (the **anchor**: the light, or the lit surface for the ambient occlusion), whose hyperplanes are those of
the occluder edges, grown where the points asked need it. A point pushes the convex fragment of its lines (of the light,
or of a half cube of directions) down the tree; a leaf with occluders left takes one, is replaced by the chain of its
edges, and gives the others to the new leaves by the signs of the lines anchor vertex -> occluder vertex (Theorem 1).
- **Two corrections to the papers.** An occluder whose plane cuts the anchor is crossed in both directions: two inside
  cells (every edge form negative, or every one positive), not one. And the tree decides on lines, so the occluders are
  cut to the front of the surface, and to its side of the light (`VisibilityLazyOccluders`,
  `visibility_lazy_occluders.h`; the clipped polygons keep the lines of the whole edges).
- **What keeps the trees small** (the papers always grow): an occluder no line of the fragment crosses is not inserted;
  a leaf is settled for all its lines only after `cMissedShare` x n fragments met none of its n occluders. For the ambient
  occlusion, the depth is decided for the point too (`AmbientPoint`): stop at a hit within the radius along the whole
  fragment, ignore what is behind a hit or out of the radius, insert the nearest first. Without these a tree of a few
  dozen occluders had 1e5 nodes.
- `VisibilityLazyShadow` (`visibility_lazy_shadow.h`): `reset(scene, light, surface, normal)`, `light(x, n)`. A segment
  light is an anchor of two vertices: no strip. The surface must be on one side of the plane of the light.
- `VisibilityLazyAmbientOcclusion` (`visibility_lazy_ambient_occlusion.h`): `getOcclusion(x)`. The radius is an exact sphere:
  `MathLineForms::getFormFactorInSphere` has the closed form of the arcs where it cuts the plane of an occluder. Where
  several occluders are hit, the fragment is cut where two are at the same distance (linear in the direction), so
  crossing triangles are exact. The falloff, 1 - sqrt(t / radius), is the mean of the occlusion over nested radii, by
  Gauss-Legendre: the one approximation, about 1e-4.
- The scene is a prepared `GeometryOccluderSet`, only read; one object per thread. Doubles only.
- **Renderer** (`DemoRayTracer::LAZY`, `shadeLazyPoints`): the points of a band of rows, grouped by triangle, side seen and
  side of the light plane, cut into groups of at most 256 points; for the ambient occlusion also of at most 0.1 radius
  (larger ones meet many more occluders, and get much slower). Each group has its tree.
- **Demo**: the scene mode's Method "Lazy"; the fourth mode, "Ambient occlusion" (`DemoConfiguration::AMBIENT_OCCLUSION`,
  a scene mode too: `isSceneRendering`; `usesBake` tells whether a bake plays a part), with Lazy, Split tree and Monte
  Carlo.
- **Ambient occlusion by split trees**: the leaves of a split tree tell no distance, so its radius is a **box**, the
  rectangle of the receiver grown by the radius, and as high. Each of its five faces plays the light of a query
  (`DemoSceneBaker::getAmbientTiles`), or each of their tiles with "Split large polygons: Hemisphere" (the answer is the
  same). The light index of the bake records numbers them; each patch has its own count. The side faces start 1e-4
  radius above the surface. The box reaches farther than the sphere: the images differ from the two others by design.
  Most where a large occluder is nearly at the radius: a ground 0.19 under a cube, radius 0.2, is 0.94 open in the
  sphere, 0.4 in the box.
- Checks: `LazyShadowTest` (against the light cut by every triangle in turn, 1e-14; planes cutting the light, contact,
  segment light), `LazyAmbientOcclusionTest` (closed form of a ceiling, rays), `AmbientOcclusionBakeTest` (the trees against the
  lazy tree in the box, whole faces against tiles, stop and resume); `agent_verification/lazy_check.cpp` (images and
  times against Monte Carlo). Monte Carlo with Embree skips the occluders nearer than 1e-5 of the scene: a pixel near a
  contact can differ, the lazy value being right.

### 7.5 Soft shadow volumes for ray tracing (laine2005siggraph_paper.pdf)

The Monte Carlo image with one shadow ray per point instead of one per light sample (Laine et al. 2005).
`VisibilitySoftShadowVolume` (`visibility_soft_shadow_volume.h`), the scene mode's Method "Soft shadow volume"
(`DemoRayTracer::SOFT_SHADOW_VOLUME`).
- `reset(scene, light, surface, normal)` per group of points: the faces in the shaft light ↔ surface, as the lazy
  shadows collect them (`VisibilityLazyOccluders::collectInShaft`, cut to the front of the surface and to the near side
  of the light plane). No hemicube: the groups of the lazy renderer play its part.
- `classify(x, samples)`: each edge of a collected face is clipped to the cone from x over the rectangle R around the
  samples, projected onto the plane of the light, and integrated along the path from the corner of R up its left side,
  then right to each sample (the paper's four special rules are the left leg). The count of a sample is its depth
  complexity, up to a constant. An edge is skipped when the face across it (`SilhouetteMeshFace::getNeighbours`, the
  renderer welds the vertices) is seen from the same side: their contributions cancel exactly. Every face counts for
  itself otherwise: triangle soups, open meshes, edges of three faces, faces through the light plane (their cut edge).
- One reference ray to a safe sample of the lowest safe count: free, the samples of that count are visible; blocked,
  none is. A segment light is the same in 1D.
- **Robustness, beyond the paper:** a sample within 1e-9 of the size of R of a projected edge is unsafe; each edge
  decided near it is a doubtful contribution (±1). It gets its own ray when its count, less its doubts, could be the
  lowest. Without the doubt count (a ray when within 1 of the lowest, the plan's first idea) a sample near a vertex,
  or an edge of several faces, came out wrong.
- The renderer draws the samples with Monte Carlo's sampler (`DemoRayTracer::getLightSamples`, the seed of the view
  ray) and casts the rays from the same origin: the images agree to float rounding. A point or a directional light
  casts its single ray; the ambient occlusion reads the method as Monte Carlo.
- Checks: `SoftShadowVolumeTest` (every sample against a ray: closed meshes, the hand, soups, open and non-manifold
  meshes, a large plane, faces through the light plane, a segment light, samples within 1e-11 of edges), and
  `agent_verification/lazy_check.cpp` mode `s` (the image against Monte Carlo with the BVH caster).
- **Per group, beyond the paper:** a face that holds the whole group (the surface, up to the ray offset) on one side
  of its plane, well clear of it, is seen from that side by every point; an edge between two such faces seen from the
  same side never counts, and a face left without an edge that may count is dropped. The faces left are clustered
  (Morton order, spheres of 8 faces) so that a cluster outside a side of the cone is skipped at once. Within a row of
  samples sorted by u, an edge that spans the whole row settles the samples clear of it by two binary searches.
  `model_conference`: 1407 edges tested a point before, 336 after (201 projected), classify 11.3 → 5.3 s of thread time.
- Measured (2026-12-22, 400×300, 18 threads, the machine shared, best of runs): with the BVH caster the image is
  Monte Carlo's at every pixel (worst 1.2e-7) on the hand, centerplant and cubes and grid, at 256 and 1024 samples,
  and with a segment light; with Embree, 1–8 pixels differ by one sample (Embree's 1e-5 margin). Soft shadow volume /
  Monte Carlo / Lazy, BVH: hand 0.14 / 0.21 / 0.05 s at 256 samples, 0.39 / 0.80 s at 1024; centerplant 0.13 / 0.30 /
  0.15 s and 0.31 / 1.74 / 0.39 s; cubes and grid 0.22 / 0.20 / 0.09 s and 0.65 / 1.08 s. The gain grows with the
  samples, as the paper expects, and never reaches Lazy, which needs no ray at all. `model_conference` (124,619
  triangles, about 1,400 faces a group), Embree, 256 samples: 0.72 / 0.10 / 4.4 s. Embree's packets beat the
  integration over a few hundred edges a point there; the time is the per-sample work (rows, the integration) and
  the faces (1.4 s), not the rays.

## 8. Demo, tests, case files

- Demo: `demo/demo_main.cpp` (ImGui/GLUT), scenes in `demo/demo_helper.cpp` (`createLightingScene`,
  `generateLightingQuery`, `DemoConfiguration` read from JSON).
  - Each query gets a new `shared_ptr<VisibilityQueryResult>` with its own debugger (`newQueryResult`; drawing reads
    `getDebugger()`).
  - The worker runs `computeVisibility`; in shadow mode it also runs Phase 2 (the arcs, `addToDebugger`, the form
    factor). `publishQuery` takes the arcs, the tree and the final form factor; the running measure is shown only
    while the query runs.
  - `VisibilityExactQueryConfiguration::silent` (library default off) drops every console print of a query: the
    solvers' split counts every `displaySplitOccurence` splits, the query's notes and warnings, the end-of-query
    statistics. The demo's "Silent" checkbox (Advanced, beside "Trace library calls", every mode) sets it, on by
    default, so the bake's workers stay quiet. It is not part of the bake hash or the case name.
  - Camera (`demo/demo_viewer_glut.h`, math in `demo/demo_camera.h`, checked by `DemoCameraTest`): the Display
    section's "Camera" combo, or the key `c`, selects orbit ortho, orbit perspective or walk.
    - The perspective orbit keeps the orbit modelview. It sets the eye back by D on the projection stack, where D is
      chosen so that the eye-space plane z = 0 shows the orthographic window. Switching projection keeps the framing,
      and pan and zoom keep working.
    - Walk mode is a free-fly camera: WASD or the arrows move, R/F go up and down, and a left drag looks around. In
      this mode W, S, A and E move the camera instead of running their commands.
    - The ray-traced image uses the same projection (`zprGetProjection`).
    - In perspective and walk, the near and far planes are recomputed every frame. They are fitted to the box of what
      the view draws (`updateSceneBounds`: the occluders, the light, the receiver, the baked ground, the grid and the
      axes), with a 2% margin (`DemoCamera::getDepthRange`). The near plane stays at or beyond 1/1000 of the far one.
    - The case file saves the mode, field of view and walk speed in `view`, next to the matrix.
    - The "Fit" button beside the combo moves the view so that it just holds the occluders as drawn, in the current
      direction (`DemoCamera::getFitPose`). The ground, the light and the query polygons do not count.
    - Saved cameras (`demo/demo_scene_cameras.h`): named views of a scene, to compare the algorithms from the same place.
      The "Saved cameras" combo under "Camera" applies one, "Add..." saves the current view, "Delete" removes the
      selected one; "(free view)" shows once the view has moved. They are in `demo/data/cameras/<stem>.json`, `<stem>`
      being that of the occluder description. The first one of the file opens when a scene is chosen, and when a case or
      a configuration without a view of its own is read (`config.json` at startup too). This folder is ignored by git: `git add -f` a file to share it.
      - A camera has a `name`, a `type` (`ortho`, `perspective`, `walk`), a `position`, a `direction` and an `up` axis,
        a vertical `fov` in degrees and a `zoom` (the scale of the orbit). The position is in units of `globalScaling`:
        the real eye, or the center of the window in ortho (`DemoCamera::getPose`). The matrix is not saved: the eye of
        the perspective orbit depends on the shape of the window.
      - Rename a camera in the file, then press "Rescan" (Geometry combo). "Add..." and "Delete" read the file again
        first, and leave it alone when something in it is not understood.
      - The size of the image is not saved: it is that of the right view. Timings compare only with the same window size
        and split position (`Image WxH` in the statistics line).
- Case files: `test/test_cases/*.json` (saved by the demo; **untracked** in git). The name encodes the settings
  (`oc` occluder orientation, `l` light kind/size, `st`, `rc`, `oh` height, solver...). `scaling0` is the light size.
- Tests: `release/test/visilibTest <TestName>`; suites include SolverConsistencyTest, SolverDegenerateTests,
  SolverEdgeCases, PointVisibilityTest, DirectionalVisibilityTest, SolverFatRayTest, SolverOrderingTest,
  SolverMinimumApertureTest, MathOccluderOrderingTest, MathLargeOccluderTest, ShadowDiscontinuityTest (long: ~15 min).
  `test/src/test_shadow.cpp` has `replayShadowCase(path, solver, reject, large, budget, replay, lightSize)`, which
  builds a query from a case file as the demo does.
- Build: `export LEDA_DIR=$HOME/code/LEDA-7` before any CMake reconfigure; `cmake --build release` / `debug`.
  - The solver is compiled once, in `libvisilib.a` (CMake option `VISILIB_COMPILED_LIBRARY`, default on, which defines
    `VISILIB_COMPILED`): `visilib/src/visilib.cpp` holds the functions of `visilib.h`, and one
    `visilib/src/query_<arithmetic>.cpp` per arithmetic instantiates `createExactQueryOfArithmetic`
    (`visibility_query_factory.h`) for the three line families. `visilib.h` then stops including `visilib.hpp`: a file that needs the solver templates
    (`test_math.cpp`) includes `visibility_exact_query.h` itself. A new arithmetic needs its `query_*.cpp` file, its
    name in `VISILIB_ALL_ARITHMETICS` (root `CMakeLists.txt`), its `extern` line in `visibility_query_factory.h`, its case
    in `visilib.hpp`, and its name and case in `getPrecisionName` and `isAvailable` (`visilib.h`).
  - `VISILIB_ARITHMETICS` (CMake, default `DOUBLE;GMP_RATIONAL;LAZY_RATIONAL`) lists the arithmetics compiled. For the
    others (`VisibilityExactQueryConfiguration::isAvailable` false), a query returns FAILURE, their tests are skipped, and
    the demo shows the precision of a case as "not compiled". The case files store the precision by name
    (`getPrecisionName`); the bake hash still holds the value of the enum.
  - `USE_MPFI` is off by default: the lazy numbers keep their intervals in double only, then ask the values of the
    arithmetic (`math_lazy.h`).
  - Undefined (option off, or the headers used alone): the header only mode, `visilib.h` brings the whole solver.

### 8.1 Benchmark: bakes and images, measured

`scripts/benchmark.py EXPERIMENT` bakes each scene of `benchmark/<EXPERIMENT>.json` with each solver configuration, renders
an image from each saved camera by each method, and writes the measures to two CSV files. It needs pandas
(`scripts/requirements.txt`) and the headless program `visilibBench` (`bench/`, built with the rest).

```
scripts/benchmark.py smoke                          two small scenes, a few seconds
scripts/benchmark.py methods --size 1920x1080       another image size (several may be given): no new bake
scripts/benchmark.py methods --scenes A --bakes B --methods M --cameras C      a part of it
scripts/benchmark.py methods --dry-run              what would run
```

- **Results**, in `benchmark/results/<experiment>/` (ignored by git): `bakes.csv` and `images.csv`, joined by `bake_id`;
  the pictures and their difference with the reference, in `images/<scene>/<camera>/<size>/`; what the program wrote, in `raw/`.
- **Reuse**: what is measured already with the same settings, scene and program is kept, so a run can be stopped and
  started again. `--force` measures again. A crashed or stopped bake is only tried again with `--force`.
- **Reference**: Monte Carlo with `referenceSamples` samples, kept in `benchmark/references/` for every experiment. Its key
  leaves out the solver and the program; `--force-reference` renews it, after a change of the Monte Carlo code. It has noise
  of its own (up to 0.5 / sqrt(samples) on a pixel): smaller errors say nothing.
- **Experiment file**: `settings` (the keys of the case files, all listed by `visilibBench defaults`), `scenes` (`stem`,
  with its own `name`, `settings` or `case` file), `bakes` (`name`, `settings`), `images` (size, `repeat`, `cameras`,
  `methods`...), `maxBakeSeconds`. The later settings win: defaults, experiment, case, scene, bake. An unknown key is an
  error. A `case` is read as the demo reads it, older files included; its mode must be the scene rendering or the ambient
  occlusion.
- **Cameras**: every scene needs `demo/data/cameras/<stem>.json`, saved from the demo. The size of the image is that of the
  experiment, not that of a window.
- **A new metric** is one line in `BAKE_METRICS` or `IMAGE_METRICS` (`scripts/benchmark_metrics.py`), computed from the raw
  data; `--extract-only` then adds its column to what is measured. A new counter of the solver goes in
  `HelperStatisticCollector`, with its name: it becomes a column of `receivers.csv`.
- **Code**: `demo/demo_scene_setup.h` builds the scene, the bake job and the ray tracer for both the demo and
  `visilibBench`, so they measure the same thing. The statistics of a query are in its `VisibilityQueryResult`
  (`getStatistics`), and `DemoSceneBaker::Job::onRecord` gives them for each side baked.
- Timings compare only on the same machine, otherwise idle. The first images after a pause may be faster (the processor is cool).

### 8.2 Profiling a bake or an image (`scripts/profile.sh`, Linux)

`scripts/profile.sh bake SCENE` samples a bake with `perf`, `scripts/profile.sh render SCENE BAKE` the split tree images of a
`bake.vbake`; without arguments it lists its options. The results go to `benchmark/results/profile/<name>.<mode>/`:
`report.txt` (own and inclusive time by function, `scripts/profile_report.py`), `stat.txt` with `-S`, `perf.data`.

- `perf` is locked by default: `sudo sysctl kernel.perf_event_paranoid=1`, until the next reboot. Functions are named only
  in a build with `-DCMAKE_CXX_FLAGS="-g1 -fno-omit-frame-pointer"`.
- **The same work twice**: on one thread (`-t 1`), `-n N` bakes always the same N sides (`visilibBench bake --max-sides`), and
  the bakes differ only by the times stored in them. With a camera saved for the scene, the receivers it sees come first
  (`--cameras`), as in the demo. Without a camera, the first receivers of the file may not look like the others.
- **Compare cycles, not seconds**: the clock of the processor drifts by 20 % or more on a laptop. Pin to a fast core (`-c 0`), and
  count the kernel too (`cycles`, not `cycles:u`) when timers or allocations are at stake.
- The phase timers of `receivers.csv` (`HelperScopedTimer`) are elapsed times: right with several threads, but they include
  the time a thread waits for a processor when there are more threads than processors.
- A few long queries make most of a bake. With a budget per query (`-x sceneRendering.maxSeconds=10`), compare the
  `polytope_split` done in the queries that time out, not their time.

## 9. Investigation recipes that worked

- **Scratch replay**: a small program in the scratchpad that includes `visilib.h` and `../demo/demo_helper.h`,
  replays a case file (both solvers, several light sizes) and prints arcs; compile with the flags of
  `release/test/CMakeFiles/visilibTest.dir/flags.make` plus `demo/demo_helper.cpp`, linking LEDA, MPFI, MPFR, GMP,
  GLUT.
- **Checking every cell**: with the environment variable `VISILIB_CHECK_POLYTOPES=1`, in release as in debug,
  `PluckerPolytope::checkValidity` runs the complete test `isValid` on the initial cell, on each cell the aperture finder
  visits and on each cell the sequential solver keeps after a split. The first invalid one is described on the error
  output and the program aborts. Off by default (unset, empty or 0), in debug too; read once per process.
- **Checking the initial cell**: `cmake -DUSE_CDDLIB=ON` (off by default; Linux: `libcdd-dev`), then
  `./visilibTest SolverHullCddlibTest` (8 s) compares the facets and the edges of the initial cell with the exact hull of the same
  lines by cddlib, for 313 pairs of polygons (`test/src/cddlib_polyhedron.h`), in double (three normalizations, two scales) and
  in `GMP_RATIONAL`. No difference is accepted.
- **Checking the splits**: with the same option, `./visilibTest SolverSplitCddlibTest` (1 minute) splits 165 cells along paths of up to
  8 hyperplanes, and compares both children of each split with the cell cddlib finds from hyperplanes only (the facets of
  the initial cell, and each splitting hyperplane on the side of the child): the answer of the split, the vertices, the
  hyperplanes on each and the edges. 65 paths are random, 100 meet degeneracies on purpose (edges sharing a vertex, coplanar, through
  a vertex of a source, in the plane of one of its edges, taken twice). In `GMP_RATIONAL` with and without the symbolic perturbation,
  and in double. With the perturbation, the reference takes epsilon = 2^-60, and 2^-120 to confirm a difference. No difference is accepted.
- **Measuring the skeletons**: with `VISILIB_CHECK_LATTICE=1`, in release as in debug, every split is checked against
  the face lattice (section 2.3); `VISILIB_CHECK_LATTICE=10` checks one split in ten. Off by default (unset, empty or
  0), read once per process. It never stops the program: the counts are in the statistics of the query, and the totals
  of the process are written on the error output at its end. `VISILIB_CHECK_LATTICE_FILE=cells.jsonl` appends one JSON
  object per inconsistent cell (its hyperplanes, the edges concerned with both descriptions, the corners found
  missing). The answers do not change, but the queries get slower (about 3 to 20 times when every split is checked), so
  use `NO_TIMEOUT` with `visilibTest`. `SolverCellFamiliesTest` and `ShadowDiscontinuityTest` keep a budget of 60 s for
  some queries, and can fail for that reason alone: they pass with one split in ten.
  - *Inconsistent*: a missing, spurious or wrong element of the skeleton, or a wrong answer to "has a real line".
    *Introduced*: the parent was consistent. The other counters are facts, not errors.
  - A spurious edge only adds lines that are not extremal; a missing one can lose real lines.
- **Monster cases** (2026-12-27, `plans/plan_monster_cases.md`): a query that runs longer than
  `monsterCaseSeconds`, or splits a cell more than `monsterCaseDepth` times (`getSplitPlanes().size()` of a child,
  checked in `onCellSplit`), writes a case to `monsterCaseFolder` and stops, incomplete
  (`VisibilityQueryResult::getMonsterCasePath`). All off by default; the time is checked in `isTimedOut`.
  - The case (`HelperMonsterCase`): a JSON with the two polygons as given, every configuration field
    (`HelperTraceLog::writeConfiguration`, the enumerations by name), and an OBJ of the faces of the shaft
    (`collectInShaft`) plus their edge neighbours. The neighbours keep each shaft edge's silhouette status, since a
    missing one would make it a border edge.
  - The demo: Advanced → Monster cases sets the limits (folder default `test/test_cases/monster/`), and the bake
    counts the cases written. "Open case" reads a monster case (`DemoMonsterCase`) with its polygons (`polygon0`,
    `polygon1`), its OBJ as it stands (`occluderFile`, in both layouts, no lift), and its configuration as the base
    of the queries (`replayConfiguration`). A region-mode query (aperture finder, early stop, area light) opens in
    the region mode; any other in the shadow mode, with its light, arcs and form factor, and the receiver is not
    enlarged again. Both modes replay it; the region mode answers with the aperture finder. Only the arithmetic, silhouettes, normalization, tolerances, ordering,
    confidence, embree, silent and the limits come from the interface.
  - `MonsterCaseTest`: the replay of a cubes_and_grid case (296 of 8092 faces) gives the whole scene's verdict and
    form factor. Breakfast-room patch 56560:0 with a 2 s limit: 5888 of 269764 faces; the replay gives the same answer
    in the same time (about 30 s under load).
- **Temporary instrumentation** guarded by an environment variable (`if (getenv("DBG...")) fprintf(stderr, ...)`),
  every line tagged with a marker comment, then removed by `git checkout` of the file once the cause is known.
- **Follow one line**: pick a line known to be free (a ray cast with clearance against the boxes, in Python), then
  test cell membership with `getCellFacets` at every place a solver drops a cell (HIDDEN returns, *and* the silent
  "LEAF REJECTED" path) and in the extractor's visible cells.
- **Symmetric scenes** (cracked cubes, occluders `degenerate_cracked_cubes`) expose asymmetric losses quickly: compare each arc with its
  mirror images.
- Check the edge registry (`registerOccluderEdge`) to see whether a silhouette edge was ever used as a splitter.

## 10. Known issues and open questions

- Split tree of the aperture finder on occlusion fusion (`shadow__degenerate_occlusion_fusion__oc0_0_0_1_135__...`):
  a thin streak near the receiver edge gets too little light (tree 0.88, Monte Carlo and an independent brute force
  over every triangle 1.0; image mean 0.2248 vs 0.2325). The sequential solver's tree is right there. Not
  investigated: a visible cell of the AF ending as HIDDEN (dropped without a verdict, then `finish`) or a split the
  tree does not see. The random-point checks of 7.2 missed it (the streak is thin); the Monte Carlo image finds it.
- Pieces of a split cell are dropped when `containsRealLines()` is false, that is when no edge of the polytope, nor any
  segment between two of its vertices, crosses the quadric. Until 2026-12-27 it was also false for a cell whose vertices all lie on one side of the quadric, although an
  edge can cross it twice between two such ends: these cells hold real lines, and were lost (0.2% of the lines of the
  sequential solver on `degenerate_occlusion_fusion`, 16 lines of `SolverCellFamiliesTest`). Every edge is looked at
  now. A cell without a crossing edge can still hold real lines: the quadric enters it through a face. The segments
  between the other pairs of vertices are then looked at too, and one that crosses the quadric proves it
  (`MathEdgeCrossedTwiceTest`). Summed over the degenerate scenes, the error against dense rays went from 22.5 to 8.1
  (sequential) and from 81.2 to 20.2 (aperture finder). The quadric can also miss every such segment and
  still enter the cell, by a group of three or four vertices, never more (`MathQuadricCrossing`, exact, from the signs of
  the products). Measured on 2026-12-30 on 23 scenes, both solvers: none among 65412 cells without a crossing segment,
  so the solvers look at the pairs only, and the lattice check counts such a cell in "real lines missed". The signs of
  the products alone prove 99.9% of these cells empty in double: the pair loop reads them first (0 to 8% of a query).
  Tried and left out: a cone of tangent hyperplanes, `e.(d + m) > |d - m|` for all vertices, linear in them, proved
  only 55 to 74% of these cells empty, and had nothing left to save.
- **Cells called empty that hold real lines** (2026-12-31, open). Points lit through the leaves marked empty of whole bakes: a
  few thin cells are reached by real lines, clearly inside (1e-4 to 1e-3 of the size of the cell), which the count
  above did not show. They end as HIDDEN, and the next cell is UNDECIDED in every case traced, never VISIBLE. Shares of the
  light: up to 3.3e-5 on birch01, 6.7e-6 on the bunny, 1.3e-3 on the glasses (queries stopped at 1 s). Found by
  `visilibBench simplify` (`points_lit_through_empty_cells`); the cause is not known.
- **Sequential solver, visible leaves with blocked lines** (2026-12-27). The main cause is fixed: a child holding blocked
  lines was dropped for want of a crossing edge (see above), the other child was outside the patch, so the pass found
  nothing blocked and was reverted, blocked lines included. On `degenerate_occlusion_fusion` (light 0.3) 13 such leaves
  became 2, on `degenerate_cube_grid` (light 0.1) 5 became 4.
  - Most of what is left comes from cells built too small: the lines lost were outside the hull of the child as built.
    It was the model itself (next entry but one, fixed), not a wrong skeleton. A few on `degenerate_spike` were not traced.
  - Cutting the cells with the outline when the representative line misses the patch makes `degenerate_spike` and
    `model_hand` worse. Asking it for a proof only is right, and done since the true hull (below).
- **What the lattice check found** (`VISILIB_CHECK_LATTICE`, 2026-12-27). The first two are fixed:
  - Cells whose vertices all lie on one side of the quadric were taken for cells without a real line. Fixed the same
    day, see above.
  - The rule "three common facets make an edge" failed without any rounding, for hyperplanes in general position. A
    face common to a source edge and a receiver edge holds the four lines joining their ends, which are not in one
    plane of the Plücker space: a hyperplane can cut it in four points, and the rule joined the six pairs, two diagonals
    included. The next split then dropped crossings on the same hyperplanes, and edges went missing. Fixed twice: by
    the points in double, then by the true hull (next entry).
  - The vertices of a cell were not all the corners of the region its hyperplanes bound: nearly every cell had another
    corner, or was open. Fixed by the true hull: in general position (`SolverLatticeCheckTest`) every cell has all its
    corners and edges. On the degenerate scenes a few edges are still missing, where the tolerance decides an incidence
    (16 in 3373 cells of `degenerate_spike`), and there are spurious edges, segments inside the cell. Fewer since
    2026-12-30 on the checkerboard (see its entry below), not on `degenerate_spike`.
- **A cell is the convex hull of its vertices** (2026-12-28). Until then the skeleton joined the vertices sharing three
  hyperplanes: 18 edges for the nine lines between two triangles, whose hull has 36. A split cuts the edges of the
  skeleton only, so a child could be smaller than the part of its parent on its side, and the lines between were lost: in
  86 lines traced to such a split, no pair sharing three hyperplanes gave them back; pairs sharing one or two did for 82.
  Now the initial cell has every facet of its hull, and the edges of each cut are those of the hull (section 2.3).
  - Summed error against dense rays, 42 pairs of a scene and a light that every version finished and some answer differs:

    | | three hyperplanes (`ecba162`) | without the diagonals (`11185f0`) | true hull |
    |---|---|---|---|
    | sequential solver | 21.8 | 18.7 | 0.79 |
    | aperture finder, but for the checkerboard (below) | 20.3 | 19.8 | 0.51 |

  - The price is time. Against `11185f0`, in double: from 0.6 to 2.5 times on most scenes, 3 to 5 on `cubes_and_grid`,
    `noisy_cube`, `degenerate_occlusion_fusion` and `model_hand`, 7 on `degenerate_coplanar_checkerboard`, all sequential.
    About twice in exact arithmetic (`SolverCellFamiliesTest`).
  - The hull of the lines between two polygons of n vertices has about n^4 facets: 18 for triangles, 44 for quads, 2000
    for two 10-gons. The initial cell takes 0.1 to 0.3 ms for triangles and quads in double (1 to 11 ms in GMP
    rational), 10 ms for 8-gons, 0.2 s for 12-gons: cut a source with many vertices, or simplify it.
  - What made it affordable in double: "do the hyperplanes shared by the two ends fix a point" asked for singular values on
    each edge, 83 to 96% of the time. The two ends themselves nearly always answer no (`PluckerPolyhedron::fixesPoint`).
    The singular values themselves stop after 5 to 8 sweeps: on a matrix without the full rank, the usual case, all 60 were
    done (`MathArithmetic::getSingularValueDecomposition`, 2026-12-31; birch bakes 1.8 to 1.9 times faster, same trees).
  - In exact arithmetic the test of an edge against the quadric reads the sign of one product, in double when that is
    enough (`exactEdgeCrossesQuadric`).
  - A thin cell on the inner side of every edge of a patch could be called outside it, because its representative line,
    no line of the cell, missed the patch: the outline is asked then too (`classifyRelativeToSilhouette`).
- **What cddlib found on the initial cell** (`SolverHullCddlibTest`, 2026-12-30; fixed):
  - Spurious edges when an edge of a source lies in the plane of the other, or its line crosses an edge of the other: the
    hyperplane of a source edge was described on the lines through its two ends only, and read as a smaller face.
    `addHullFacets` now completes its description. A line inside an edge of the hull (through a vertex in the middle of a side)
    is then no corner, and `addEdges` leaves it out: kept, it hid edges, and 20 of the 32 arcs of the glasses scene were lost.
  - Without normalization, in double, the facets depended on the scale of the scene (threshold 1e-13 on coordinates that
    grow as the square of the scene). The lines are now scaled, and written on six of them.
  - **Cost of the exact fallback**: in double, a hull with a sign in doubt (a value between 1e-13 and 1e-9) is computed again in
    `MathGmpRational`. Rare on random polygons (about 1%), but regular polygons rounded to float are concerned: two regular heptagons
    take 0.12 s instead of 0.004 s, once per query.
- **What cddlib found on the splits** (`SolverSplitCddlibTest`, 2026-12-30; fixed):
  - No difference in double (three normalizations, vertices within 5e-15) and in `GMP_RATIONAL` without perturbation: 830 cuts, 1825 cells.
  - With the symbolic perturbation, 34 degenerate paths of 1000 gave wrong cells, vertices missing within epsilon of others. Each vertex
    kept three terms of its series, and a crossing whose ends are tied divides by a series that starts at epsilon, which took one of
    them: after nested ties, the term that decides was gone. Keeping more terms was right too, but 1.7 to 1.9 times slower with 3 orders,
    2.4 to 3.2 with 4. The terms are now computed when a tie asks for them: no difference on the 1000 paths, and the exact queries
    take 0.2 to 0.5 times what they did (38 scenes, both solvers, same answers, splits and arcs).
  - The quadric is read to order 2 only (`MathSoS::cQuadricOrder`): not a proof, but a vertex left undecided counts as a real line, and keeps
    its cell.
- **Fixed 2026-12-30: wrong light on `degenerate_coplanar_checkerboard`**, for two reasons.
  - The aperture finder took cells with a free line for hidden (see "the aperture finder under-lit small receivers"
    below): most of the error, up to 1.0 at 1212 points of 3600.
  - Both solvers lost edges, on the enlarged ground. In double, a corner of a cell can be two vertices, 3e-10 apart: too far
    to be merged (1e-11). Both are on the hyperplanes of an edge that ends there, and each was the third vertex that denied
    the edge to the other: the edge was lost, the next splits made the cell smaller than its lines, and 92 of the 121
    free rays of one point were lost. `findHullEdges` now joins the vertices of one segment one after the other. Checked on
    four lights, with both solvers: 0 wrong points of about 2800 each, for up to 20 before (error up to 0.16).
    Tests: `checkCornerOfTwoVertices` (`SolverLatticeCheckTest`), `checkCheckerboard` (`SceneBakeTest`).
  - Without the edge rejection or the silhouette optimization the error was not seen: the splits come in another order.
  - Some edges are still missing (`VISILIB_CHECK_LATTICE`, one split in 10): 10 in 412 cells of the aperture finder, for 24 in
    247 before; 4 in 318 of the sequential solver, for 11 in 434.
- SINGLE_TRIANGLE_03/04 planar checks (silhouettes on) reported missing arcs from the Fig. 3 rejection until
  the two-phase refactor (36 failing lines of ShadowDiscontinuityTest). They all pass since Phase 2 replays the
  cells against the final registry (section 1.1): 0 missing and 0 spurious points. For example, SINGLE_TRIANGLE_04
  at phi=0.3 went from 35 to 51 arcs (291/867 points missing before). The in-query extraction read each aperture
  finder cell against the registry as it was at certification, before the later pieces of its edges were
  registered.
- Cracked cubes symmetry, wide light (0.631), sequential with GEOMETRY_ID: the patch candidates lost one EEE arc and a
  corner of one quadrant (69 arcs). Fixed by the outline (section 4.2): 76 arcs, symmetric. The revert of a pass whose
  pieces are all UNDEFINED, the cause found then, is still there: a cell left straddling a patch ends in a mixed leaf,
  and the leaf witness drops it. Keeping the split for an undecided piece blows up the hidden objects scene;
  classifying the piece with a `findLeafWitness` line instead loses more arcs (those lines graze the edges).
- degenerate_hairline_slot (SolverOrderingTest): ray sampling answers HIDDEN, expected VISIBLE; the same before the
  patch candidates (527c7de), an order dependence of the slot_off_axis_01 family.
- NOISY_CUBE arcs depended on the previous queries in the process; probably the silhouette cache collision (fixed in
  47c36e4), not re-verified.
- The fallback of `isPotentialSilhouetteEdgeInternal` (sign of `plane.d` at the origin) is a heuristic.
- `findLeafWitness` still finds no witness for many thin leaves (about 200 asked, 30 decided on the wide-light cracked
  cubes); their visibility stays undecided (dropped).
- Visibility measure on degenerate_cube_grid (directional light along the cube edges): the measured cells do not add
  up (split children lose or gain measure, sums 63–110%), against 28.7% by brute force. The occluder edges parallel to
  the light give planes that hold all rays up to float rounding (gradients ~3e-8), and the cells cut by them are not a
  consistent partition in double. Open.
- The aperture finder in shadow mode on birch01 (point light) is not deterministic (split counts vary from run to run,
  pointer ordering?): it either times out or ends with 39.8% visible against 73.9% (sequential solver and brute force).
- Form factor, Phase 2 against the running measure: equal to 1e-10 on the triangle and occlusion fusion. It is
  lower on hand AF (4e-7 relative), hand SEQ (3.3e-5) and cracked cubes AF (1.1e-4).
  - There, the measures of the visible, hidden and undecided cells do not add up to the total: −1.9e-5 and −1.3e-5
    of it (instrumented sums).
  - The running value (total − hidden − undecided) puts that missing measure in "visible"; Phase 2 does not.
  - Which one is closer to brute force is not checked: the gap is the non-additivity of the measure on thin cells,
    not a missing verdict (the tree has one on every leaf).
- EE_COPLANAR keeps only the pencil through the crossing point; the other component (lines through the meeting
  point of the pair, at infinity for parallel edges) is ignored.
- The exact query decides on lines, not segments: the silhouette shaft has no caps at the source and receiver planes,
  so faces beyond the receiver or behind the light block. Harmless when the scene sits between the two (every other
  mode); `clipOccludersToSources` clips the occluders to the slab between them in the query (7.3), on in the scene
  bake only. Turning it on in the shadow mode is open.
- **The aperture finder's light depends on the triangulation** (found 2026-12-15): an open box over a quad, its sides
  split along one diagonal or the other, gives split trees whose light differs by up to 0.0092 at points near its
  shadow (AF, LIGHTING); the sequential solver agrees to 3e-17. Flat diagonals should change nothing. Not
  investigated; `SolverClipOccludersTest` asserts with SEQ and reports the AF gap (the clip's fans are such a
  retriangulation). Probe: `agent_verification/clip_probe.cpp 8` (untracked; built like eq_check).
- The source and the receiver must face each other (the receiver CCW about the normal towards the light, and the
  light the other way), or the mutual clipping fails ("Clipping failure", "Polygon initialization error") and the
  query answers FAILURE.
- Directional light, aperture finder: on NOISY_CUBE (planar patches) the AF trees of some back sides are hidden where
  the rays and the SEQ trees are lit (426 of 17832 probe points, `scene_check 14 2 1 … 0`); HEAD reproduces it with
  the same light given explicitly. SEQ: 0 disagreements.
- NOISY_CUBE in the lighting layout (area light: scaling0 0.2, phi 0.6, theta 0.4, radius 1.5; the cube on the
  ground), the ground query: a streak along the foot of the +x wall (x ≈ 0.497, y from −0.40 to −0.29) gets 0.75–0.94
  from the tree, against 1.0 from shadow rays (two ray tracers, no blocker at all). The AF and SEQ trees give the same
  values, on the clipped and on the unclipped occluders: a defect of the query, not of the scene bake. At
  (0.496875, −0.378886) two HIDDEN fragments are bounded by planes through edges of the cube's vertical corner
  (x ≈ 0.49, y ≈ −0.49), which no line from the point to the light passes near. Repro: `REUSE=1 GROUND=120`,
  `FRAG=0.496875,-0.378886` and `REQUERY=1` with `scene_check 14 0 1 200 256 1 5` (`agent_verification/README.md`).
  Open.
- **The silhouette optimization misses a sliver of penumbra near the edge of a small receiver** (found 2026-12-18,
  splitting the scene ground into tiles). Scene: boxes [-0.3,0.3]²×[0.3,0.6] and [0.4,0.6]×[-0.5,-0.1]×[0.2,0.9]
  under the square light [-0.3,0.3]² at z = 2. Point (-0.5167, 0.45, 0), in the penumbra of the first box, near the
  edge of the receiver tile [-1,-0.5]×[0,0.5]; reference 0.94634 (ray sampling, 1500² light samples). With
  `silhouetteOptimization` on, the tile gives 1 (SEQ) and the whole ground [-1.5,1.5]² 0.992712 (both solvers); off,
  both give 0.946362 with SEQ. `clipOccludersToSources` changes nothing. In a ray-traced split ground (36 tiles)
  170 pixels along the tile edges differ from the whole ground, by up to 1.0; with the optimization off, none. So
  `SceneBakeTest`'s split check and `split_check` run SEQ with the optimization off. Not investigated: probably an
  occluder edge dropped as non-silhouette against a receiver that is too small to show it. Repro:
  `agent_verification/tile_query.cpp`, `split_check.cpp`, built by `build_split.sh` (untracked).
- **Fixed 2026-12-30: the aperture finder under-lit small receivers** (0.65 for 0.946 on the tile above; 651 of 2422 ground
  tiles of `simple_cube` dark). A cell on the negative side of every edge of a patch was taken for hidden by it, though its
  line was free and the patch only near it (found by the beam). A patch often has one edge in the shaft, that its
  neighbour has the other way round: one of the two then "hid" any cell. A cell with a free line is no longer tested, in the
  queries that need every visible cell. `SceneBakeTest` (`checkReceiverPolygons`) compares the trees with rays.
- **Fixed 2026-12-30: a receiver with a vertex in the middle of a side** gave wrong trees with both solvers, or none
  (`degenerate_spike`, ground enlarged and not split, errors up to 1.0). Rounded to floats, the vertex was 1e-8 inside of
  the side: the polygon was not convex. `GeometryConvexPolygon::removeFlatVertices` drops them when the query starts.
- **Thin cells lost by the sequential solver, found by the ambient occlusion** (2026-12-21, `AmbientOcclusionBakeTest`: three
  triangles over a quad, the sources the faces of the box around each receiver). At 129 of 150 points the trees of the
  whole faces, those of the faces cut in tiles and the lazy tree of 7.4 agree to 1e-6 (mostly 1e-9). At the 21 others,
  one of the two bakes is off, by up to 1e-3, where the other agrees with the lazy tree. Which points changes with the
  precision, the useless edge rejection and the silhouette optimization. Not investigated.
- **The aperture finder's trees are wrong in that same scene**: 105 of the 150 points, by up to 0.47 of the hemisphere (the
  lazy tree, the sequential solver and rays agree there). The ambient occlusion mode runs the sequential solver by
  default. Not investigated; the lazy tree is a cheap reference for it.
