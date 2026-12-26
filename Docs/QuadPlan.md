# Plan: hand-quality quad topology

Status (1 December 2026): P0 and a first P1 prototype done. See "Progress" at the end. Goal set by the user: topology as clean as their hand meshes (good to reuse, edit and subdivide), with the user in the loop where the rules can't know the intent, and everything still following the history.

What "can't fail" means here, honestly: no plan removes every failure. This one is built so that every failure is known in advance, local (one region, never the whole part), visible (flagged, never a hidden tangle), and fixable by a guide stored in the history.

## Why the current basis hits a wall

Today `Builder::run` meshes each kernel face of the **finished** shape (`setupGrids`, `resolveCoaxial`, `computeLines`, `discretizeEdges`, `meshFace`), then reconciles neighbours at shared edges. Every remesher works the same way: Gmsh's quad pipeline, QuadWild, Instant Meshes, ZRemesher. They take a finished surface and guess the structure back. That is the wall: by then the intent is gone, so it has to be guessed. Rules added on top of that basis can only patch the guesses.

The new basis: **the quad layout is built by the features, in history order, next to the kernel shape**, the way a modeller builds topology while modelling. The kernel gives exact geometry. The layout gives structure. Neither is derived from the other after the fact.

## Known failure points, where they come from, and the answer

| # | Failure | Root cause | Answer |
|---|---|---|---|
| 1 | Poles and loops in places no modeller would pick | The remesher sees only the final surface; poles land where a smooth field puts them, not where intent does | Layout built by feature templates; poles only at places a template defines (corners, transitions, insertions) |
| 2 | A small edit reshuffles the whole mesh | Fields and triangulations change connectivity on tiny changes | The layout depends only on the history's structure (features, profile corners, counts), never on numbers; numbers only move points |
| 3 | Columns of two features don't meet (revolve hub vs extruded leg, the user's report) | Each feature divides itself; nothing ties one feature's edges to another's lines | Attachment constraints: where one feature meets another, its boundary lines become fixed lines of the host; the host's columns are solved to pass through them |
| 4 | Equal counts still mismatched; n-gons absorbing differences | Counts are set per feature, so they are local; the mismatch has nowhere to go | Counts per **chord** (a row of opposite edges across patches, like an edge loop), solved globally; side counts and density become targets, hand counts become pins |
| 5 | Count solve impossible, chords collapsing to 0, T-junctions | Integer constraints that conflict | Flow-based solve (min-deviation flow, as in recent quantization research), always feasible, every chord at least 1; a real conflict produces an explicit transition patch (3 to 1, 5 to 3), placed by rule or by guide, and reported |
| 6 | Kernel splits that mean nothing | OCCT splits periodic surfaces at seams, splits blends into pieces, leaves faces with no history (`newN`) | The layout lives in **feature coordinates**, not kernel faces; kernel faces are only used to project points onto exact geometry |
| 7 | Intersection curves cutting across lines at random (hole in a wall, tube into a tube, leg into hub) | A boolean knows nothing about the layout | A library of hand patterns per insertion type (hole in a patch, tube into a wall as a boxed T, boss, slot, pocket), picked by the feature's intent tag; unknown cases fall back to a flagged n-gon region |
| 8 | Fillets and chamfers meeting at corners | Corner blend faces have no clean origin in the kernel (they appear as `newN`) | A blend is a strip along its edge plus corner patches from a small set: three convex edges give 3 quads round a 3-pole; mixed convex and concave give 5-poles |
| 9 | Slivers and tiny edges | Features smaller than one quad | Size-aware layout: points closer than a fraction of a quad merge, with a warning; never a sliver row |
| 10 | Bad subdivision | Poles on curved highlights, n-gons, no support at sharp edges | Poles kept on flat areas when there's a choice; a separate subdivision output with support loops (or creases) at sharp edges, from the same cage |
| 11 | Pattern copies meshing differently | Each copy is meshed on its own | A pattern repeats its template; its copies' chords are tied together |
| 12 | Judging by eye or triangle counts (a past mistake here) | No objective measure of hand quality | The checks below, run on every change |

## What the kernel doesn't give, added at the source

- **Feature coordinates on every face**: extrude (profile position, height), revolve (angle, profile position), sweep (path, profile). Recorded when the feature builds, because OCCT's own surface parameters are arbitrary for B-splines and periodic surfaces. Revolve angles and `levelRows` already do a piece of this.
- **The profile's structure**: which sketch entity made each edge, its corners, and its tangent joins. Profile corners are layout corners. Tangent joins aren't corners.
- **Lineage through booleans**: `carryNames` already follows faces through kernel history (Modified, Generated, Deleted). Add the section edges of each boolean, with which tool face and which host face made them, so insertions know what they cut.
- **Intent tags**: hole, boss, pocket, slot, rib, fillet, chamfer. Set by the feature type, and the user can change them.
- **Edge character**: sharp or tangent, from the kernel's continuity data. Only sharp edges get support loops.
- **Lineage of every edge and point, from sketch to mesh.** A sketch entity, the profile edge it makes, the faces and edges a feature sweeps from it, the pieces a boolean leaves of them, and the mesh lines and loops on them form one chain. An intersection curve's origin is the pair it came from (tool face, host face), and both of those trace back to sketch entities. A sketch curve projected from a model edge links to that edge's own lineage, so a line drawn on a model edge is known to be the same line. The user's point: the history holds every fact about the shape, so nothing should be guessed that can be traced.

## More data the shape holds, and what each one is for

- **Principal curvature directions and sizes** (exact from the kernel's surface properties): loops follow curvature directions, as modellers do; rows are spaced by curvature; umbilic and flat regions leave the direction free.
- **Pole budget from topology.** On a closed quad mesh, the sum of (4 − valence) over all points is 8(1 − genus): a torus needs none, a box needs 8 three-poles. That sum holds for any closed quad mesh, so it's a lower bound, not a test: the measure is the excess, the sum of |4 − valence| minus |8(1 − genus)|, which is 0 when no pole is spent beyond what the shape needs. It doesn't see a 6-pole that could have been two 5-poles, so the worst valence is reported too. Convex corners call for 3-poles and saddles for 5-poles.
- **Dihedral angle and convex or concave, per edge**: sharp edges get support loops and split normals in the game mesh, and UV seams cost no extra vertices there; convexity picks the corner patch.
- **Continuity (G0, G1, G2) per edge**: tangent edges are not forced to be loops.
- **Exact normals**: exported as custom split normals, so a low-poly LOD shades like the true surface.
- **Developability (zero Gaussian curvature)**: exact unwraps for any developable surface, not only planes, cylinders and cones.
- **Thickness and medial axis**: rows across thin walls, a slot's or rib's centreline as a loop, size for LOD removal.
- **Symmetry**: mirror planes (`findMirrors`), plus the rotations that revolves and patterns already declare, give layouts that are symmetric by construction.
- **Sketch constraints as intent**: Equal gives equal counts, Concentric gives a ring, Symmetric gives a mirrored layout, Tangent gives no corner, Midpoint gives a loop through it.
- **Material boundaries**: a material change needs a loop, usually a seam too.
- **Visibility and hidden faces**: lower UV density, and removal in LODs.
- **Sensitivity to variables**: which points each variable moves, which feeds the stability check and shows what a configuration changes.

## Problems still open, cut at the root

1. **Features colliding.** Templates are local, so two holes close together, a hole beside a fillet, or a boss across another feature's loops all overlap. That is where the current mesher's merged regions and chords failed. Answer: the overlap becomes one region whose boundary counts come from the chord solve, and it's filled from proven patterns. Pattern-based quadrangulation of N-sided patches (Takayama et al., 2014) fills any patch of 2 to 6 sides whose boundary count is even. The solve enforces that parity, and larger regions are split into such patches first. That fill replaces the chords fallback.
2. **The structure itself changes as a value changes.** A hole grows across an edge, a fillet eats a face, a boss breaks through a wall: the kernel's topology changes, so the layout must change too. It can't be avoided, but it must be detected (the layout hash changes), shown ("this edit changed the layout here"), and kept local. The stability check only applies between such events.
3. **Subdivision shrinks the shape.** A cage whose points lie on the surface subdivides to something smaller on convex areas. The subdivision output has to be fitted: cage points solved so that the subdivided limit surface matches the CAD surface, with creases or support loops at sharp edges.
4. **Triangulation and tangent space in the game.** A quad can be split along either diagonal, and if the bake and the engine split it differently, normal maps show seams and shading errors. The game mesh is exported with its diagonals fixed, plus MikkTSpace tangents; the quad mesh is for editing.
5. **Geometry without history**: STEP import, and later fonts, lofts and variable fillets. With no features there are no templates, so these fall back to a field-guided method plus guides, and are marked as such.
6. **LOD suppression versus UVs.** Removing a hole in a LOD must not move the UVs around it, or one texture can't serve every LOD. So an insertion stays inside its own box region, and removing it restores the host's patch in the same UV space.
7. **Seeing the layout.** Without a view of patches, chords, poles and the pole budget, neither the user nor Claude can tell why a layout is wrong. A layout debug view comes in P1, before any template.
8. **Loops running all round versus poles.** A loop added for a small detail runs round the whole part unless it is ended, and ending it costs a pair of poles. WLG1's cone went from 174 to about 400 polygons that way. The chord solve needs a cost for each: carry the loop on, or end it with a transition near the detail. That balance is a choice of taste, so it gets a default and a guide.
9. **Placing points.** A pattern fill guarantees the connectivity, not the positions: on a thin or strongly curved region the quads can still be squashed or fold. Points are placed by a smoothing that can't fold (checked per cell), and a fold is reported as a failure, not hidden.
10. **Gaps in the kernel's history.** The lineage chain relies on OCCT reporting what made each face, and it doesn't always (a revolve's `Generated` misses flat faces; blend corners have no origin). Every gap needs our own matching, and the face identity rules already cover how.
11. **Speed.** Values are dragged live, so the layout and solve must be incremental: only the features after the edited one are redone, and the solve restarts from the last answer.
12. **The target is the user's taste.** The measures can rate a layout well that the user dislikes, as "all quads" did. The final gate of each phase is the user's verdict on real assets, and any disagreement means the measure gets fixed.

## Manual input is a signal

A guide is needed for one of two reasons, and the plan treats them differently.
- **Missing information**: the pipeline should have known. Each such guide is recorded with its case, and recurring ones become rules or new data recorded at the source. So the need for guides should shrink over time.
- **A real choice of intent**: two layouts are both valid, and the exact shape can't say which one suits the asset (8 or 12 around a hole, where a pole goes, which way a loop runs, how it will be textured or deformed). That stays the user's choice, and a guide is the right tool for it.

## Architecture

1. **Layout graph**: patches with four sides (an n-sided one only where it's flagged), plus their corners and chords. Each feature applies its template to the graph as the history runs:
   - extrude and revolve create patches;
   - cut and union apply an insertion pattern;
   - blends replace an edge with a strip and corner patches;
   - patterns repeat their template.
2. **Chord solve**: targets from side counts, density in pixels per metre, and the LOD scale; pins from hand counts and guides.
3. **Geometry**: the grid points are placed on the exact surfaces through the feature coordinates, and smoothed only inside a patch.
4. **Outputs**: game mesh, subdivision cage with support loops, UV islands from groups of patches, LODs from scaled chord targets.

The new mesher runs behind a switch. The current one stays until the new one wins on every reference part.

## The user in the loop: guides stored in the history

Guides are referenced by feature and role, like face names, so they survive edits; a lost guide is flagged, never moved silently.

- "A loop runs here": a line in a feature's coordinates.
- "Move this pole there".
- "Put the transition here".
- Pin a chord's count.
- Pick another insertion pattern.

## Checks (hand quality, measured)

1. **Against the user's hand meshes**: pole count and valence histogram, n-gons, edges in common (`tools/compare_to_reference.py`).
2. **Subdivision fidelity**: subdivide the cage twice and measure the distance and normal deviation from the exact CAD surface. A modeller's topology is good when subdivision gives back the shape, so this measures that directly.
3. **Stability**: change each parameter by about 1% and require an identical layout (same graph hash), with only points moving.
4. **Quad shape**: corner angles and aspect ratio, using the existing `topologyQuality`.
5. **Blender**: FBX import and Subdivision Surface, checked headless.

## Phases, each with a gate

- **P0 reference set.** The user hand-meshes the canonical cases:
  - plate with a hole;
  - two close holes;
  - a hole near an edge;
  - a hole in a cylinder wall;
  - a T pipe, equal and unequal sizes;
  - a boss on a plate and on a cylinder;
  - a slot;
  - a hex pocket;
  - a counterbore;
  - a chamfered hole;
  - a box with filleted edges meeting at a corner;
  - a fillet running into a hole;
  - a hole pattern;
  - a rib;
  - hub and leg (revolve plus extrude).

  Gate: the cases exist, and the checks run on them.
- **P1 layout graph, extrude and revolve templates, chord solve.** No booleans yet. Gate: plain parts match their references, and the stability check passes.
- **P2 attachments.** Gate: the Tripod body without holes or fillets matches the reference.
- **P3 insertions.** Gate: every hole and boss case, and the Tripod's holes.
- **P4 blends with corners.** Gate: the fillet cases and the whole Tripod (`tests/parts/tripod_quad_ref.anv`).
- **P5 guides** in the interface.
- **P6 subdivision output.** Gate: the subdivision fidelity check in Blender.
- **P7 LODs on chords, and UV islands from patches.**

No gate is passed by loosening a check.

## Risks that stay

- Freeform shapes and grazing intersections: they will need guides.
- OCCT's fillets and booleans can still fail.
- The pattern library will never be complete: a case it doesn't know is a flagged n-gon region and a request for a guide, never a tangle.
- The cost: this replaces the mesher. It's many sessions of work, and P0 needs the user's hand meshes.

## Feature-built layout (v4): the design, 2 December 2026

The v1–v3 prototypes analysed the finished faces one by one: the same basis as every remesher, and the zebra showed the same wall (slanted lines, uneven legs, dented subdivisions). v4 builds the layout from the history, as the plan said from the start.

**Gate.** A part counts as working only when `tools/judge_mesh.py` shows clean zebra stripes on the subdivided mesh (no bends, wobbles or pinches), even flow in the flow view, and square, even quads in the flat cage. Until then it is not working, whatever the counts say.

**1. Line families belong to features.** Every feature owns families of lines in its own coordinates, each defined once:
- **An extrude:** columns are positions along its profile. An arc or circle gives one column per 360/sides degrees, at fixed angles from the circle's own frame (its seam angle); a straight entity gives its ends. Rows are heights along its direction: its start and end, plus levels other features impose.
- **A revolve:** columns are angles, rows are positions along its profile.
- **Later:** a sweep along its path, a fillet along its edge, a hole as a ring.

A line is one position in its feature's coordinates, so it is the same line on every face the feature makes (wall, caps, pieces left by booleans). Nothing is mapped between unrelated coordinate systems, so nothing can spiral, and nothing slants.

**2. Faces know their feature.** Through their names (`hub/side/e5`, `hub/end`, split pieces `/s1`), each face knows its feature and role. Each face is laid out in its feature's coordinates:
- **A wall** is the grid of the feature's columns by its rows, cut where the face is trimmed.
- **A cap** follows its profile's template:
  - circle: circle-in-square, with the box's corners on four of the feature's angles and the ring's lines on its columns;
  - rectangle: a grid of its columns;
  - other shapes: the patterns in this plan.

**3. Attachments between features are explicit rules**, in the plan's order:
- **A level:** where B's cap meets A's wall, A gets a row at that height, an edge loop all round.
- **A snap:** A's columns within half a step of B's edge at the junction move onto it, with uneven spacing locally and lines still straight.
- **Lines carry across:** A's columns that end on B's cap continue across it in B's coordinates, as B's columns, and run on to B's end.
- **Insertions:** where an attachment isn't aligned (a tee), a ring template is inserted, with planned transitions.

**4. Symmetry.** A pattern or mirror builds its source's layout once and copies it, so its copies are identical.

**5. Counts.** Every interval between two lines of a family gets one count:
- a curve its share of the sides;
- a straight interval as few as its neighbours allow.

A cap's template ties its family intervals together (a circle-in-square ring: each quarter equals its box side). One solve; a mismatch becomes a planned transition, never a slant.

**How good hard-surface meshes merge features (research, 2 December 2026).** Sources:
- [a topology learning wiki](https://michael-vl.github.io/learning-wiki/blender/topology/);
- Blender Artists threads on [a clean hole in a cylinder](https://blenderartists.org/t/making-clean-hole-in-side-of-cylinder/537649), [a pipe junction](https://blenderartists.org/t/support-on-modeling-a-pipe-intersection-for-a-bicycle-fork/690014) and [a rectangular hole in a cylinder](https://blenderartists.org/t/how-to-make-rectengulare-hole-in-subsurfaced-cylinder/1101157);
- search summaries of Polycount answers (the site blocks automated reading);
- [Rhino SubD](https://docs.mcneel.com/rhino/8/help/en-us/seealso/sak_subd.htm) forum advice.

The rules they agree on, and what each means for v4:
- **An opening takes a block of the host's grid (the key rule).** Modellers match the intersecting shape's segment count to the host so the joint "resolves as all quads", using "the existing cylinder wall geometry as support". The method: a block of a × b host cells is taken out, and its boundary, with 2(a + b) points, becomes the opening's outline. The host's loops then run straight round the opening, and the branch's columns are the block's boundary points. So in v4 an attachment never sends rays or slants lines. It chooses a block of the host's family cells that covers its footprint, snaps the host's lines bounding the block onto the footprint's extremes, and gives the branch 2(a + b) columns, one per block boundary point. The branch's side count follows from the host, or the host's local step is adjusted to fit the branch.
- **Equal sizes, equal counts.** Two equal pipes use the same count. Unequal ones differ (16 to 12 in one example) and the difference goes into a planned redirect, not a slant.
- **Enough geometry round an opening.** "Pretty hard to cut a hole that subdivides nicely without at least 10 sides". Lumps come from the pull of the missing faces, so an opening gets a ring of quads round it (an inset), and the cylinder needs more than 8 sides.
- **Poles.** A 90-degree turn of flow is a 3-pole and a 5-pole pair. Density is reduced by a 3-5 redirect and raised by a three-to-one. Poles go where the surface is flattest; never 6 or more. Star points (over 4 edges) cause shading artefacts.
- **Even spacing.** Quads that change size suddenly give a wavy silhouette once subdivided.
- **Sharp edges.** Sharp edges need a support loop close by, or a crease. Creases work best on clean quads and need loops nearby.
- **Order.** Block out the major forms and resolve the topology at the lowest level first; support loops come last. In v4 terms, the coarse family lines and blocks first, then counts, then support loops for the subdivision output (P6).

**First milestone: hub and leg** (`tests/refparts/17_hub_and_leg.anv`, two Z extrudes and a union). Expected result:
- the hub's 24 columns at fixed angles, the two nearest the leg snapped onto its sides;
- a row round the hub at the leg's height;
- the hub's columns over the leg carried along the leg's top and bottom;
- both caps circle-in-square;
- the bottom split by the hub's circle into the hub's cap and the leg's.

Then the plate with a hole, the boss on a cylinder, the tees and the fillets, each passing the gate before the next.

## Progress

**Field-guided layout (`src/qfield.cpp`, `argon_tests --qfield <part|dir> [out]`), 13 December 2026.** The fallback the plan expects for shapes without usable history, built as a prototype beside v4. It needs no feature templates: it reads only today's game mesh and the kernel edges.
- **Steps:**
  1. A finer triangle mesh.
  2. A 4-direction cross field, held to the kernel edges and pulled weakly toward curvature directions (the "shader" input).
  3. Poles where the field turns round a vertex.
  4. Lines traced from the poles and from kernel corners, which cut the surface into patches.
  5. Counts solved per patch.
  6. Each patch filled through a harmonic map.
- **What made it work:**
  - **Unit-length flow.** The smoothest linear field gathers a disc's four 3-poles near the middle. 30 implicit steps of a flow toward unit length move them to the textbook square at 0.65 r.
  - **Corners at poles counted in field turns.** A 3-pole's wedge is about 120° but one quarter turn.
  - **3- and 5-sided patches,** filled as that many grids round a middle pole: side = sum of the two spokes beside it. Three sides are mapped onto a hexagon of parallelograms, which is always convex.
  - **Each arrival at a pole claims the pole direction nearest it,** so two poles are joined by one line, not a lens.
  - **Rings are cut by carrying on the lines that meet their rims.**
  - **Layout edges are matched by their whole path.**
- **Results:** 4 of 4 reference parts tried, closed quads, checked in Blender (UVs, no open edges):
  - block: 6 quads;
  - cylinder: 162 quads, poles only at the 8 cap poles;
  - plate with a hole: 160 quads, 8 five-poles round the hole;
  - hub and leg: 219 quads.
- **Real parts (`tests\parts`, 15):**
  - **ok (1):** text_a_line_along_hole, 52 quads.
  - **Laid out with holes in the mesh (6):** chamfer_cut_split_wall, text_eight_two_holes, tripod, tripod_fillet_set_sides, fillet_circle_in_meters, thin_folded_arc. They have 2 to 201 patches with 6+ corners, which aren't filled, round fillets and where lines meet.
  - **Counts didn't settle (2):** curve_on_origin_ref and wlg1. Patches with opposite sides off by one form a chain, and the solve runs away (3816 vs 3815).
  - **Bad input (3):** two non-manifold game meshes and one part that doesn't build.
  - **Over 4 minutes (3):** mirror_fills_cut, thin_spline_corners, tripod_quad_ref. The field mesh reaches 400k triangles on big parts. It should be sized to the part's smallest features, not one length for the whole part.
- **Next:**
  - Size the field mesh to the features.
  - Merge or split 6+-cornered patches: add a line from the corner that breaks the count.
  - Solve the counts as one integer problem over the whole part, not patch by patch.

**v4, feature-built (`src/flayout.cpp`, `argon_tests --flayout <part|dir> [out]`; judge with `tools/judge_mesh.py`).** Gate: cage, zebra and subdivided flow all clean, judged by eye. 10 of 22 reference parts pass:
- cylinder, block, hub and leg;
- plate with a hole, two close holes, hole near an edge, boss on a plate, counterbore: an opening takes a block of the plate's grid (1.4 r square), concentric circles share the biggest block, and blocks that nearly meet keep an even strip between them (one shared line would make 6-poles);
- boss on a cylinder, unequal tee: a feature meeting a wall takes a tight block of k host cells a side (the fewest that leave 0.25 r round the meeting curve). The host grid stays whole, the guest gets 4k sides, and the ring is one quad per host cell edge. The meeting curve is exact (line–surface roots), shared by the ring and the guest's wall.
- Support loops (`ANVIL_SUPPORT`, the subdivision cage): a thin ring next to the meeting curve, thin rows at both ends of the guest's first cell, none beside a block's own (smooth) lines.
- Slot: arcs are a curve type of their own (an angle family with two ends). A closed outline of lines and arcs takes a block (outline's box plus 0.2 of its smaller side), the plate's lines run through the outline's straight ends, each block corner meets the nearest arc point facing it, and the ring pairs the block's edge nodes with the outline's nodes in order. The slot's straight sides stay one long quad, like the plate's other long cells: density along straight spans is still open.
- Hole through a tube: one circle meeting two coaxial walls gets the same block on both (k from the wall that needs most), and its wall runs between the two curves; the tube's end rings pair one to one.
- Hex pocket: slanted outlines take a block too (each block corner takes the nearest vertex, other vertices get a host line across the side they face); a polygon cap is N/2 rhombi round a 3-pole.
- Rib: cap cells holding none of the face are skipped.
- Patterns and mirrors: a copy is its feature with a moved frame (`Build.copyMoves`), and all copies of one feature share their lines (`syncCopies`), so they lay out alike.
- Revolves: the angle round the axis is the feature's "height"; full turns wrap; a curve ending on the axis gets a circle-in-square pole cap in a disc domain (sphere, cone ends). Outside axes come from `Build.revolveAxes`.
- Free curves (Bézier, NURBS, ellipse, equation): a polyline from the sketch, position = length fraction, count by turning.
- Blends: 3D patches whose sides are kernel edges sampled by their own parameter (neighbours get identical points). Edge blends are strips on the wall's columns (rail level or upright, partial or closed); fillet rows split in two halves so a corner Y meets their ends; cells a blend's end rounds off (wall or cap) become a quad whose corner is the cut's middle. Caps use their real rim radius.
- Carrying is bounded: a feature passes on only its own lines (`given` marks the rest), and a straight profile spreads its lines to every parallel side (`spreadStraight`). Unbounded carrying multiplied the Tripod's lines from 23 thousand to 142 thousand in one pass (copies fed back rotated); now they settle at 3,569 in two passes. Every passing part kept its exact quad count.
- **20 of 22.** Still failing: equal tee (meets only partly), fillet into hole (a hole through a wall and a fillet).
- **Tripod:** reads everything now; stops at its base cap, whose outline mixes arcs and free curves (three lobes). Next: a layout for general outline caps.

**P0** (`argon_tests --refparts <dir>`, parts in `tests/refparts`): 22 parts in mm, each also saved as today's FBX. Waiting for the user's hand meshes.

**Layout v3** (same entry points; it replaced the 2.5D-only versions below). Every face is a 2D domain: a plane as it is, a cylinder or cone unrolled, others by their own coordinates scaled to lengths. The kernel's edges are atoms, shared exactly by the two faces they bound, so no geometric matching is needed. A side of a patch records where along its edge it starts and ends, which keeps closed edges (circles, a torus's seams) unambiguous.
- **What made it converge:** positions mapped through differently shaped faces never come back exactly, so a node sent round a loop of faces came back slightly elsewhere and made another, for ever. Two changes fixed it:
  - a new node within 4% of an edge's length of an existing one reuses it;
  - rings and four-cornered faces pair nodes by order, with slightly slanted lines where two sides' nodes don't face each other.
  
  Flat faces keep spokes round holes (no box): two boxes of different sizes on a counterbore's two sides fed each other new lines.
- **Results:** 16 of the 22 reference parts. New since 2.5D: the boss on a cylinder, the chamfered hole, the truncated cone, and the torus (a clean 24 × 24 grid).
- **Still unsupported:**
  - **Tees and the hole in a tube wall:** with every line carried on, the main pipe's columns all have to enter the branch hole, and the counts can't match. These need transitions, where a loop ends near the branch with a pole pair: open issue 8.
  - **The sphere and the filleted corner:** their poles are degenerate edges, which need a polar or cube-sphere pattern.
  - **The fillet running into a hole.**

**Later the same day:**
- **Transitions.** Rings on curved faces anchor on corners only and end the other lines in 3-to-1 transitions: three intervals on one side meet one on the other through two 3-poles, as a modeller ends loops. Flat faces keep plain pairing, since transitions inside long thin spokes looked worse than the spokes.
- **Three-cornered faces** get a Y: three quads round a 3-pole.
- **Sphere faces** use a stereographic domain, so a pole is an ordinary point.
- **Results:** still 18 of 22 reference parts. Hole in a tube wall and unequal tee now pass, with honest messages on the other 4. On the user's real test parts, only 1 of 13 lays out (Tripod: ring counts; WLG1: a cone tip).

**The finding that decides the next step:** quad parity is global. A three-cornered face needs an even count round it. Adding a node to fix it there only moves the odd count to the next face, and the filleted box corner ran for ever. The same holds for rings whose counts can't match. Placing nodes by geometry (rays, fractions), face by face, can't settle counts that the whole part decides. So the next step is the plan's own core, not more patterns:
1. Build the coarse layout as topology only: patches and their corners, with each line's count unknown.
2. Solve every count at once: every chord, with parity and the 3-to-1 limit as constraints, transitions placed where the solve says.
3. Place the points last.

What exists now carries over as is: the patterns, the domains, the shared edges and the surface guard.

**The count solve, done as a T-mesh (same day, commit `6ebe774`).** Patterns no longer carry points across faces: each one places only its structural points (its corners, and where rays from corners land). Any other point on a patch's side is a T-junction, and the side becomes a chain of pieces. One solve over the whole part sets every piece's count so that each patch's opposite chains add up the same. A T-junction then lands on a grid line, and the patch still meshes as a plain grid. The solve has two steps:
- the continuous closest answer (weighted projection; curves keep their share of the sides, long straight pieces give first);
- exact whole numbers by fraction-free elimination: each equation is solved for a straight piece, rows are divided by their common factor, and a remaining factor is a parity condition met by moving a free piece.

Results:
- **19 of 22 reference parts,** the most so far, with much lighter meshes: the unequal tee went from 388 to 292 quads, the boss on a cylinder from 448 to 342, the hub and leg from 174 to 118.
- **The filleted box corner now lays out as a modeller would:** lines along each fillet strip, a Y at the spherical corner, flat faces one quad each, 4 irregular points.
- **Still failing:** the equal tee and the fillet running into a hole (points off the surface: a coarse patch crosses a face's boundary), and the whole sphere.
- **Real parts:** still 1 of 13. The Tripod now finds a pattern for every face and fails in the solve.

Next, in order:
1. **Columns that line up within a face.** T-junctions let a wall's columns kink where they cross a row (the hub's wall at the leg's height). Inside one face's grid, a point can still carry straight across as a line: the coordinate maps to itself, so it can't spiral.
2. **A real integer solver.** Replace the greedy raise-a-free-piece repair, which cycles when a choice lowers another count, with min-cost flow as in recent T-mesh quantization work.
3. **Better coarse layouts for complex faces.** The Tripod's bottom became one four-cornered patch with 16 pieces on one side against one arc. Faces should be cut along rays from their corners and features first.
4. **The remaining shapes:** a cube-sphere for whole spheres, and cone tips.

**Next round (commits `80c933c` to the polar domains):**
- **Grids carry lines across.** On flat faces and notched walls, grids carry lines straight across with exact points: no snapping, and no spirals since nothing else carries lines. A fillet strip or a plain pipe wall stays one patch, because lines carried along it would turn into the next faces and force pieces to zero.
- **Corners.** A corner is measured over a short window, and a short curved piece that turns 60° or more is a rounded corner, a node at its middle.
- **Faces with more than four corners** that aren't rectilinear are cut, between two corners by a straight line in their domain, into four- or three-cornered pieces. The cut is an atom of its own.
- **The solve.** Curves hold their counts (weight 50 against 1), and each equation is solved for the piece with the most slack.
- **Poles.** A face with a pole uses a polar domain round it, exact for a cone.
- **New measure, coarse quads:** quads whose middle lies far off the surface for their size, meaning too few divisions.

Results:
- **Reference parts: 21 of 22.** All pass except the whole sphere. Only the equal tee has coarse quads (12): its cut lines tie the pipe's circles to the branch.
- **Real test parts: 3 of 13.**
  - **Tripod:** points off the surface, on its cut curved walls and cones. A concave four-cornered piece spills out of its face. It needs to be cut again through its sides' middles, which needs a face to use part of an edge (an atom split at a point) — not supported yet.
  - **Tripod variants:** counts squeezed to zero.
  - **WLG1 and a spline part:** "a node off its outline", after their poles now work.
  - **Others:** holes that aren't star-shaped, and faces with holes and many corners.

**Then (`1f65bf3` onwards):**
- **Edge splitting.** An edge can be split where a face is cut, in every face that uses it (child atoms, each a range of the parent). A four-cornered piece whose patch would spill out of it is cut again through the middles of two opposite sides.
- **Fit check.** Every patch's corners and its Coons middle (½, ½) must lie inside its face, else the face is reported with its type and corner count. This replaced flaps sticking out of the Tripod with a clear message.
- **Results:**
  - reference parts: still 21 of 22, all fitting;
  - real parts: 1 of 13 with the fit check on (before it, 3 passed only because the guard missed patches lying outside their faces).
- **The Tripod's blocker:** banana-shaped four-cornered pieces on its cylinders and cones (strips strongly bent in their domain), where no straight cut between side middles stays inside and a Coons fill folds. Next: cuts that follow the face's shape (polyline cuts), or a harmonic fill that can't fold, then the fit check again.

**Faces the Tripod needed (same day):**
- **Reflex corners** are continued into the face (the incoming edge's line runs on to the far side) and cut there.
- **Concave notches** (a hole cut by a face's edge) are fanned: lines from the face's corners toward the notch's centre, cut where they meet the arc. This also applies to four-cornered pieces that spill.
- **Outlines with one or two corners** (a bell, a lens) get corners added to make four.
- **Straight pieces that share a patch side** ask for counts in proportion to their length, weakly, so lines across don't slant. That costs density: the filleted box corner went from 96 to 216 quads.
- **Debug:** `ANVIL_LAYOUTBMP=<dir>` draws each face that doesn't fit (its domain outline, corners and patch quads), and the pieces with points off the surface.

**Tripod status:** every face finds a pattern and passes the fit check. The mesh is closed, and renders almost whole and clean. 156 check points remain off the surface: thin, bent strips on the legs' round ends, where lines across a strip leave it by a hair. That's a real overlap, so the guard stays. The fix is a fill that keeps each row inside a thin strip (place interior points along the strip, not by a straight Coons blend), or cutting such strips again.

**After that:**
- **Fill.** A patch is filled by a Coons blend and then smoothed (a discrete harmonic fill), which follows bent strips.
- **Fit check.** Straight patch sides must also run inside their face, which caught the Tripod's bottom: a ring's radial lines crossed the necks between its lobes.
- **Rings** also anchor at an outline's necks.
- **Bridges.** A face with one hole whose outline has more than four corners or necks round the hole is bridged: the hole is joined to the nearest visible outer corner by a cut used both ways, and the corner cuts take it from there. A hole that is one closed edge is reached at its own seam vertex, since the wall beside it sees that edge unrolled.
- **Opening closed edges.** A closed edge can be opened at a point where every face sees it closed (`openAt`).
- **Tripod now:** its bottom is bridged, and the run stops at "a quad side between nodes that aren't neighbours on their outline", probably a bridged outline whose path round the hole and back along the same cut confuses the chain walk. The farthest point off before the bridges was 3.4 mm: real misplacement, not rounding.

**Latest (`94bf928`):**
- **Bridges** use two cuts from opposite corners, so no outline ever touches itself.
- **Closed edges** split into two open ones (works in a flat face and in an unrolled wall alike).
- **Results:** reference parts 21 of 22; real parts 2 of 13.
- **The Tripod** passes the fit check but has 1190 points off the surface, the farthest 2.9 mm. Its bottom (three lobes round the bore, plus the slot) finds no two corners that see the bore from opposite sides. It needs cuts from the bore toward the necks first (the user's own reference cuts it along its symmetry lines, as `findMirrors` does in today's mesher), then the corner cuts.

**P1 prototype** (`src/layout.cpp`, `argon_tests --layout <part or dir> [fbx dir]`, `tools/render_layout.py` to look at them). The layout is a coarse all-quad mesh (patches); each chord takes the largest count its sides ask for (a curve its share of the feature's sides, a straight side one), so the result is quads by construction, with no T-junctions and no n-gons.
- Scope: 2.5D parts only. Flat faces square to one direction are regions in 2D. The outlines the walls stand on are profiles, shared by the two regions at the wall's ends, so a node one region adds appears in the other and runs down the wall. Passes repeat until no region adds a node.
- Region patterns:
  - **Rectangular outlines with rectangular holes:** a grid through every node.
  - **A rectangle with round or slanted holes:** cut halfway between the holes; each cell is a ring from its edge to its hole. The ring connects nodes along rays from the hole's middle, and a node snaps to one within 12 degrees on the other side, which keeps a hex's corners from making slivers.
  - **A round or slanted outline alone:** a box at half size inside, gridded, with a ring around it.
  - **Two outlines:** a ring.
- **Guard:** every mesh point and every point halfway between them must lie on the part, by the kernel's classifier and then by distance, since the classifier misreads points on a round face's seam. That guard caught a hub and leg laid out through the material.
- **Results:** 10 of the 22 reference parts. None of the 10 uses a pole beyond what its shape needs, and all are closed quads:
  - plate with a hole: 0 poles;
  - slot: 0 poles;
  - counterbore: 0 poles;
  - hex pocket: 8 three-poles, at the box's corners, as the box itself needs.
- **Open issues:**
  - Two holes in one plate get four 6-poles where the cells meet (the budget there is 8). Which layout is right is a question for the user's reference.
  - Spokes from a small hole to a big plate are long and thin.
  - Quad counts are 2 to 3 times today's n-gon counts, since the hole's count runs on round the plate: that's the price of all quads.
  - Not handled yet:
    - walls that span several levels (rib, hub and leg);
    - round walls across the main direction (tees, bosses on cylinders);
    - blends;
    - revolves (sphere, torus, cone).
