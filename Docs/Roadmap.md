# Argon roadmap

The end goal is a fully functional, well-built program for modeling hard-surface game assets. Update this file as work lands. Numbers must come from real test runs.

## Definition of done
- Random parts: at most 0.5% produce a mesh failure or a failed check, across several seeds. Rejected edits are fine if the app keeps the last good result and explains why.
- A bad mesh can't be exported without an explicit warning. Done.
- Every interface control has been exercised for real, not only rendered.
- Modeling works from a blank file through to an FBX that opens correctly in Blender, with no hand-editing of project files.

## Current numbers
`argon_tests 1000 <seed>`, for seeds 777 and 2024:
- Named checks all pass (1221), with 9 regression parts in tests/regress.
- No primitives since 2026-11-12: random shapes are sketch-made blocks, cylinders, cones, spheres and tori (extrudes and revolves).
- Random edits of the block, cylinder, cone stack: 0 failures in 1,995 built, with 5 rejected (boolean failed).
- Random parts across all shapes, booleans, and blends: 9 failures in 1,007 built (0.89%) and 2 in 1,049 (0.19%), with 399 and 381 rejected; 0.53% over both, against 2.1-2.9% before. The random parts don't include sweep, loft, or patterns yet.
- Failure types across both: 5 non-manifold edges (2 also with UV overlaps of 4 px or more), 2 open edges, 2 density errors, 1 inverted, 1 UV overlap under 0.5 px. No mesh failures.
- Fixed in this round: empty cuts and intersects rejected, corners split by approximate curves merged, cones flattened from real points near the tip, results with edges straying from their faces rejected, sphere rows split where flattening makes chords cross the outline.
- Known: a near-collinear boundary point on a sphere and cone seam makes a sliver on both faces (non-manifold), seen in two seeds' parts.
- `--uitest` covers 233 steps, and `--selftest` passes on all presets.
- Blender imports every sample FBX with correct size, closed meshes, and quads intact.

## Next, as asked by the user
1. Clean quads everywhere (phase 2's next steps), then the remaining random-part failures. Known: WLG1 has 6 open edges on extrude1's flat sides at x = ±6.5 mm, there before the 2026-11-18 mesher work (same with it switched off); not yet explained.
2. Surface features: extrude, revolve, sweep, loft, thicken, knit and offset are in (Surfaces tab). Still to do: up-to ends for surface extrude, cut with a surface, trim and extend, drafts on sheets (fillets and chamfers on sheets are in), and an FBX check of sheets in Blender.
3. Seams on any mesh edge. Mesh edges where two faces meet take Remove seam / Make seam, and rings round one axis join as one strip (2026-12-17). Seams inside a face (adding a lengthwise cut, or cutting a strip narrower) still need a stored form that survives the grid changing.
4. Sketching on curved faces isn't supported, and is unlikely to be needed soon.
Also open: one unexplained orbit self-test failure (preset 2, exit 7), which didn't repeat in 10 more runs of that preset. And one `--uitest` failure, exit 45 (two clicks should draw a circle on a face), which didn't repeat in 6 more runs. Two more on one build, exit 103 and exit 13 (dimensioning a line should open the value prompt), with 6 clean runs on that build. And exit 32 (clicking Z on the gizmo) once on the mockup layout's build, with 3 clean runs after. Then exit 10 (two clicks with the rectangle tool) and exit 14 (typing 3 in the dimension prompt) once each on the axis build, with 5 clean runs on it. A real mouse moving over the test window may disturb these runs, but that's unproven.

## Phases
1. **Reliability:** in progress. Remaining: the failure types above, then why so many random parts get rejected, and separating empty results from real kernel failures.
2. **Clean quad topology:** in progress. Done: walls, rings between matching circles, caps merged into quads, blends round a hole as one ring with the hole's count, and flat faces (2026-11-18): lines carried across flat faces, rings round holes, a cell per hole for patterns, grids on four-cornered faces, chords elsewhere. On WLG1 flat faces went from 233 triangles to 11 (odd faces paired across the part by edge loops); each one left is the single triangle of an odd face whose neighbours are all curved. Curved faces cut by holes (2026-11-18): boxes with rings and loops on cylinder and cone walls, cut cells merged into regions meshed like flat faces; the tee sample is all quads. WLG1 overall: 2314 quads + 416 triangles before this work, 2931 + 58 now (flat 11, freeform 21, cylinder 24, cone 2). 2026-11-18 evening, from the user's Tripod (tests/parts/tripod.anv): rings and rows with spread transitions replace the chord fallback round holes and on unequal four-sided faces. Still poor there: faces with neither a hole nor four corners (chords), transitions bunching where an edge can't take points (curves on other walls), the leg's front face. Topology score (`--diag`, lower is better): Tripod 600 (irregular 326, fans 22, slivers 78), WLG1 1456; on the measure as first written, the mesh changes took Tripod from 1076 to 645. WLG1's worst faces are the cone with 25 bosses (324) and the notched ring (308). Next: (b) faces without holes or four corners, and these two; (c) curved faces' grids meeting along an edge still leave irregular points in their strips; (c) pair odd flat faces whose neighbours are all curved through a new column along the wall; (b) the remaining curved-face triangles (WLG1's extrude6 walls, revolve4, fillet corners where three blends meet); (c) cleaner flow on irregular flat faces like WLG1's notched ring, and on dense boss fields, where cuts meet at many-sided points.
3. **Safe to use:** undo and redo, export warnings, crash guard, autosave and recovery are written. Clicking through them for real is still to do.
4. **Interface proof:** driven tests of every control, plus a usability pass. `--uitest` drives selection, N, shortcuts, dimensions, planes, seams, and dragging. Prompt buttons and pick modes for sweep, loft, and patterns aren't driven yet.
5. **Modeling depth:** variables, sketches, constraints, extrude with end conditions, revolve, sweep, loft, plane features, mirror, linear and circular patterns, and references to the model, and draft (neutral plane) are in. Next: offset, shell, suppress, and blends as pattern targets.
6. **Interface:** SolidWorks-style layout is in. Next: real docking (needs ImGui's docking branch, ask before downloading), an optional custom title bar, hover highlights in sketches.
7. **VR:** a possible later front end over the same core.
8. **Pipeline:** STEP import, per-feature UV density, locked UV layouts, game engine export presets.
9. **Packaging:** a release folder that runs anywhere, without the source tree.

## Known weak spots
- A kernel crash is caught, but memory held by that attempt leaks. Fine for rare events.
- Sphere meridian seams still draw red though hemispheres don't actually cut there, so the view overstates seams on spheres.
- Faces whose boundary tangles fall back to outline-only triangulation, which loses grid lines and exact side counts there.
- Curve refinement adds vertices beyond the requested side count where a low-resolution outline would cross itself.
- A line ending "On curve" in the middle of another looks closed but doesn't close a profile, because profiles don't split a line there.
- A freeform fillet only follows its neighbors on a full ring between cylinders or cones. Elsewhere it keeps its own grid, and triangles can appear beside it.
- Loft side faces are named by order, so settings on them can shift if a profile's edge count changes.
