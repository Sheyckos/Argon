# Icons

One SVG per command, so a button placed on several tabs uses the same file. The app reads the SVGs from this folder while it exists, and otherwise from the copy the build puts next to the exe. Tools > Reload icons (Ctrl+Shift+R) reads them all again, so a redrawn icon shows without a build or a restart. It supports what Figma exports for icons; shapes such as `line` and `polygon` aren't drawn, so export them as paths.

- **Names:** lowercase with hyphens. The first word is the kind of command, not the tab it sits on.
- **Size:** `viewBox="0 0 24 24"` for every icon.
- **Content:** simple shapes with plain or gradient fills, and no text or embedded images.
- **Lines:** the outer outline is a 1.8 stroke in `#626262` at 0.32 opacity, masked so only the outside half shows. Inner edges are 0.3. Accent lines, such as an axis, a mirror line or a path, are 1.
- **Sketch icons:** geometry is a 2 stroke in white at 0.35, points are `#D9D9D9` circles of radius 2, and construction lines are a 2 stroke in `#696969` at 0.35.
- **Constraint icons:** a small glyph near the center, as a 1 stroke in white at 0.35.
- **View icons:** the same cube in each mode, wherever the mode applies to a model, with overlay lines 1 wide.
- **Color:** on feature icons, blue is what the feature creates or changes, and gray or white is what already exists. In a pattern or mirror, the gray `doc-part` stair is the source and the blue ones are the copies.
- **3D angle:** use the axes of `feature-extrude`: (6.65, 3.99), (8.05, -4.99) and straight up.

## Commands in Anvil today

**App:** `app-anvil` (the title bar's logo), `app-anvil-exe` (the exe's icon: the anvil on a dark tile, so it shows on light backgrounds too; the build makes `anvil.ico` from it), `file-anv-part` (.anv files' icon in Explorer: the app draws it at start and on Reload icons, cropped to what the SVG draws, so its empty margin doesn't matter), `file-anv-assembly` (.sasm files' icon in Explorer, drawn the same way)

**Documents and tree:** `doc-part`, `doc-assembly`, `tree-folder`, `tree-sketch`, `tree-variable`, `tree_chevron_right`, `tree_chevron_down`

**File:** `file-new`, `file-open`, `file-open-recent` (a first version by Claude, to redraw), `file-save`, `file-save-all`, `file-save-as`, `file-export-fbx`, `file-export-gltf`, `file-rebuild`

**Edit:** `edit-undo`, `edit-redo`, `edit-delete`

**Features:** `feature-extrude`, `feature-extrude-cut`, `feature-revolve`, `feature-sweep`, `feature-loft`, `feature-fillet`, `feature-chamfer`, `feature-draft`, `feature-plane`, `feature-axis` (a first version by Claude, to redraw), `feature-mirror`, `feature-pattern-linear`, `feature-pattern-circular`, `feature-box`, `feature-cylinder`, `feature-cone`, `feature-sphere`, `feature-torus`

**Surfaces** (by Claude, from the feature icons, amber for a surface): `surface-extrude`, `surface-revolve`, `surface-sweep`, `surface-loft`, `surface-offset`, `surface-knit`, `surface-thicken`

**Sketch:** `sketch-new`, `sketch-exit`, `sketch-select`, `sketch-line`, `sketch-rectangle`, `sketch-rectangle-centerpoint`, `sketch-rectangle-parallelogram`, `sketch-circle`, `sketch-arc-3-point`, `sketch-arc-centerpoint`, `sketch-slot-straight`, `sketch-slot-straight-centerpoint`, `sketch-slot-arc-3-point`, `sketch-ellipse-centerpoint`, `sketch-curve-bezier`, `sketch-curve-nurbs`, `sketch-curve-equation`, `sketch-polygon`, `sketch-point`, `sketch-convert`, `sketch-construction`, `sketch-snap-grid`, `sketch-offset`, `sketch-mirror`, `sketch-pattern-linear`, `sketch-pattern-circular` (these three first versions by Claude, to redraw), `sketch-trim`, `sketch-dimension`

**Constraints:** `constraint-coincident`, `constraint-horizontal`, `constraint-vertical`, `constraint-parallel`, `constraint-perpendicular`, `constraint-collinear`, `constraint-equal`, `constraint-tangent`, `constraint-midpoint`, `constraint-concentric`, `constraint-on-curve`, `constraint-fix`, `dimension-diameter` and `dimension-radius` (first versions by Claude, to redraw)

**Mesh:** `mesh-reset-seams` (a first version by Claude, to redraw)

**View:** `view-cad`, `view-triangles`, `view-quads`, `view-uv-checker`, `view-wire`, `view-edges` (a first version by Claude, to redraw), `view-wireframe` (a first version by Claude, to redraw), `view-seams`, `view-uvs`, `view-grid`, `view-planes`, `view-origin`, `view-reflections`, `view-hidden-lines`, `view-surface-limits`, `view-orthographic`, `view-frame-all`, `view-normal-to`, `view-variables`, `view-temporary-axes` (a first version by Claude, to redraw), `view-scene` (the Scene panel: cone, cube and ball; a first version by Claude, to redraw)

**Settings panel rows** (first versions by Claude, to redraw): `pm-depth`, `pm-flip`, `pm-angle`, `pm-count`, `pm-spacing`, `pm-axis`, `pm-reference`, `pm-edges`, `pm-profile`, `pm-path`, `pm-features`, `pm-radius`, `pm-sides`, `pm-position`

## Planned commands

These have no button until the feature exists.

**File:** `file-drawing`, `file-print`, `file-print-pdf`

**Sketch:** `sketch-arc-tangent`

**Added by Claude, to redraw:** `view-planes-base`, `view-planes-user`, `view-sketches`, `dimension-link`, `tree-body-solid`, `tree-body-surface`, `feature-boolean`, `feature-delete-body`, `feature-delete-face`, `feature-split-line`, `feature-shell`, `assembly-component`, `assembly-mate`, `assembly-insert`, `assembly-edit-part`, `file-new-assembly`, `sketch-picture`, `constraint-intersection`, `sketch-path-length`, `sketch-formula`, `sketch-show-equations`, `dimension-text-above`, `dimension-text-level`, `dimension-text-along`, `dimension-arrows-outside`, `dimension-arrows-inside`, `dimension-arrows-auto`, `dimension-centered`, `dimension-offset`, `view-section`
