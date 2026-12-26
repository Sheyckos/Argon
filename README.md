# Argon

A parametric CAD tool for modeling game assets, for Windows. The feature history stays editable; the game mesh and its UVs are derived from it, with a consistent UV scale and a side count you choose per shape.

It's a working prototype. Current numbers, known weak spots and what's next are in [Docs/Roadmap.md](Docs/Roadmap.md).

## Download
Get the zip from [Releases](https://github.com/Sheyckos/Argon/releases), unzip it anywhere and start `Argon.exe`. Windows 10 or 11, 64-bit. The program isn't signed, so Windows may warn the first time.

## What it does
- Sketches with constraints, dimensions and variables; extrude, revolve, sweep, loft, fillet, chamfer, draft, shell, mirror and patterns.
- Surface modeling alongside solids.
- Game meshes in quads, with stable face names, seams and packed UVs.
- Materials, including node graphs, and a path-traced Rendered view.
- Export to FBX, checked by importing into Blender, and to glTF.

## Build
You need Windows 10 or 11 and Visual Studio 2026 Community with the C++ desktop workload, which includes CMake and Ninja. `build.ps1` expects it in its default folder.

The dependencies aren't in this repository. Put them here:

| Folder | What |
|---|---|
| `third_party/occt/opencascade-8.0.1-vc14-64` | OpenCascade 8.0.1, prebuilt for VC14 64-bit |
| `third_party/occt/3rdparty-vc14-64` | OpenCascade's matching bundle of third-party libraries (FreeType, TBB and jemalloc are used) |
| `third_party/imgui/imgui-1.93.0-docking` | Dear ImGui 1.93.0, docking branch. `build.ps1` patches it in place |
| `third_party/MicroTeX` | [MicroTeX](https://github.com/NanoMichael/MicroTeX), commit `0e3707f6dafebb121d98b53c64364d16fefe481d` |
| `third_party/oidn-2.5.0` | Open Image Denoise 2.5.0's DLLs, directly in the folder: `OpenImageDenoise.dll`, `OpenImageDenoise_core.dll`, `OpenImageDenoise_device_cpu.dll`, `OpenImageDenoise_device_cuda.dll`, `tbb12.dll` |
| `assets/lut/AgX_Base_sRGB.cube` | Blender's AgX table (GPL), copied from a Blender install: `<version>/datafiles/colormanagement/luts/` |

Then:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File build.ps1
```

The app is `build\bin\Argon.exe`. Keep the DLLs and folders beside it.

## Use
- Click a plane's outline, or its row in the tree, to sketch on it. Click a flat face, then Sketch, to draw on it.
- Extrude or Revolve turns the last sketch into a solid. Click an edge for Fillet, Chamfer and seam options.
- Click anything to get its value prompt. Type a number or an expression like `width/2 + 1`.
- Variables: Features tab > Variables. Hover a field's label to see the name other fields can use, like `cylinder1.height`.
- Right or middle drag orbits, Shift pans, the wheel zooms. Escape cancels a tool or leaves a sketch.
- View tab: CAD, Triangles or Quads.
- A part saves as `.xprt` and an assembly as `.xass`. Older `.anv` and `.sasm` files, like the parts in `tests`, open too.
- Export FBX writes meters, Z up, with one UV layer, as quads unless "FBX quads" is off.
- UV colors: green is exact, redder means more stretch.

## Test
- `build\bin\argon_tests.exe 1000 12345 samples` runs named cases and random edits, and writes one FBX per case to `samples`.
- `blender -b --factory-startup --python tools\check_fbx.py -- samples` imports each FBX and reports what arrived.

## Finding your way in the code
[Docs/CodeMap.md](Docs/CodeMap.md) says where things are, and [Docs/Design.md](Docs/Design.md) why they work the way they do. The rules the code relies on:
- The history is the only source of truth. Mesh and UVs are never edited by hand.
- Names come from feature and role, never from kernel order. Splits keep the root name.
- A failed rebuild keeps the last good result.
- All faces divide shared edges the same way, using bit-identical vertices. That keeps meshes closed.
- UV scale is real-world and fixed. The atlas grows, islands never rescale.

## Third-party material in this repository
- Manrope, and Argon Sans, which is made from it: SIL Open Font License 1.1, texts in `assets/fonts`.
- "Studio Small 09" by Sergej Majboroda, from [Poly Haven](https://polyhaven.com/a/studio_small_09): CC0.

## License
Argon's own code is under the [MIT License](LICENSE). The material listed above and the dependencies keep their own licenses.
