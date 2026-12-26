cmake_minimum_required(VERSION 3.25)
project(Argon CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
add_compile_options(/utf-8 /EHsc /W3 /wd4996 /wd4267 /wd4244 /MP)
add_compile_definitions(NOMINMAX WIN32_LEAN_AND_MEAN _CRT_SECURE_NO_WARNINGS)

set(OCCT_ROOT ${CMAKE_SOURCE_DIR}/third_party/occt/opencascade-8.0.1-vc14-64)
set(OCCT_LIBS TKernel TKMath TKBRep TKG2d TKG3d TKGeomBase TKGeomAlgo TKTopAlgo
              TKPrim TKBO TKBool TKShHealing TKMesh TKOffset)

# FreeType, from OpenCascade's own bundle of third-party libraries, reads fonts for sketch text.
file(GLOB FREETYPE_ROOT ${CMAKE_SOURCE_DIR}/third_party/occt/3rdparty-vc14-64/freetype-*)

add_library(anvil_core STATIC src/model.cpp src/blend.cpp src/mesher.cpp src/gltf.cpp src/fbx.cpp src/project.cpp src/params.cpp src/table.cpp src/measure.cpp src/sketch.cpp src/text.cpp src/pattern.cpp src/surface.cpp src/layout.cpp src/flayout.cpp src/qfield.cpp src/assembly.cpp src/shading.cpp src/matpreview.cpp src/weathered.cpp src/formula.cpp src/detail.cpp src/guide.cpp src/patch.cpp)
target_include_directories(anvil_core PUBLIC ${OCCT_ROOT}/inc src)
target_include_directories(anvil_core PRIVATE ${FREETYPE_ROOT}/include)
target_link_directories(anvil_core PUBLIC ${OCCT_ROOT}/win64/vc14/lib ${FREETYPE_ROOT}/lib)
target_link_libraries(anvil_core PUBLIC ${OCCT_LIBS} freetype)

add_executable(argon_tests src/tests.cpp)
target_link_libraries(argon_tests PRIVATE anvil_core)

if(NOT EXISTS ${CMAKE_SOURCE_DIR}/assets/lut/AgX_Base_sRGB.cube)
  message(FATAL_ERROR "assets/lut/AgX_Base_sRGB.cube is missing: copy it from a Blender install (see README.md). Without it the view draws black.")
endif()

# Run-time DLLs next to the executables (the list comes from third_party, nothing is installed).
file(GLOB OCCT_DLLS ${OCCT_ROOT}/win64/vc14/bin/TK*.dll
     ${CMAKE_SOURCE_DIR}/third_party/occt/3rdparty-vc14-64/tbb-*/bin/tbb12.dll
     ${CMAKE_SOURCE_DIR}/third_party/occt/3rdparty-vc14-64/tbb-*/bin/tbbmalloc.dll
     ${CMAKE_SOURCE_DIR}/third_party/occt/3rdparty-vc14-64/jemalloc-*/bin/jemalloc.dll
     ${CMAKE_SOURCE_DIR}/third_party/occt/3rdparty-vc14-64/freetype-*/bin/freetype.dll)
# Argon Sans, the interface's font, made by tools/make_font.py.
file(GLOB ANVIL_FONTS ${CMAKE_SOURCE_DIR}/assets/fonts/ArgonSans/*)
add_custom_target(anvil_dlls ALL COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_BINARY_DIR}/bin
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${OCCT_DLLS} ${ANVIL_FONTS} ${CMAKE_BINARY_DIR}/bin
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/assets/icons ${CMAKE_BINARY_DIR}/bin/icons
    COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different ${CMAKE_SOURCE_DIR}/assets/scene ${CMAKE_BINARY_DIR}/bin/scene
    COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different ${CMAKE_SOURCE_DIR}/third_party/oidn-2.5.0 ${CMAKE_BINARY_DIR}/bin/denoise # apart: its tbb12.dll is newer than OpenCascade's
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/assets/lut ${CMAKE_BINARY_DIR}/bin/lut
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/assets/defaults ${CMAKE_BINARY_DIR}/bin/defaults
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_SOURCE_DIR}/third_party/MicroTeX/res ${CMAKE_BINARY_DIR}/bin/math)

# Viewport app, added once src/app.cpp exists.
if(EXISTS ${CMAKE_SOURCE_DIR}/src/app.cpp)
  set(IMGUI ${CMAKE_SOURCE_DIR}/third_party/imgui/imgui-1.93.0-docking)
  # ImGui can't leave room round a docked panel nor let the app draw its background. Calls to app.cpp (anvilDockNode,
  # anvilDockBare, anvilTabShift for tabs at the right, anvilTabLabel, anvilHostCorner, anvilFoldedWidth, and anvilDockPreview and anvilDropBox for where a dragged panel would land) are added to a copy of imgui.cpp in the build folder; third_party stays as downloaded.
  file(READ ${IMGUI}/imgui.cpp IMGUI_TEXT)
  foreach(PAIR "    // Draw and populate Tab Bar|    anvilDockNode(node, host_window)@"
               "                window->DockNode->LastBgColor = bg_col|                bg_col = anvilDockBare(window->DockNode) ? 0 : bg_col, window->DockNode->LastBgColor = bg_col"
             "    DockNodeCalcTabBarLayout(node, &title_bar_rect, &tab_bar_rect, &window_menu_button_pos, &close_button_pos)|    DockNodeCalcTabBarLayout(node, &title_bar_rect, &tab_bar_rect, &window_menu_button_pos, &close_button_pos)@ tab_bar_rect.TranslateX(anvilTabShift(node))"
             "    // Display area preview|    const bool anvil_card = data->IsDropAllowed && (data->SplitDir != ImGuiDir_None ? true : data->IsCenterAvailable) && anvilDockPreview(host_window, host_node, root_payload, data->FutureNode.Rect().Min, data->FutureNode.Rect().Max, data->SplitDir == ImGuiDir_None)@"
             "AddRectFilled(overlay_rect.Min, overlay_rect.Max, overlay_col_main|AddRectFilled(overlay_rect.Min, overlay_rect.Max, 0"
             "if (data->IsDropAllowed && can_preview_tabs|if (data->IsDropAllowed && !anvil_card && can_preview_tabs"
             "            Begin(window_label, NULL, window_flags)|            PushStyleVar(ImGuiStyleVar_WindowRounding, anvilHostCorner(node))@ Begin(window_label, NULL, window_flags)@ PopStyleVar()"
             "title_bar_rect.Max, title_bar_col, host_window->WindowRounding|title_bar_rect.Max, anvilDockBare(node) ? 0 : title_bar_col, host_window->WindowRounding"
             "window->Size = window->Collapsed && !(flags & ImGuiWindowFlags_ChildWindow) ? window->TitleBarRect().GetSize()|window->Size = window->Collapsed && !(flags & ImGuiWindowFlags_ChildWindow) ? ImVec2(anvilFoldedWidth(window), window->TitleBarHeight)"
             "const ImRect title_bar_rect = window->TitleBarRect()|const ImRect title_bar_rect(window->Pos, ImVec2(window->Pos.x + (window->Collapsed ? window->Size.x : window->SizeFull.x), window->Pos.y + window->TitleBarHeight))"
             "TabItemEx(tab_bar, window->Name, window->HasCloseButton|TabItemEx(tab_bar, anvilTabLabel(window), window->HasCloseButton"
             "        if (!data->DropRectsDraw[dir + 1].IsInverted())|        if (!data->DropRectsDraw[dir + 1].IsInverted() && !anvilDropBox(overlay_draw_lists[0], data->DropRectsDraw[dir + 1].Min, data->DropRectsDraw[dir + 1].Max, dir, data->SplitDir == (ImGuiDir)dir && data->IsSplitDirExplicit))"
    "    if (host_window->Viewport != root_payload->Viewport && !is_transparent_payload)|    if (false) // nothing of it in the dragged window: it would move along"
    "    ImRect hit_r = out_r|    if (outer_docking) anvilDropPlace(out_r.Min, out_r.Max, dir)@ ImRect hit_r = out_r")
    string(REPLACE "|" ";" PAIR "${PAIR}")
    list(GET PAIR 0 OLD)
    list(GET PAIR 1 NEW)
    string(REPLACE "@" ";" NEW "${NEW}") # a semicolon would have split the pair
    string(FIND "${IMGUI_TEXT}" "${OLD}" AT)
    string(FIND "${IMGUI_TEXT}" "${OLD}" LAST REVERSE)
    if(AT EQUAL -1 OR NOT AT EQUAL LAST)
      message(FATAL_ERROR "imgui.cpp changed: \"${OLD}\" should be there once. See anvilDockNode in app.cpp.")
    endif()
    string(REPLACE "${OLD}" "${NEW}" IMGUI_TEXT "${IMGUI_TEXT}")
  endforeach()
  file(WRITE ${CMAKE_BINARY_DIR}/imgui_anvil.cpp.new "struct ImGuiDockNode; struct ImGuiWindow;\nvoid anvilDockNode(ImGuiDockNode*, ImGuiWindow*);\nbool anvilDockBare(ImGuiDockNode*);\nfloat anvilTabShift(const ImGuiDockNode*);\nconst char* anvilTabLabel(const ImGuiWindow*);\nfloat anvilHostCorner(const ImGuiDockNode*);\nfloat anvilFoldedWidth(const ImGuiWindow*);\nstruct ImVec2; struct ImDrawList;\nbool anvilDropBox(ImDrawList*, const ImVec2&, const ImVec2&, int, bool);\nvoid anvilDropPlace(ImVec2&, ImVec2&, int);\nbool anvilDockPreview(ImGuiWindow*, ImGuiDockNode*, ImGuiWindow*, const ImVec2&, const ImVec2&, bool);\n${IMGUI_TEXT}")
  configure_file(${CMAKE_BINARY_DIR}/imgui_anvil.cpp.new ${CMAKE_BINARY_DIR}/imgui_anvil.cpp COPYONLY) # only when it differs
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${IMGUI}/imgui.cpp)
  add_executable(argon WIN32 src/app.cpp src/discord.cpp src/svgicon.cpp src/gpu.cpp src/render.cpp src/denoise.cpp ${CMAKE_BINARY_DIR}/imgui_anvil.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp
      ${IMGUI}/imgui_widgets.cpp ${IMGUI}/backends/imgui_impl_win32.cpp ${IMGUI}/backends/imgui_impl_opengl2.cpp)
  # MicroTeX draws sketch formulas. Apart from the app, since its headers' names (render.h, common.h) would clash with
  # Argon's; src/microtex comes first, for the headers there that stand in for its XML ones.
  set(MICROTEX ${CMAKE_SOURCE_DIR}/third_party/MicroTeX/src)
  file(GLOB MICROTEX_SOURCES ${MICROTEX}/atom/*.cpp ${MICROTEX}/box/*.cpp ${MICROTEX}/core/*.cpp ${MICROTEX}/fonts/*.cpp ${MICROTEX}/utils/*.cpp
       ${MICROTEX}/res/builtin/*.cpp ${MICROTEX}/res/font/*.cpp ${MICROTEX}/res/reg/*.cpp ${MICROTEX}/res/sym/*.cpp)
  add_library(anvil_math STATIC src/microtex/mathtext.cpp ${MICROTEX}/latex.cpp ${MICROTEX}/render.cpp ${MICROTEX_SOURCES})
  set_target_properties(anvil_math PROPERTIES CXX_STANDARD 17)
  target_compile_definitions(anvil_math PRIVATE NDEBUG)
  target_compile_options(anvil_math PRIVATE /W0 /bigobj)
  # 32-bit indices in ImGui, for all that includes it: its OpenGL 2 backend can't draw a window past 65,536 vertices with
  # 16-bit ones, and a large node graph has more.
  target_compile_definitions(anvil_math PUBLIC ImDrawIdx=ImU32)
  target_include_directories(anvil_math PUBLIC src/microtex PRIVATE ${MICROTEX} ${IMGUI})
  set_target_properties(argon PROPERTIES OUTPUT_NAME Argon)
  target_include_directories(argon PRIVATE ${IMGUI} ${IMGUI}/backends)
  target_compile_options(argon PRIVATE /bigobj) # app.cpp outgrew the default object format's 65,279 sections
  target_link_libraries(argon PRIVATE anvil_core anvil_math opengl32 glu32 comdlg32 dwmapi msimg32 ole32 windowscodecs)
  # The icons the user edits: read from here while it exists, so Tools > Reload icons shows a change without a build.
  # -DARGON_DEV_ICONS=OFF for a build to give to others: this puts the source folder's path in the exe.
  option(ARGON_DEV_ICONS "Read the icons from the source folder" ON)
  if(ARGON_DEV_ICONS)
    target_compile_definitions(argon PRIVATE ANVIL_SOURCE_ICONS="${CMAKE_SOURCE_DIR}/assets/icons")
  endif()

  # The exe's icon: drawn from its SVG by a small helper at build time, at every size Windows uses, and put in the
  # exe as resource 1, which the app's window also takes.
  enable_language(RC)
  add_executable(anvil_makeico src/makeico.cpp src/svgicon.cpp)
  target_include_directories(anvil_makeico PRIVATE src)
  set(ANVIL_ICON_SVG ${CMAKE_SOURCE_DIR}/assets/icons/app-argon-exe.svg)
  set(ANVIL_ICO ${CMAKE_BINARY_DIR}/argon.ico)
  add_custom_command(OUTPUT ${ANVIL_ICO} COMMAND anvil_makeico ${ANVIL_ICON_SVG} ${ANVIL_ICO} DEPENDS anvil_makeico ${ANVIL_ICON_SVG} VERBATIM)
  # (.anv files' icon isn't built in: the app draws it from assets/icons/file-anv-part.svg at start, see registerPartFiles.)
  file(WRITE ${CMAKE_BINARY_DIR}/argon.rc "1 ICON \"${ANVIL_ICO}\"\n")
  set_source_files_properties(${CMAKE_BINARY_DIR}/argon.rc PROPERTIES OBJECT_DEPENDS ${ANVIL_ICO})
  target_sources(argon PRIVATE ${CMAKE_BINARY_DIR}/argon.rc)
endif()
