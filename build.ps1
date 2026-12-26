# Configure and build with Visual Studio's own MSVC, CMake and Ninja. Usage: .\build.ps1 [Release|Debug]
param([string]$Config = 'Release', [string]$Target = '')
# Several sessions share this folder: a second build waits for the first instead of writing over its files.
$turn = New-Object Threading.Mutex $false, 'AnvilBuild'
try { if (-not $turn.WaitOne(0)) { Write-Output 'Waiting for another build to finish...'; $null = $turn.WaitOne() } } catch [Threading.AbandonedMutexException] {}
$vs = 'C:\Program Files\Microsoft Visual Studio\18\Community'
$env:VSCMD_SKIP_SENDTELEMETRY = '1'
$env:PATH = "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer;$env:PATH"
$envDump = cmd /c "`"$vs\VC\Auxiliary\Build\vcvars64.bat`" >nul && set"
foreach ($line in $envDump) { $i = $line.IndexOf('='); if ($i -gt 0) { Set-Item -Path "env:$($line.Substring(0,$i))" -Value $line.Substring($i+1) } }
$cm = "$vs\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
# ImGui's close buttons (window titles, docked tabs) draw their own cross. third_party isn't in git, so this patch is
# applied here, once, to make them call AnvilCloseCross in src/app.cpp: one cross for every window in the app.
# It also replaces the earlier patch, which drew a copy of the cross inside ImGui.
$widgets = "$PSScriptRoot\third_party\imgui\imgui-1.93.0-docking\imgui_widgets.cpp"
$src = [IO.File]::ReadAllText($widgets)
if (-not $src.Contains('Anvil: the shared close cross')) {
    $nl = if ($src.Contains("`r`n")) { "`r`n" } else { "`n" }
    $old = '(?s)    \{ // Anvil: a crisp cross.*?IM_UNUSED\(cross_thickness\);\r?\n    \}\r?\n'
    $orig = '(?m)^    window->DrawList->AddLine\(cross_center \+ ImVec2\(\+cross_extent, \+cross_extent\)[^\n]*\n    window->DrawList->AddLine\(cross_center \+ ImVec2\(\+cross_extent, -cross_extent\)[^\n]*\n'
    $pattern = if ($src -match $old) { $old } elseif ($src -match $orig) { $orig } else { Write-Error "Can't find ImGui's close button cross in $widgets to patch."; exit 1 }
    $call = @(
        '    AnvilCloseCross(window->DrawList, cross_center, hovered); // Anvil: the shared close cross (patched by build.ps1)',
        '    IM_UNUSED(cross_col); IM_UNUSED(cross_extent); IM_UNUSED(cross_thickness);') -join $nl
    $src = [regex]::Replace($src, $pattern, [Text.RegularExpressions.MatchEvaluator] { param($m) $call + $nl })
    $decl = 'void AnvilCloseCross(ImDrawList* draw_list, ImVec2 center, bool hovered); // Anvil: defined in src/app.cpp'
    $src = $src.Replace('bool ImGui::CloseButton(ImGuiID id, const ImVec2& pos)', $decl + $nl + $nl + 'bool ImGui::CloseButton(ImGuiID id, const ImVec2& pos)')
    [IO.File]::WriteAllText($widgets, $src)
}
# No square behind a window's close and fold buttons under the mouse: it stuck out of the panels' round corners. The cross
# turns red instead (AnvilCloseCross) and the arrow white.
$src = [IO.File]::ReadAllText($widgets)
if (-not $src.Contains('Anvil: no square')) {
    $nl = if ($src.Contains("`r`n")) { "`r`n" } else { "`n" }
    $src = $src.Replace("`r`n", "`n")
    $fill = "        window->DrawList->AddRectFilled(bb.Min, bb.Max, bg_col);`n"
    $close = "    if (hovered)`n" + $fill + "    RenderNavCursor(bb, id, ImGuiNavRenderCursorFlags_Compact);`n    const ImU32 cross_col"
    $fold = "    ImU32 text_col = GetColorU32(ImGuiCol_Text);`n    if (hovered || held)`n" + $fill
    foreach ($part in $close, $fold) { if ([regex]::Matches($src, [regex]::Escape($part)).Count -ne 1) { Write-Error "Can't find ImGui's title buttons in $widgets to patch."; exit 1 } }
    $src = $src.Replace($close, "    IM_UNUSED(bg_col); // Anvil: no square (patched by build.ps1)`n    RenderNavCursor(bb, id, ImGuiNavRenderCursorFlags_Compact);`n    const ImU32 cross_col")
    $src = $src.Replace($fold, "    ImU32 text_col = GetColorU32(ImGuiCol_Text, hovered || held ? 1.0f : 0.7f);`n    IM_UNUSED(bg_col); // Anvil: no square`n")
    [IO.File]::WriteAllText($widgets, $src.Replace("`n", $nl))
}
# A panel's tab is measured with room for the icon before its name (anvilTabLabel in src/app.cpp).
$src = [IO.File]::ReadAllText($widgets)
if (-not $src.Contains('anvilTabLabel')) {
    $name = '        return tab->Window->Name;'
    $fn = 'const char* ImGui::TabBarGetTabName('
    if ([regex]::Matches($src, [regex]::Escape($name)).Count -ne 1 -or [regex]::Matches($src, [regex]::Escape($fn)).Count -ne 1) { Write-Error "Can't find ImGui's tab names in $widgets to patch."; exit 1 }
    $nl = if ($src.Contains("`r`n")) { "`r`n" } else { "`n" }
    $src = $src.Replace($name, '        return anvilTabLabel(tab->Window); // Anvil (patched by build.ps1)').Replace($fn, "const char* anvilTabLabel(const ImGuiWindow* window); // Anvil: defined in src/app.cpp$nl$fn")
    [IO.File]::WriteAllText($widgets, $src)
}
# Typed quotes and apostrophes are drawn as curly ones, turned the way their place calls for: Dear ImGui doesn't shape text.
# Only how they look: the text itself keeps what was typed. Both are as wide in Anvil Sans, so nothing moves.
$drawing = "$PSScriptRoot\third_party\imgui\imgui-1.93.0-docking\imgui_draw.cpp"
$src = [IO.File]::ReadAllText($drawing)
if (-not $src.Contains('Anvil: turned quotes')) {
    $nl = if ($src.Contains("`r`n")) { "`r`n" } else { "`n" }
    $src = $src.Replace("`r`n", "`n")
    $fn = 'void ImFont::RenderText(ImDrawList* draw_list, float size,'
    $at = "        float char_width = glyph->AdvanceX * scale;`n        if (glyph->Visible)`n"
    if ([regex]::Matches($src, [regex]::Escape($fn)).Count -ne 1 -or [regex]::Matches($src, [regex]::Escape($at)).Count -ne 1) { Write-Error "Can't find ImGui's text drawing in $drawing to patch."; exit 1 }
    $help = @'
// Anvil: turned quotes (patched by build.ps1). The curly quote a typed one at p stands for, or 0 to leave it straight:
// after a number with none open before it on its line (5'6"), or standing alone.
static unsigned int AnvilQuote(const char* p, const char* begin, const char* end)
{
    auto blank = [](char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; };
    const char q = *p, before = p > begin ? p[-1] : ' ', after = p + 1 < end ? p[1] : ' ';
    const bool opens = blank(before) || before == '(' || before == '[' || before == '{' || before == '/' || before == '=' || (before != q && (before == '"' || before == '\'') && (p - 1 == begin || blank(p[-2])));
    if (opens)
        return blank(after) ? 0 : q == '"' ? 0x201C : 0x2018;
    if (before >= '0' && before <= '9')
    {
        bool open = false;
        for (const char* s = p; s > begin && s[-1] != '\n'; s--)
            if (s[-1] == q)
                open = !open;
        if (!open)
            return 0;
    }
    return q == '"' ? 0x201D : 0x2019;
}


'@.Replace("`r`n", "`n")
    $use = @'
        if (c == '"' || c == '\'') // Anvil: turned quotes
            if (const unsigned int turned = AnvilQuote(s - 1, text_begin, text_end))
                if (const ImFontGlyph* found = baked->FindGlyphNoFallback((ImWchar)turned))
                    if (ImFabs(found->AdvanceX * scale - char_width) < 0.6f)
                        glyph = found;

'@.Replace("`r`n", "`n")
    $src = $src.Replace($fn, $help + $fn).Replace($at, "        float char_width = glyph->AdvanceX * scale;`n" + $use.TrimEnd("`n") + "`n        if (glyph->Visible)`n")
    [IO.File]::WriteAllText($drawing, $src.Replace("`n", $nl))
}
& $cm -S $PSScriptRoot -B "$PSScriptRoot\build" -G Ninja "-DCMAKE_BUILD_TYPE=$Config" | Out-Null
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
# Windows can't overwrite a running exe but can rename it, so an open app never blocks a build.
# The open session keeps running from the renamed file; old copies are removed once they're free.
$exe = "$PSScriptRoot\build\bin\Argon.exe"
Get-ChildItem "$PSScriptRoot\build\bin\Argon.old-*.exe" -ErrorAction SilentlyContinue | ForEach-Object { try { Remove-Item $_.FullName -Force -ErrorAction Stop } catch {} }
if (-not $Target -and (Test-Path $exe) -and (Get-Process argon -ErrorAction SilentlyContinue)) { Move-Item $exe "$PSScriptRoot\build\bin\Argon.old-$([DateTime]::Now.Ticks).exe" }
if ($Target) { & $cm --build "$PSScriptRoot\build" --target $Target } else { & $cm --build "$PSScriptRoot\build" }
exit $LASTEXITCODE
