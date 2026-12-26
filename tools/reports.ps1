# Reads the issues reported from Argon (Help > Report an issue), kept in %LOCALAPPDATA%\Argon\reports.
#   reports.ps1                              the reports, the last one first
#   reports.ps1 -Show last                   one report: its text, captures, recordings and files. Also an id, or part of a title
#   reports.ps1 -Replay last                 its first capture again, seen as the user saw it (else the start scene)
#   reports.ps1 -Replay last -Scene recording-1 [-At 3.5]   the recorded inputs, to the end or to that second
#   reports.ps1 -Delete <id>                 only by its whole id, once the issue is settled
param(
    [string]$Show,
    [string]$Replay,
    [string]$Scene,
    [double]$At = -1,
    [string]$Out,
    [string]$Delete,
    [string]$Folder = (Join-Path $env:LOCALAPPDATA 'Argon\reports')
)

function Read-Report($dir) {
    $r = @{ id = $dir.Name; path = $dir.FullName; description = '' }
    $text = [IO.File]::ReadAllText((Join-Path $dir.FullName 'report.txt'))
    $parts = $text -split "\r?\ndescription:\r?\n", 2
    foreach ($line in $parts[0] -split "\r?\n") { if ($line -match '^([\w-]+(?: of)?): (.*)$') { $r[$Matches[1]] = $Matches[2] } }
    if ($parts.Count -gt 1) { $r.description = $parts[1] }
    $r
}
$all = @()
if (Test-Path $Folder) {
    $all = @(Get-ChildItem $Folder -Directory | Where-Object { $_.Name -ne 'draft' -and (Test-Path (Join-Path $_.FullName 'report.txt')) } |
        Sort-Object Name -Descending | ForEach-Object { Read-Report $_ })
}
function Find-Report($which) {
    if ($all.Count -eq 0) { Write-Error "No reports in $Folder"; exit 1 }
    if ($which -eq 'last') { return $all[0] }
    $found = @($all | Where-Object { $_.id -eq $which })
    if ($found.Count -eq 0) { $found = @($all | Where-Object { $_.title.IndexOf($which, [StringComparison]::OrdinalIgnoreCase) -ge 0 }) }
    if ($found.Count -eq 1) { return $found[0] }
    Write-Error "$($found.Count) reports match '$which': $(($found | ForEach-Object { $_.id + ' ' + $_.title }) -join '; ')"
    exit 1
}

if ($Delete) {
    $r = @($all | Where-Object { $_.id -eq $Delete })
    if ($r.Count -ne 1) { Write-Error "No report has the id '$Delete'."; exit 1 }
    Remove-Item -LiteralPath $r[0].path -Recurse -Force -Confirm:$false
    "Deleted $($r[0].id): $($r[0].title)"
} elseif ($Show) {
    $r = Find-Report $Show
    "$($r.id): $($r.title)"
    "about: $($r.about)"
    "file: $($r.file)  begun $($r.created), sent $($r.sent), Argon built $($r.build)"
    if ($r.'follow-up of') {
        $before = @($all | Where-Object { $_.id -eq $r.'follow-up of' })
        "follow-up of $($r.'follow-up of')" + $(if ($before.Count) { ": $($before[0].title)" } else { ' (deleted)' })
    }
    ''
    $r.description
    ''
    foreach ($s in Get-ChildItem $r.path -Directory) {
        "$($s.Name): " + ((Get-ChildItem $s.FullName -File | ForEach-Object { $_.Name }) -join ', ')
        $box = Join-Path $s.FullName 'box.txt' # what the user drew a box around; box.png is that part of the picture
        if (Test-Path $box) { Get-Content $box -Encoding UTF8 | ForEach-Object { "    $_" } }
    }
    "in $($r.path)"
} elseif ($Replay) {
    $r = Find-Report $Replay
    if (-not $Scene) { $Scene = if (Test-Path (Join-Path $r.path 'capture-1')) { 'capture-1' } else { 'start' } }
    $from = Join-Path $r.path $Scene
    if (-not (Test-Path $from)) { Write-Error "$($r.id) has no $Scene."; exit 1 }
    if (-not $Out) { $Out = Join-Path $env:TEMP "argon-report\$($r.id)-$Scene.png" }
    $null = New-Item -ItemType Directory -Force (Split-Path $Out)
    $exe = Join-Path $PSScriptRoot '..\build\bin\Argon.exe'
    $line = "--report `"$from`" `"$Out`""
    if ($At -ge 0) { $line += ' at=' + $At.ToString([Globalization.CultureInfo]::InvariantCulture) }
    $p = Start-Process $exe -ArgumentList $line -PassThru -Wait
    "exit code $($p.ExitCode) (0 as the user had it, 42 differs, 41 can't be read)"
    if (Test-Path "$Out.txt") { Get-Content "$Out.txt" -Encoding UTF8 }
    "picture: $Out"
    "the user's: $(Join-Path $from 'picture.png')"
} elseif ($all.Count -eq 0) { "No reports in $Folder" }
else {
    foreach ($r in $all) {
        $scenes = (Get-ChildItem $r.path -Directory | Where-Object { $_.Name -ne 'start' } | ForEach-Object { $_.Name }) -join ', '
        "$($r.id)  $(if ($r.about -and $r.about -ne 'not said') { "[$($r.about)] " })$($r.title)" + $(if ($r.'follow-up of') { "  [follow-up of $($r.'follow-up of')]" }) + $(if ($scenes) { "  ($scenes)" })
    }
}
