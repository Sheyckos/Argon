# Reads Argon's session log, showing only what a problem needs.
#   logs.ps1 -List                     categories in the log with their line counts, and the problem marks
#   logs.ps1 -Cat error,sketch         only those categories
#   logs.ps1 -SinceMark                only what came before the last F9 mark, back to the mark before it
#   logs.ps1 -Last 50                  at most this many lines, the latest ones (default 200)
#   logs.ps1 -Find "fillet"            only lines containing this text
#   logs.ps1 -Prev                     the session before this one
param(
    [string[]]$Cat,
    [int]$Last = 200,
    [string]$Find,
    [switch]$SinceMark,
    [switch]$Prev,
    [switch]$List
)

$name = if ($Prev) { "argon.prev.log" } else { "argon.log" }
$path = Join-Path $env:LOCALAPPDATA "Argon\$name"
if (-not (Test-Path $path)) { "No log at $path"; return }
$lines = @(Get-Content $path)

if ($List) {
    "$path : $($lines.Count) lines"
    $lines | ForEach-Object { if ($_ -match '\[(\w+)\]') { $Matches[1] } } | Group-Object | ForEach-Object { "  $($_.Name): $($_.Count)" }
    $lines | Where-Object { $_ -match '\[mark\]' }
    return
}

if ($SinceMark) {
    $marks = @(for ($i = 0; $i -lt $lines.Count; ++$i) { if ($lines[$i] -match '\[mark\]') { $i } })
    if ($marks.Count -eq 0) { "No marks in this log."; return }
    $to = $marks[$marks.Count - 1]
    $from = if ($marks.Count -ge 2) { $marks[$marks.Count - 2] + 1 } else { 0 }
    $lines = @($lines[$from..$to])
}
if ($Cat) {
    $pattern = '\[(' + (($Cat | ForEach-Object { $_ -split ',' }) -join '|') + ')\]'
    $lines = @($lines | Where-Object { $_ -match $pattern })
}
if ($Find) { $lines = @($lines | Where-Object { $_ -like "*$Find*" }) }
$lines | Select-Object -Last $Last
