# Builds web-demo\index.html = ui\index.html + recorded-data overlay.  Run scripts\record_demo.ps1 first.
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$utf8 = New-Object Text.UTF8Encoding($false)
$html = [IO.File]::ReadAllText((Join-Path $root 'ui\index.html'), [Text.Encoding]::UTF8)

function Swap([string]$old, [string]$new) {
    if (-not $script:html.Contains($old)) { throw "text not found in ui\index.html: $old" }
    $script:html = $script:html.Replace($old, $new)
}
Swap 'Every run launches the real C program in <code>bin/</code> with exactly these values. Maps below the animation are computed by the C code from the same rules.' `
     'Recorded demo: the controls show the values used for the selected run. Maps were computed by the C programs. Model and terrain adapted from github.com/Vinnu124/WildFire-Simulation-IPC.'
Swap 'Measured on this machine just now; single runs vary by roughly 10-20%.' 'Recorded timings from the laptop named above; single runs vary by roughly 10-20%.'
Swap "'Executed: <code>'" "'Recorded command: <code>'"
Swap "'Live fire propagation - '" "'Recorded fire propagation - '"
Swap 'Or click on the vegetation map to place the ignition point.' ''
Swap '&middot; click to set the ignition point' ''
Swap '</body></html>' ([IO.File]::ReadAllText((Join-Path $PSScriptRoot 'demo_overlay.html'), [Text.Encoding]::UTF8) + '</body></html>')

[IO.File]::WriteAllText((Join-Path $root 'web-demo\index.html'), $html, $utf8)
$files = Get-ChildItem (Join-Path $root 'web-demo') -Recurse -File
"web-demo built: {0} files, {1:N1} MB" -f $files.Count, (($files | Measure-Object Length -Sum).Sum / 1MB)
