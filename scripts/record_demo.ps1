# Records REAL results from the local UI server (ui\server.ps1 / server.py on 127.0.0.1:8765) into
# web-demo\data\*.json, for the static (recorded) demo.  Nothing is invented: each file is the server's
# unmodified JSON response for the parameters listed here.
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$data = Join-Path $root 'web-demo\data'
New-Item -ItemType Directory -Force -Path $data | Out-Null
$base = 'http://127.0.0.1:8765'

function Save($name, $api, $body) {
    $r = Invoke-WebRequest -Uri "$base/api/$api" -Method Post -Body ($body | ConvertTo-Json) -ContentType 'application/json' -UseBasicParsing -TimeoutSec 300
    $j = $r.Content | ConvertFrom-Json
    if (-not $j.ok) { throw "$name failed: $($j.error)" }
    $text = $r.Content -replace [regex]::Escape(($env:LOCALAPPDATA + '\Temp').Replace('\', '\\')), 'tmp'   # hide local temp paths
    [IO.File]::WriteAllText((Join-Path $data "$name.json"), $text, (New-Object Text.UTF8Encoding($false)))
    "{0,-28} {1,8:N0} KB" -f $name, ($text.Length / 1KB)
}

$common = @{ env = $true; size = 256; steps = 120; seed = 42; ign_row = 50; ign_col = 38; evac = $true; wind_model = 'cosine'; threads = 4; ranks = 4; sched = 'dynamic'; balance = 'dynamic' }
$scenarios = @(
    @{ id = 'mixed';  title = 'Mixed landscape - OpenMP';          p = @{ impl = 'openmp'; fuel = 'mixed'; wind_kmh = 25; wind_from = 'W';  temp = 30; rh = 30 } },
    @{ id = 'grass';  title = 'Dry, hot, windy grass - MPI';       p = @{ impl = 'mpi';    fuel = 'grass'; wind_kmh = 40; wind_from = 'SW'; temp = 38; rh = 15 } },
    @{ id = 'shrub';  title = 'Shrubland, north-east wind - Hybrid'; p = @{ impl = 'hybrid'; fuel = 'shrub'; wind_kmh = 30; wind_from = 'NE'; temp = 34; rh = 25; ranks = 2; threads = 2 } },
    @{ id = 'humid';  title = 'Same shrubland, humid day - Sequential'; p = @{ impl = 'seq';  fuel = 'shrub'; wind_kmh = 30; wind_from = 'NE'; temp = 18; rh = 70 } }
)
$index = @()
foreach ($s in $scenarios) {
    $p = $common.Clone(); foreach ($k in $s.p.Keys) { $p[$k] = $s.p[$k] }
    Save "$($s.id)-env" 'envinfo' $p
    Save "$($s.id)-run" 'run' $p
    Save "$($s.id)-compare" 'compare' $p
    $index += @{ id = $s.id; title = $s.title; params = $p }
}
Save 'ensemble' 'ensemble' @{ tasks = 24; size = 192; workers = 4; mode = 'dynamic' }
$cpu = (Get-CimInstance Win32_Processor).Name.Trim()
$meta = @{ recorded = (Get-Date -Format 'yyyy-MM-dd HH:mm'); machine = $cpu; scenarios = $index }
[IO.File]::WriteAllText((Join-Path $data 'index.json'), ($meta | ConvertTo-Json -Depth 6), (New-Object Text.UTF8Encoding($false)))
"recorded on $cpu"
