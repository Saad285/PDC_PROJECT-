# FireGrid web UI backend, PowerShell edition (Windows PowerShell 5.1, no extra installs).
# Same HTTP/JSON API as ui/server.py; use it when Python cannot be started on the machine
# (e.g. Windows Smart App Control blocks the Python extension DLLs).
#   powershell -NoProfile -ExecutionPolicy RemoteSigned -File ui\server.ps1 [-Port 8765] [-NoBrowser]
# Security: listens on 127.0.0.1 only; executables are launched with an argument list built from whitelisted,
# clamped values (no shell). The real C programs in bin\ produce every number and map shown in the UI.
param([int]$Port = 8765, [switch]$NoBrowser)

$ErrorActionPreference = 'Stop'
$Root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$Bin = Join-Path $Root 'bin'
$MpiExec = if ($env:MPIEXEC) { $env:MPIEXEC } else { 'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe' }
if (Test-Path 'C:\msys64\mingw64\bin') { $env:PATH = 'C:\msys64\mingw64\bin;' + $env:PATH }   # runtime DLLs (libgomp, winpthreads)
$Compass = @('N','NE','E','SE','S','SW','W','NW')
$Fuels = @('grass','shrub','forest','dense','mixed')

function Clamp($v, [double]$lo, [double]$hi, [double]$def) {
    $x = 0.0
    if ($null -eq $v -or -not [double]::TryParse([string]$v, [Globalization.NumberStyles]::Float, [Globalization.CultureInfo]::InvariantCulture, [ref]$x)) { return $def }
    return [Math]::Max($lo, [Math]::Min($hi, $x))
}
function F([double]$x) { return $x.ToString('0.######', [Globalization.CultureInfo]::InvariantCulture) }
function ExePath($n) { return (Join-Path $Bin ($n + '.exe')) }
function Get-Prop($o, $name, $default) { if ($null -ne $o -and $o.PSObject.Properties[$name] -and $null -ne $o.$name) { return $o.$name } else { return $default } }

function EnvArgs($p, [bool]$forceEnv) {
    $env_on = $forceEnv -or [bool](Get-Prop $p 'env' $true)
    if (-not $env_on) {
        return @('--wind-speed', (F (Clamp (Get-Prop $p 'wind_speed' 8) 0 40 8)), '--wind-dir', (F (Clamp (Get-Prop $p 'wind_dir' 135) 0 360 135)))
    }
    $from = [string](Get-Prop $p 'wind_from' 'W'); if ($Compass -notcontains $from) { $from = 'W' }
    $fuel = [string](Get-Prop $p 'fuel' 'mixed'); if ($Fuels -notcontains $fuel) { $fuel = 'mixed' }
    $a = @('--wind-kmh', (F (Clamp (Get-Prop $p 'wind_kmh' 25) 0 100 25)), '--wind-from', $from,
           '--temp', (F (Clamp (Get-Prop $p 'temp' 25) -10 50 25)), '--rh', (F (Clamp (Get-Prop $p 'rh' 40) 0 100 40)), '--fuel', $fuel)
    if ($null -ne (Get-Prop $p 'ign_row' $null) -and $null -ne (Get-Prop $p 'ign_col' $null)) {
        $a += @('--ign', (F (Clamp $p.ign_row 0 100 50)), (F (Clamp $p.ign_col 0 100 50)))
    }
    if ((Get-Prop $p 'wind_model' '') -eq 'alexandridis') { $a += @('--wind-model', 'alexandridis') }
    return $a
}

function BuildCmd($p, $extra) {
    $impl = [string](Get-Prop $p 'impl' 'seq')
    if (@('seq','pthreads','openmp','mpi','hybrid') -notcontains $impl) { throw 'unknown implementation' }
    $size = [int](Clamp (Get-Prop $p 'size' 400) 64 1024 400); $steps = [int](Clamp (Get-Prop $p 'steps' 150) 1 600 150)
    $seed = [int64](Clamp (Get-Prop $p 'seed' 42) 0 2147483647 42)
    $threads = [int](Clamp (Get-Prop $p 'threads' 4) 1 16 4); $ranks = [int](Clamp (Get-Prop $p 'ranks' 4) 1 16 4)
    $sched = [string](Get-Prop $p 'sched' 'dynamic'); if (@('static','dynamic','guided') -notcontains $sched) { $sched = 'dynamic' }
    $bal = if ((Get-Prop $p 'balance' '') -eq 'dynamic') { 'dynamic' } else { 'static' }
    $common = @('--size', "$size", '--steps', "$steps", '--seed', "$seed", '--quiet') + (EnvArgs $p $false) + $extra
    switch ($impl) {
        'seq'      { return @{ exe = (ExePath 'fg_seq'); args = $common } }
        'pthreads' { return @{ exe = (ExePath 'fg_pthreads'); args = @('--threads', "$threads", '--sched', $(if ($sched -eq 'static') {'static'} else {'dynamic'}), '--chunk', '8') + $common } }
        'openmp'   { $a = @('--threads', "$threads", '--sched', $sched); if ($sched -ne 'static') { $a += @('--chunk', '8') }; return @{ exe = (ExePath 'fg_omp'); args = $a + $common } }
        'mpi'      { return @{ exe = $MpiExec; args = @('-n', "$ranks", (ExePath 'fg_mpi'), '--balance', $bal, '--rebalance-every', '10') + $common } }
        'hybrid'   { return @{ exe = $MpiExec; args = @('-n', "$ranks", (ExePath 'fg_hybrid'), '--threads', "$threads", '--balance', $bal, '--rebalance-every', '10') + $common } }
    }
}

function QuoteArg([string]$s) { if ($s -match '[\s"]') { return '"' + ($s -replace '"', '\"') + '"' } else { return $s } }

function RunProc($cmd, [int]$timeoutSec = 180) {
    $psi = New-Object Diagnostics.ProcessStartInfo
    $psi.FileName = $cmd.exe
    $psi.Arguments = (($cmd.args | ForEach-Object { QuoteArg ([string]$_) }) -join ' ')
    $psi.WorkingDirectory = $Root; $psi.UseShellExecute = $false; $psi.CreateNoWindow = $true
    $psi.RedirectStandardOutput = $true; $psi.RedirectStandardError = $true; $psi.RedirectStandardInput = $true
    try { $proc = [Diagnostics.Process]::Start($psi) } catch {
        return @{ err = 'could not start program: ' + $_.Exception.Message + ' -- Windows Smart App Control / Code Integrity may have blocked this unsigned program; rebuild it with mingw32-make <target>.' }
    }
    $proc.StandardInput.Close()
    $errTask = $proc.StandardError.ReadToEndAsync()
    $outTask = $proc.StandardOutput.ReadToEndAsync()
    if (-not $proc.WaitForExit($timeoutSec * 1000)) { try { $proc.Kill() } catch {}; return @{ err = "timeout after $timeoutSec s" } }
    $out = $outTask.Result + $errTask.Result
    if ($proc.ExitCode -ne 0) {
        $tail = (($out -split "`r?`n") | Where-Object { $_ } | Select-Object -Last 3) -join ' | '
        return @{ err = "program failed (exit $($proc.ExitCode)): $tail" }
    }
    return @{ out = $out }
}

function KV([string]$line) {
    $h = [ordered]@{}
    foreach ($t in ($line -split ' ')) { $i = $t.IndexOf('='); if ($i -gt 0) { $h[$t.Substring(0, $i)] = $t.Substring($i + 1) } }
    return $h
}
function ParseOut([string]$out) {
    $r = @{ result = @{}; ranks = @(); evac = @{}; workers = @() }
    foreach ($ln in ($out -split "`r?`n")) {
        if ($ln.StartsWith('RESULT')) { $r.result = KV $ln } elseif ($ln.StartsWith('RANKSTAT')) { $r.ranks += , (KV $ln) }
        elseif ($ln.StartsWith('EVAC')) { $r.evac = KV $ln } elseif ($ln.StartsWith('WORKER')) { $r.workers += , (KV $ln) }
    }
    return $r
}
function ReadFgf([string]$path) {
    $b = [IO.File]::ReadAllBytes($path)
    if ([Text.Encoding]::ASCII.GetString($b, 0, 4) -ne 'FGF1') { throw 'bad frame' }
    $M = [BitConverter]::ToInt32($b, 4); $step = [BitConverter]::ToInt32($b, 8); $np = [BitConverter]::ToInt32($b, 12)
    $planes = @(); for ($i = 0; $i -lt $np; $i++) { $planes += , [Convert]::ToBase64String($b, 16 + $i * $M * $M, $M * $M) }
    return @{ M = $M; step = $step; planes = $planes }
}
function NewTmp($prefix) { $d = Join-Path ([IO.Path]::GetTempPath()) ($prefix + [Guid]::NewGuid().ToString('N').Substring(0, 8)); New-Item -ItemType Directory -Path $d | Out-Null; return $d }

function ApiRun($p) {
    $steps = [int](Clamp (Get-Prop $p 'steps' 150) 1 600 150)
    $tmp = NewTmp 'fg_ui_'
    try {
        $every = [Math]::Max(1, [int][Math]::Ceiling($steps / 40.0))
        $extra = @('--csv', (Join-Path $tmp 'stats.csv'), '--dump-dir', (Join-Path $tmp 'f'), '--dump-every', "$every")
        if (Get-Prop $p 'evac' $false) { $extra += '--evac' }
        $cmd = BuildCmd $p $extra
        $r = RunProc $cmd
        if ($r.err) { return @{ ok = $false; error = $r.err; cmd = ($cmd.exe + ' ' + ($cmd.args -join ' ')) } }
        $po = ParseOut $r.out
        $frames = New-Object Collections.ArrayList; $M = [int]$po.result['size']
        foreach ($f in (Get-ChildItem (Join-Path $tmp 'f') -Filter 'frame_*.fgf' -ErrorAction SilentlyContinue | Sort-Object Name)) {
            $g = ReadFgf $f.FullName
            if ($g.step -eq 99999) { continue }
            [void]$frames.Add(@{ step = $g.step; data = $g.planes[0] })
        }
        $evacImg = $null; $ep = Join-Path $tmp 'f\frame_99999.fgf'
        if (Test-Path $ep) { $g = ReadFgf $ep; $evacImg = @{ state = $g.planes[0]; pop = $g.planes[1]; flags = $g.planes[2] } }
        $rows = New-Object Collections.ArrayList; $cp = Join-Path $tmp 'stats.csv'
        if (Test-Path $cp) { foreach ($ln in (Get-Content $cp | Select-Object -Skip 1)) { $v = $ln -split ','; [void]$rows.Add(@([int]$v[0], [long]$v[1], [long]$v[2], [long]$v[3])) } }
        $shown = ($cmd.exe | Split-Path -Leaf) + ' ' + ($cmd.args -join ' ')
        return @{ ok = $true; cmd = $shown; result = $po.result; ranks = @($po.ranks); evac = $po.evac; evac_img = $evacImg; frames = @($frames); size = $M; stats = @($rows); workers = @($po.workers) }
    } finally { Remove-Item $tmp -Recurse -Force -ErrorAction SilentlyContinue }
}

function ApiEnvInfo($p) {
    $size = [int](Clamp (Get-Prop $p 'size' 400) 64 1024 400); $seed = [int64](Clamp (Get-Prop $p 'seed' 42) 0 2147483647 42)
    $tmp = NewTmp 'fg_ui_env_'
    try {
        $cmd = @{ exe = (ExePath 'fg_env'); args = @('--size', "$size", '--seed', "$seed") + (EnvArgs $p $true) + @('--dump-dir', $tmp) }
        $r = RunProc $cmd 60
        if ($r.err) { return @{ ok = $false; error = $r.err } }
        $info = @{}; $fuels = @()
        foreach ($ln in ($r.out -split "`r?`n")) { if ($ln.StartsWith('ENV')) { $info = KV $ln } elseif ($ln.StartsWith('FUEL')) { $fuels += , (KV $ln) } }
        $maps = $null; $fp = Join-Path $tmp 'frame_00000.fgf'
        if (Test-Path $fp) { $g = ReadFgf $fp; $maps = @{ size = $g.M; fuel = $g.planes[0]; risk = $g.planes[1]; elev = $g.planes[2] } }
        return @{ ok = $true; info = $info; fuels = @($fuels); maps = $maps }
    } finally { Remove-Item $tmp -Recurse -Force -ErrorAction SilentlyContinue }
}

function ApiCompare($p) {
    $set = @(
        @('Sequential', @{ impl = 'seq' }), @('OpenMP static', @{ impl = 'openmp'; sched = 'static' }),
        @('OpenMP dynamic', @{ impl = 'openmp'; sched = 'dynamic' }), @('OpenMP guided', @{ impl = 'openmp'; sched = 'guided' }),
        @('Pthreads dynamic', @{ impl = 'pthreads'; sched = 'dynamic' }), @('MPI static strips', @{ impl = 'mpi'; balance = 'static' }),
        @('MPI dynamic balancing', @{ impl = 'mpi'; balance = 'dynamic' }), @('Hybrid MPI+OpenMP', @{ impl = 'hybrid'; balance = 'dynamic' }))
    $rows = @(); $ref = $null
    foreach ($s in $set) {
        $q = @{}; foreach ($pr in $p.PSObject.Properties) { $q[$pr.Name] = $pr.Value }
        foreach ($k in $s[1].Keys) { $q[$k] = $s[1][$k] }
        if ($q.impl -eq 'hybrid') { $q.ranks = 2; $q.threads = [Math]::Max(1, [int]((Clamp (Get-Prop $p 'threads' 4) 1 16 4) / 2)) }
        $o = [pscustomobject]$q
        $r = RunProc (BuildCmd $o @())
        if ($r.err) { $rows += , @{ label = $s[0]; error = $r.err }; continue }
        $po = ParseOut $r.out; $res = $po.result
        $row = @{ label = $s[0]; workers = $res['workers']; t_sim = [double]::Parse($res['t_sim'], [Globalization.CultureInfo]::InvariantCulture); imbalance = $res['imbalance']; checksum = $res['checksum']; burned = $res['burned'] }
        if ($s[0] -eq 'Sequential') { $ref = $row }
        $rows += , $row
    }
    foreach ($row in $rows) { if ($ref -and $row.t_sim) { $row.speedup = $ref.t_sim / $row.t_sim; $row.same = ($row.checksum -eq $ref.checksum) } }
    return @{ ok = $true; rows = @($rows) }
}

function ApiEnsemble($p) {
    $tasks = [int](Clamp (Get-Prop $p 'tasks' 24) 4 96 24); $size = [int](Clamp (Get-Prop $p 'size' 192) 64 384 192)
    $workers = [int](Clamp (Get-Prop $p 'workers' 4) 1 7 4); $mode = if ((Get-Prop $p 'mode' '') -eq 'static') { 'static' } else { 'dynamic' }
    $tmp = NewTmp 'fg_ui_e_'
    try {
        $cmd = @{ exe = $MpiExec; args = @('-n', "$($workers + 1)", (ExePath 'fg_ensemble'), '--tasks', "$tasks", '--size', "$size", '--mode', $mode, '--out', $tmp) }
        $r = RunProc $cmd 240
        if ($r.err) { return @{ ok = $false; error = $r.err } }
        $po = ParseOut $r.out; $img = $null; $fp = Join-Path $tmp 'frame_00000.fgf'
        if (Test-Path $fp) { $g = ReadFgf $fp; $img = @{ size = $g.M; data = $g.planes[0] } }
        return @{ ok = $true; result = $po.result; workers = @($po.workers); img = $img }
    } finally { Remove-Item $tmp -Recurse -Force -ErrorAction SilentlyContinue }
}

function ApiHealth {
    $rows = @()
    foreach ($n in @('fg_seq','fg_pthreads','fg_omp','fg_env','fg_mpi','fg_hybrid','fg_ensemble')) {
        $path = ExePath $n
        if (-not (Test-Path $path)) { $rows += , @{ name = $n; status = 'missing'; detail = 'run: mingw32-make all' }; continue }
        $cmd = if (@('fg_seq','fg_pthreads','fg_omp','fg_env') -contains $n) { @{ exe = $path; args = @('--help') } } else { @{ exe = $MpiExec; args = @('-n', '1', $path, '--help') } }
        $r = RunProc $cmd 20
        $rows += , @{ name = $n; status = $(if ($r.err) { 'blocked/failed' } else { 'ok' }); detail = [string]$r.err }
    }
    return @{ ok = $true; rows = @($rows); cpu_count = [Environment]::ProcessorCount; mpiexec = $MpiExec }
}

function Send($ctx, [string]$body, [string]$ctype = 'application/json; charset=utf-8') {
    $bytes = [Text.Encoding]::UTF8.GetBytes($body)
    $ctx.Response.ContentType = $ctype; $ctx.Response.ContentLength64 = $bytes.Length
    $ctx.Response.Headers.Add('Cache-Control', 'no-store')
    $ctx.Response.OutputStream.Write($bytes, 0, $bytes.Length); $ctx.Response.OutputStream.Close()
}
function J($o) { return ($o | ConvertTo-Json -Depth 8 -Compress) }

if (-not (Test-Path (ExePath 'fg_omp'))) { Write-Host 'binaries missing in bin\ - run mingw32-make all first'; exit 1 }
$listener = New-Object Net.HttpListener
$listener.Prefixes.Add("http://127.0.0.1:$Port/")
$listener.Start()
$url = "http://127.0.0.1:$Port"
Write-Host "FireGrid UI (PowerShell backend) running at $url  (Ctrl+C to stop)"
if (-not $NoBrowser) { Start-Process $url }
try {
    while ($listener.IsListening) {
        $ctx = $listener.GetContext()
        $path = $ctx.Request.Url.AbsolutePath
        try {
            if ($ctx.Request.HttpMethod -eq 'GET') {
                if ($path -eq '/' -or $path -eq '/index.html') { Send $ctx ([IO.File]::ReadAllText((Join-Path $PSScriptRoot 'index.html'), [Text.Encoding]::UTF8)) 'text/html; charset=utf-8' }
                elseif ($path -eq '/api/health') { Send $ctx (J (ApiHealth)) }
                else { $ctx.Response.StatusCode = 404; Send $ctx 'not found' 'text/plain' }
            } else {
                $sr = New-Object IO.StreamReader($ctx.Request.InputStream, [Text.Encoding]::UTF8); $raw = $sr.ReadToEnd()
                $p = if ($raw) { $raw | ConvertFrom-Json } else { [pscustomobject]@{} }
                switch ($path) {
                    '/api/run'      { Send $ctx (J (ApiRun $p)) }
                    '/api/envinfo'  { Send $ctx (J (ApiEnvInfo $p)) }
                    '/api/compare'  { Send $ctx (J (ApiCompare $p)) }
                    '/api/ensemble' { Send $ctx (J (ApiEnsemble $p)) }
                    default         { $ctx.Response.StatusCode = 404; Send $ctx 'not found' 'text/plain' }
                }
            }
        } catch {
            try { Send $ctx (J @{ ok = $false; error = ($_.Exception.GetType().Name + ': ' + $_.Exception.Message) }) } catch {}
        }
    }
} finally { $listener.Stop() }
