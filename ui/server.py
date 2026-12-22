#!/usr/bin/env python3
"""FireGrid web UI backend (Python standard library only, no extra installs).

  python ui/server.py            -> http://127.0.0.1:8765   (opens your browser)

The browser form sends the user's parameters here; this server launches the REAL C programs in bin/
(never simulated data), reads the frames/statistics they write, and returns them as JSON.
Security: listens on 127.0.0.1 only, never uses a shell, whitelists implementations, clamps all numbers.
"""
import base64, csv, glob, hmac, json,os, re, shutil, struct, subprocess, sys, tempfile, threading, time, webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
BIN = os.path.join(ROOT, "bin")
EXE = ".exe" if os.name == "nt" else ""
PORT = int(os.environ.get("FIREGRID_PORT", "8765"))
MPIEXEC = os.environ.get("MPIEXEC") or (r"C:\Program Files\Microsoft MPI\Bin\mpiexec.exe" if os.name == "nt" else "mpiexec")
HOST = os.environ.get("FIREGRID_HOST", "127.0.0.1")            # 0.0.0.0 only for hosted deployments
PASSWORD = os.environ.get("FIREGRID_PASSWORD", "")             # HTTP Basic auth when set (any user name)
RUN_LOCK = threading.Lock()          # one simulation at a time so measured times are meaningful
ENV = dict(os.environ)
for p in (r"C:\msys64\mingw64\bin",):
    if os.path.isdir(p):
        ENV["PATH"] = p + os.pathsep + ENV.get("PATH", "")

IMPLS = ("seq", "pthreads", "openmp", "mpi", "hybrid")


def clamp(v, lo, hi, default):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return default
    return max(lo, min(hi, v))


def exe(name):
    return os.path.join(BIN, name + EXE)


COMPASS = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
FUELS = ("grass", "shrub", "forest", "dense", "mixed")


def env_args(p):
    """Environmental-model command-line flags from the UI parameters (ranges are clamped to the documented limits)."""
    if not p.get("env", True):                       # legacy model (original wind speed m/s / direction degrees)
        ws = clamp(p.get("wind_speed"), 0, 40, 8); wd = clamp(p.get("wind_dir"), 0, 360, 135)
        return ["--wind-speed", f"{ws:g}", "--wind-dir", f"{wd:g}"]
    kmh = clamp(p.get("wind_kmh"), 0, 100, 25); frm = p.get("wind_from", "W"); frm = frm if frm in COMPASS else "W"
    temp = clamp(p.get("temp"), -10, 50, 25); rh = clamp(p.get("rh"), 0, 100, 40)
    fuel = p.get("fuel", "mixed"); fuel = fuel if fuel in FUELS else "mixed"
    a = ["--wind-kmh", f"{kmh:g}", "--wind-from", frm, "--temp", f"{temp:g}", "--rh", f"{rh:g}", "--fuel", fuel]
    if p.get("ign_row") is not None and p.get("ign_col") is not None:
        a += ["--ign", f"{clamp(p.get('ign_row'), 0, 100, 50):g}", f"{clamp(p.get('ign_col'), 0, 100, 50):g}"]
    if p.get("wind_model") == "alexandridis":
        a += ["--wind-model", "alexandridis"]
    return a


def api_envinfo(p):
    """Derived environmental quantities + static maps (fuel, fire-risk, elevation) from the C program fg_env."""
    size = int(clamp(p.get("size"), 64, 1024, 400)); seed = int(clamp(p.get("seed"), 0, 2**31, 42))
    tmp = tempfile.mkdtemp(prefix="fg_ui_env_")
    try:
        argv = [exe("fg_env"), "--size", str(size), "--seed", str(seed)] + env_args(dict(p, env=True)) + ["--dump-dir", tmp]
        out, err = run_proc(argv, 60)
        if err:
            return {"ok": False, "error": err}
        info, fuels = {}, []
        for ln in out.splitlines():
            if ln.startswith("ENV"):
                info = kv(ln)
            elif ln.startswith("FUEL"):
                fuels.append(kv(ln))
        maps = None
        fp = os.path.join(tmp, "frame_00000.fgf")
        if os.path.exists(fp):
            M, _, pl = read_fgf(fp)
            maps = {"size": M, "fuel": b64(pl[0]), "risk": b64(pl[1]), "elev": b64(pl[2])}
        return {"ok": True, "info": info, "fuels": fuels, "maps": maps}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def build_cmd(p, extra):
    """Translate UI parameters into an argv list for one of the C programs."""
    impl = p.get("impl", "seq")
    if impl not in IMPLS:
        raise ValueError("unknown implementation")
    size = int(clamp(p.get("size"), 64, 1024, 400)); steps = int(clamp(p.get("steps"), 1, 600, 150))
    seed = int(clamp(p.get("seed"), 0, 2**31, 42))
    threads = int(clamp(p.get("threads"), 1, 16, 4)); ranks = int(clamp(p.get("ranks"), 1, 16, 4))
    sched = p.get("sched", "dynamic"); sched = sched if sched in ("static", "dynamic", "guided") else "dynamic"
    bal = "dynamic" if p.get("balance") == "dynamic" else "static"
    common = ["--size", str(size), "--steps", str(steps), "--seed", str(seed), "--quiet"] + env_args(p) + extra
    if p.get("no_skip"):
        common.append("--no-skip")
    if impl == "seq":
        return [exe("fg_seq")] + common, 1
    if impl == "pthreads":
        return [exe("fg_pthreads"), "--threads", str(threads), "--sched", "static" if sched == "static" else "dynamic", "--chunk", "8"] + common, threads
    if impl == "openmp":
        a = [exe("fg_omp"), "--threads", str(threads), "--sched", sched]
        if sched != "static":
            a += ["--chunk", "8"]
        return a + common, threads
    if impl == "mpi":
        return [MPIEXEC, "-n", str(ranks), exe("fg_mpi"), "--balance", bal, "--rebalance-every", "10"] + common, ranks
    return [MPIEXEC, "-n", str(ranks), exe("fg_hybrid"), "--threads", str(threads), "--balance", bal, "--rebalance-every", "10"] + common, ranks * threads


def run_proc(argv, timeout=180):
    try:
        cp = subprocess.run(argv, capture_output=True, text=True, timeout=timeout, env=ENV, cwd=ROOT)
    except subprocess.TimeoutExpired:
        return None, "timeout after %d s" % timeout
    except OSError as e:
        return None, "could not start program: %s" % e
    out = cp.stdout + cp.stderr
    if cp.returncode != 0:
        msg = out.strip().splitlines()[-3:] if out.strip() else []
        hint = ""
        if "Application Control" in out or "blocked" in out.lower() or cp.returncode in (126, 0xC0000022):
            hint = (" -- Windows Code Integrity / Smart App Control blocked this unsigned program. "
                    "Rebuild it with `mingw32-make <target>` or allow the bin folder in Windows Security.")
        return None, "program failed (exit %s): %s%s" % (cp.returncode, " | ".join(msg), hint)
    return out, None


def kv(line):
    return dict(t.split("=", 1) for t in line.split()[1:] if "=" in t)


def parse_out(out):
    res, ranks, evac, workers = {}, [], {}, []
    for ln in out.splitlines():
        if ln.startswith("RESULT"):
            res = kv(ln)
        elif ln.startswith("RANKSTAT"):
            ranks.append(kv(ln))
        elif ln.startswith("EVAC"):
            evac = kv(ln)
        elif ln.startswith("WORKER"):
            workers.append(kv(ln))
    return res, ranks, evac, workers


def read_fgf(path):
    with open(path, "rb") as f:
        raw = f.read()
    if raw[:4] != b"FGF1":
        raise ValueError("bad frame")
    M, step, npl = struct.unpack("<iii", raw[4:16])
    planes = [raw[16 + i * M * M: 16 + (i + 1) * M * M] for i in range(npl)]
    return M, step, planes


def b64(b):
    return base64.b64encode(b).decode()


def api_run(p):
    want_evac = bool(p.get("evac"))
    steps = int(clamp(p.get("steps"), 1, 600, 150))
    tmp = tempfile.mkdtemp(prefix="fg_ui_")
    try:
        csvp = os.path.join(tmp, "stats.csv")
        every = max(1, -(-steps // 40))
        extra = ["--csv", csvp, "--dump-dir", os.path.join(tmp, "f"), "--dump-every", str(every)] + (["--evac"] if want_evac else [])
        argv, workers = build_cmd(p, extra)
        t0 = time.time()
        out, err = run_proc(argv)
        wall = time.time() - t0
        if err:
            return {"ok": False, "error": err, "cmd": " ".join(argv)}
        res, ranks, evac, _ = parse_out(out)
        frames, M = [], int(res.get("size", 0))
        for fp in sorted(glob.glob(os.path.join(tmp, "f", "frame_*.fgf"))):
            m, step, pl = read_fgf(fp)
            if step == 99999:
                continue
            frames.append({"step": step, "data": b64(pl[0])})
        evac_img = None
        ep = os.path.join(tmp, "f", "frame_99999.fgf")
        if os.path.exists(ep):
            _, _, pl = read_fgf(ep)
            evac_img = {"state": b64(pl[0]), "pop": b64(pl[1]), "flags": b64(pl[2])}
        rows = []
        if os.path.exists(csvp):
            with open(csvp) as f:
                rows = [[int(x) for x in r] for r in list(csv.reader(f))[1:]]
        return {"ok": True, "cmd": " ".join(os.path.basename(a) if i == 0 else a for i, a in enumerate(argv)),
                "result": res, "ranks": ranks, "evac": evac, "evac_img": evac_img, "frames": frames, "size": M,
                "stats": rows, "workers": workers, "wall": wall}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


COMPARE_SET = [
    ("Sequential", {"impl": "seq"}),
    ("OpenMP static", {"impl": "openmp", "sched": "static"}),
    ("OpenMP dynamic", {"impl": "openmp", "sched": "dynamic"}),
    ("OpenMP guided", {"impl": "openmp", "sched": "guided"}),
    ("Pthreads dynamic", {"impl": "pthreads", "sched": "dynamic"}),
    ("MPI static strips", {"impl": "mpi", "balance": "static"}),
    ("MPI dynamic balancing", {"impl": "mpi", "balance": "dynamic"}),
    ("Hybrid MPI+OpenMP", {"impl": "hybrid", "balance": "dynamic"}),
]


def api_compare(p):
    rows = []
    for label, o in COMPARE_SET:
        q = dict(p); q.update(o)
        if o["impl"] == "hybrid":
            q["ranks"] = 2; q["threads"] = max(1, int(clamp(p.get("threads"), 1, 16, 4)) // 2)
        argv, workers = build_cmd(q, [])
        out, err = run_proc(argv)
        if err:
            rows.append({"label": label, "error": err}); continue
        res, ranks, _, _ = parse_out(out)
        rows.append({"label": label, "workers": res.get("workers"), "t_sim": float(res["t_sim"]),
                     "imbalance": res.get("imbalance"), "checksum": res["checksum"], "burned": res["burned"]})
    ref = next((r for r in rows if r["label"] == "Sequential" and "t_sim" in r), None)
    for r in rows:
        if ref and "t_sim" in r:
            r["speedup"] = ref["t_sim"] / r["t_sim"]; r["same"] = (r["checksum"] == ref["checksum"])
    return {"ok": True, "rows": rows}


def api_ensemble(p):
    tasks = int(clamp(p.get("tasks"), 4, 96, 24)); size = int(clamp(p.get("size"), 64, 384, 192))
    workers = int(clamp(p.get("workers"), 1, 7, 4)); mode = "static" if p.get("mode") == "static" else "dynamic"
    tmp = tempfile.mkdtemp(prefix="fg_ui_e_")
    try:
        argv = [MPIEXEC, "-n", str(workers + 1), exe("fg_ensemble"), "--tasks", str(tasks), "--size", str(size), "--mode", mode, "--out", tmp]
        out, err = run_proc(argv, 240)
        if err:
            return {"ok": False, "error": err}
        res, _, _, wk = parse_out(out)
        img = None
        fp = os.path.join(tmp, "frame_00000.fgf")
        if os.path.exists(fp):
            M, _, pl = read_fgf(fp); img = {"size": M, "data": b64(pl[0])}
        return {"ok": True, "result": res, "workers": wk, "img": img}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def api_health():
    rows = []
    for name in ("fg_seq", "fg_pthreads", "fg_omp", "fg_env", "fg_mpi", "fg_hybrid", "fg_ensemble"):
        path = exe(name)
        if not os.path.exists(path):
            rows.append({"name": name, "status": "missing", "detail": "run: mingw32-make all"}); continue
        argv = [path, "--help"] if name in ("fg_seq", "fg_pthreads", "fg_omp", "fg_env") else [MPIEXEC, "-n", "1", path, "--help"]
        out, err = run_proc(argv, 20)
        rows.append({"name": name, "status": "ok" if not err else "blocked/failed", "detail": err or ""})
    return {"ok": True, "rows": rows, "cpu_count": os.cpu_count(), "mpiexec": MPIEXEC}


class H(BaseHTTPRequestHandler):
    def log_message(self, fmt, *a):
        sys.stderr.write("[ui] " + fmt % a + "\n")

    def send(self, code, body, ctype="application/json"):
        data = body if isinstance(body, bytes) else body.encode()
        self.send_response(code); self.send_header("Content-Type", ctype); self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store"); self.end_headers(); self.wfile.write(data)

    def authorized(self):
        """True if no password is configured or the request carries it (HTTP Basic auth)."""
        if not PASSWORD:
            return True
        h = self.headers.get("Authorization", "")
        if h.startswith("Basic "):
            try:
                given = base64.b64decode(h[6:]).decode("utf-8").split(":", 1)[1]
            except (ValueError, IndexError):
                given = ""
            if hmac.compare_digest(given.encode(), PASSWORD.encode()):
                return True
        self.send_response(401)
        self.send_header("WWW-Authenticate", 'Basic realm="FireGrid"')
        self.send_header("Content-Length", "0")
        self.end_headers()
        return False

    def do_GET(self):
        if not self.authorized():
            return
        if self.path in ("/", "/index.html"):
            with open(os.path.join(ROOT, "ui", "index.html"), "rb") as f:
                self.send(200, f.read(), "text/html; charset=utf-8")
        elif self.path == "/api/health":
            self.send(200, json.dumps(api_health()))
        else:
            self.send(404, "not found", "text/plain")

    def do_POST(self):
        if not self.authorized():
            return
        n = int(self.headers.get("Content-Length", "0"))
        if n < 0 or n > 10000:
            return self.send(413, json.dumps({"ok": False, "error": "request too large"}))
        try:
            p = json.loads(self.rfile.read(n) or b"{}")
        except ValueError:
            return self.send(400, json.dumps({"ok": False, "error": "bad JSON"}))
        if self.path == "/api/envinfo":               # cheap, read-only: does not need the simulation lock
            try:
                return self.send(200, json.dumps(api_envinfo(p)))
            except Exception as e:
                return self.send(200, json.dumps({"ok": False, "error": "%s: %s" % (type(e).__name__, e)}))
        fn = {"/api/run": api_run, "/api/compare": api_compare, "/api/ensemble": api_ensemble}.get(self.path)
        if not fn:
            return self.send(404, "not found", "text/plain")
        if not RUN_LOCK.acquire(blocking=False):
            return self.send(200, json.dumps({"ok": False, "error": "another simulation is still running - wait for it to finish"}))
        try:
            self.send(200, json.dumps(fn(p)))
        except Exception as e:                       # report, never crash the server
            self.send(200, json.dumps({"ok": False, "error": "%s: %s" % (type(e).__name__, e)}))
        finally:
            RUN_LOCK.release()


if __name__ == "__main__":
    missing = [n for n in ("fg_seq", "fg_omp") if not os.path.exists(exe(n))]
    if missing:
        sys.exit("binaries missing in bin/ - run `mingw32-make all` first")
    if HOST != "127.0.0.1" and not PASSWORD:
        sys.exit("refusing to listen on %s without FIREGRID_PASSWORD (anyone could run simulations)" % HOST)
    srv = ThreadingHTTPServer((HOST, PORT), H)
    url = "http://127.0.0.1:%d" % PORT
    print("FireGrid UI running at", url, "(Ctrl+C to stop)")
    if "--no-browser" not in sys.argv:
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("bye")
