#!/usr/bin/env python3
"""Generate all benchmark figures + results/summary.csv from the REAL measurements in results/*.csv.
Nothing here invents data: missing inputs simply skip the corresponding figure."""
import csv, os, re, statistics as st, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES = os.path.join(ROOT, "results")
FIG = os.path.join(RES, "figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"figure.dpi": 130, "axes.grid": True, "grid.alpha": .3, "axes.spines.top": False,
                     "axes.spines.right": False, "font.size": 9})
C = {"seq": "#444", "pthreads": "#1f77b4", "openmp": "#2ca02c", "mpi": "#d62728", "hybrid": "#9467bd"}


def load(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return []
    with open(p) as f:
        return list(csv.DictReader(f))


# Pass 1 = full suite (all implementations).  Pass 2 = quiet-machine re-run of the MPI/hybrid jobs only
# (oversubscribed MPI runs were disturbed by background load in pass 1, see docs/performance_analysis.md).
# When pass 2 exists it REPLACES the mpi/hybrid rows of pass 1; both raw files are kept for transparency.
bench = load("benchmarks_pass1.csv") or load("benchmarks.csv")
_p2 = load("benchmarks_mpi_pass2.csv")
if _p2:
    bench = [r for r in bench if r["impl"] not in ("mpi", "hybrid")] + _p2
    with open(os.path.join(RES, "benchmarks_merged.csv"), "w", newline="") as _f:
        _w = csv.DictWriter(_f, fieldnames=list(bench[0].keys()))
        _w.writeheader()
        _w.writerows(bench)
for r in bench:
    for k in ("size", "steps_run", "workers", "rep"):
        r[k] = int(r[k])
    for k in ("t_init", "t_sim", "imbalance"):
        r[k] = float(r[k])


def agg(suite, impl, variant, size, workers, key="t_sim"):
    v = [r[key] for r in bench if r["suite"] == suite and r["impl"] == impl and r["variant"] == variant
         and r["size"] == size and r["workers"] == workers]
    return (st.median(v), min(v), max(v), len(v)) if v else None


def total(suite, impl, variant, size, workers):
    v = [r["t_init"] + r["t_sim"] for r in bench if r["suite"] == suite and r["impl"] == impl and
         r["variant"] == variant and r["size"] == size and r["workers"] == workers]
    return st.median(v) if v else None


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name))
    plt.close(fig)
    print("wrote", name)


# ------------------------------------------------------------------ correctness gate
cs = {}
for r in bench:
    if r["suite"] in ("strong",):
        cs.setdefault((r["size"]), set()).add(r["checksum"])
bad = [s for s, v in cs.items() if len(v) != 1]
print("checksum agreement across ALL implementations per size:", "OK" if not bad else f"MISMATCH at {bad}")

sizes = sorted({r["size"] for r in bench if r["suite"] == "strong"})
workers = sorted({r["workers"] for r in bench if r["suite"] == "strong"})

# ------------------------------------------------------------------ summary table
rows = []
for s in sizes:
    base = agg("strong", "seq", "optimized", s, 1)
    for impl, var in [("pthreads", "static"), ("pthreads", "dynamic"), ("openmp", "static"), ("openmp", "dynamic"),
                      ("openmp", "guided"), ("mpi", "static"), ("mpi", "dynamic")]:
        for w in workers:
            a = agg("strong", impl, var, s, w)
            if a and base:
                sp = base[0] / a[0]
                imb = agg("strong", impl, var, s, w, "imbalance")
                rows.append([s, impl, var, w, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{sp:.2f}", f"{sp / w:.2f}", f"{imb[0]:.3f}" if imb else ""])
with open(os.path.join(RES, "summary.csv"), "w", newline="") as f:
    wtr = csv.writer(f)
    wtr.writerow(["size", "impl", "variant", "workers", "t_sim_median_s", "t_sim_min_s", "t_sim_max_s",
                  "speedup_vs_optimized_seq", "efficiency", "imbalance_median"])
    wtr.writerows(rows)

# ------------------------------------------------------------------ Fig 1: kernel optimisation
fig, ax = plt.subplots(figsize=(4.8, 3.4))
xs = np.arange(len(sizes)); w = .38
nv = [agg("strong", "seq", "naive", s, 1) for s in sizes]
op = [agg("strong", "seq", "optimized", s, 1) for s in sizes]
if all(nv) and all(op):
    ax.bar(xs - w / 2, [a[0] for a in nv], w, label="naive full scan (original algorithm)", color="#bbb")
    ax.bar(xs + w / 2, [a[0] for a in op], w, label="skip quiet rows (FireGrid default)", color="#2ca02c")
    for i, (a, b) in enumerate(zip(nv, op)):
        ax.text(i + w / 2, b[0], f"{a[0] / b[0]:.1f}x", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(xs, [f"{s}²" for s in sizes]); ax.set_ylabel("sequential time (s), 200 steps")
    ax.set_title("Profiling-driven optimisation (bit-identical output)"); ax.legend(fontsize=7)
    save(fig, "01_kernel_optimization.png")

# ------------------------------------------------------------------ Fig 2: strong scaling time + speedup (per size)
def curve(ax, impl, var, s, ylab="t", label=None, ls="-"):
    ws, ys, lo, hi = [], [], [], []
    base = agg("strong", "seq", "optimized", s, 1)
    for wk in workers:
        a = agg("strong", impl, var, s, wk)
        if not a:
            continue
        ws.append(wk)
        if ylab == "t":
            ys.append(a[0]); lo.append(a[0] - a[1]); hi.append(a[2] - a[0])
        else:
            ys.append(base[0] / a[0]); lo.append(base[0] / a[0] - base[0] / a[2]); hi.append(base[0] / a[1] - base[0] / a[0])
    ax.errorbar(ws, ys, yerr=[lo, hi], marker="o", ms=4, lw=1.5, capsize=2, color=C[impl], ls=ls, label=label or f"{impl} {var}")

fig, axs = plt.subplots(1, len(sizes), figsize=(4.2 * len(sizes), 3.4), squeeze=False)
for ax, s in zip(axs[0], sizes):
    for impl, var, ls in [("pthreads", "dynamic", "-"), ("openmp", "dynamic", "-"), ("mpi", "dynamic", "-"), ("mpi", "static", "--")]:
        curve(ax, impl, var, s, "s", ls=ls)
    ax.plot(workers, workers, color="k", lw=.8, ls=":", label="ideal")
    ax.set_xscale("log", base=2); ax.set_yscale("log", base=2); ax.set_xticks(workers, [str(w) for w in workers])
    ax.set_title(f"{s}x{s} grid"); ax.set_xlabel("workers (threads or MPI ranks)"); ax.set_ylabel("speedup vs optimized sequential")
axs[0][0].legend(fontsize=7)
save(fig, "02_strong_scaling_speedup.png")

fig, axs = plt.subplots(1, len(sizes), figsize=(4.2 * len(sizes), 3.2), squeeze=False)
for ax, s in zip(axs[0], sizes):
    base = agg("strong", "seq", "optimized", s, 1)
    for impl, var, ls in [("pthreads", "dynamic", "-"), ("openmp", "dynamic", "-"), ("mpi", "dynamic", "-"), ("mpi", "static", "--")]:
        ws = [w for w in workers if agg("strong", impl, var, s, w)]
        ax.plot(ws, [base[0] / agg("strong", impl, var, s, w)[0] / w for w in ws], marker="o", ms=4, color=C[impl], ls=ls, label=f"{impl} {var}")
    ax.axhline(1, color="k", lw=.8, ls=":"); ax.set_ylim(0, 1.4)
    ax.set_xscale("log", base=2); ax.set_xticks(workers, [str(w) for w in workers])
    ax.set_title(f"{s}x{s}"); ax.set_xlabel("workers"); ax.set_ylabel("efficiency E = S/p")
axs[0][0].legend(fontsize=7)
save(fig, "03_efficiency.png")

# ------------------------------------------------------------------ Amdahl fit (OpenMP dynamic, largest size)
S = sizes[-1]
pts = [(w, agg("strong", "openmp", "dynamic", S, 1)[0] / agg("strong", "openmp", "dynamic", S, w)[0]) for w in workers
       if agg("strong", "openmp", "dynamic", S, w) and agg("strong", "openmp", "dynamic", S, 1)]
fit_info = ""
if len(pts) >= 3:
    best = min(np.linspace(0, 1, 2001), key=lambda f: sum((1 / (f + (1 - f) / p) - sp) ** 2 for p, sp in pts))
    fit_info = f"Amdahl fit (OpenMP dynamic, {S}²): serial fraction f = {best:.3f}, asymptotic max speedup 1/f = {1 / best if best else float('inf'):.1f}"
    fig, ax = plt.subplots(figsize=(4.8, 3.4))
    pp = np.arange(1, 17)
    ax.plot(pp, 1 / (best + (1 - best) / pp), color="#999", label=f"Amdahl, f={best:.3f}")
    ax.plot(pp, pp, ls=":", color="k", lw=.8, label="ideal")
    ax.plot([p for p, _ in pts], [s for _, s in pts], "o-", color=C["openmp"], label="measured (OpenMP dynamic)")
    ax.axvline(4, color="#c33", ls="--", lw=.8); ax.text(4.1, 1.1, "4 physical cores", fontsize=7, color="#c33")
    ax.set_xlabel("threads"); ax.set_ylabel("speedup vs 1 thread"); ax.legend(fontsize=7); ax.set_title("Amdahl's law fit")
    save(fig, "04_amdahl.png")
    print(fit_info)
    open(os.path.join(RES, "amdahl_fit.txt"), "w").write(fit_info + "\n")

# ------------------------------------------------------------------ OpenMP scheduling
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
ax = axs[0]
labels = [f"{v}" for v in ("static", "dynamic", "guided")]
for i, v in enumerate(("static", "dynamic", "guided")):
    ys = [agg("strong", "openmp", v, s, 4) for s in sizes]
    if all(ys):
        ax.bar(np.arange(len(sizes)) + (i - 1) * .27, [a[0] for a in ys], .27, label=v,
               yerr=[[a[0] - a[1] for a in ys], [a[2] - a[0] for a in ys]], capsize=2)
ax.set_xticks(range(len(sizes)), [f"{s}²" for s in sizes]); ax.set_ylabel("t_sim (s), 4 threads"); ax.set_title("OpenMP schedule (chunk 8)"); ax.legend(fontsize=7)
ax = axs[1]
cv = {}
for r in bench:
    if r["suite"] == "chunk":
        cv.setdefault(r["impl"], {}).setdefault(r["variant"], []).append(r["t_sim"])
if cv:
    for impl, col in (("omp-dynamic", "#2ca02c"), ("omp-guided", "#ff7f0e")):
        if impl in cv:
            ks = sorted(cv[impl], key=lambda x: int(x[1:]))
            ax.plot([int(k[1:]) for k in ks], [st.median(cv[impl][k]) for k in ks], "o-", color=col, label=impl)
    if "omp-static" in cv:
        ax.axhline(st.median(cv["omp-static"]["default"]), color="k", ls="--", lw=.8, label="static")
    ax.set_xscale("log", base=2); ax.set_xlabel("chunk size (rows)"); ax.set_ylabel("t_sim (s)"); ax.set_title("Chunk size / scheduling overhead, 1024², 4 threads"); ax.legend(fontsize=7)
save(fig, "05_openmp_scheduling.png")

# ------------------------------------------------------------------ MPI static vs dynamic LB
fig, axs = plt.subplots(1, 3, figsize=(12, 3.4))
S = 1024 if 1024 in sizes else sizes[-1]
ws = [w for w in workers if w > 1]
for k, (var, col) in enumerate((("static", "#d62728"), ("dynamic", "#1f77b4"))):
    a = [agg("strong", "mpi", var, S, w) for w in ws]; im = [agg("strong", "mpi", var, S, w, "imbalance") for w in ws]
    if all(a):
        axs[0].bar(np.arange(len(ws)) + (k - .5) * .38, [x[0] for x in a], .38, color=col, label=var, yerr=[[x[0] - x[1] for x in a], [x[2] - x[0] for x in a]], capsize=2)
        axs[1].bar(np.arange(len(ws)) + (k - .5) * .38, [x[0] for x in im], .38, color=col, label=var)
for ax, t, yl in zip(axs[:2], ("MPI time: static vs dynamic decomposition", "Load imbalance (max/mean compute time)"), ("t_sim (s)", "imbalance")):
    ax.set_xticks(range(len(ws)), [f"{w} ranks" for w in ws]); ax.set_title(f"{t}, {S}²", fontsize=8); ax.set_ylabel(yl); ax.legend(fontsize=7)
axs[1].axhline(1, color="k", lw=.8, ls=":")
# per-rank bars from rankstats
rs = os.path.join(RES, "raw", "rankstats.txt")
if os.path.exists(rs):
    blocks, cur = {}, None
    for ln in open(rs):
        if ln.startswith("###"):
            m = re.search(r"strong mpi (\w+) size=1024 workers=4", ln)
            cur = m.group(1) if m else None
        elif ln.startswith("RANKSTAT") and cur:
            d = dict(kv.split("=") for kv in ln.split()[1:])
            blocks.setdefault(cur, []).append(d)
    if "static" in blocks and "dynamic" in blocks:
        ax = axs[2]
        for k, (var, off) in enumerate((("static", -.2), ("dynamic", .2))):
            comp = [float(d["comp"]) for d in blocks[var]]; idle = [float(d["idle"]) for d in blocks[var]]
            x = np.arange(len(comp)) + off
            ax.bar(x, comp, .38, color="#1f77b4" if var == "dynamic" else "#d62728", alpha=.9, label=f"{var}: compute")
            ax.bar(x, idle, .38, bottom=comp, color="#ddd", hatch="//", edgecolor="#999", label=f"{var}: idle (waiting)")
        ax.set_xticks(range(4), [f"rank {i}" for i in range(4)]); ax.set_ylabel("seconds"); ax.set_title("Per-rank compute vs idle, 4 ranks, 1024², run 1", fontsize=8); ax.legend(fontsize=6)
save(fig, "06_mpi_load_balancing.png")

# ------------------------------------------------------------------ Hybrid / paradigm comparison at 4 and 8 cores
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
for ax, W in zip(axs, (4, 8)):
    items = [("pthreads\n(dyn)", agg("strong", "pthreads", "dynamic", S, W)), ("OpenMP\n(dyn)", agg("strong", "openmp", "dynamic", S, W)),
             ("MPI\n(dyn LB)", agg("strong", "mpi", "dynamic", S, W))]
    for v, lab in (("1x4", "hybrid\n1x4"), ("2x2", "hybrid\n2x2"), ("4x1", "hybrid\n4x1"), ("2x4", "hybrid\n2x4"), ("4x2", "hybrid\n4x2")):
        a = agg("strong", "hybrid", v, S, W)
        if a:
            items.append((lab, a))
    items = [(l, a) for l, a in items if a]
    cols = [C["pthreads"], C["openmp"], C["mpi"]] + [C["hybrid"]] * 5
    ax.bar(range(len(items)), [a[0] for _, a in items], color=cols[:len(items)], yerr=[[a[0] - a[1] for _, a in items], [a[2] - a[0] for _, a in items]], capsize=2)
    sq = agg("strong", "seq", "optimized", S, 1)
    ax.axhline(sq[0], color="k", ls="--", lw=.8); ax.text(0, sq[0], " sequential", va="bottom", fontsize=7)
    ax.set_xticks(range(len(items)), [l for l, _ in items], fontsize=7); ax.set_ylabel("t_sim (s)"); ax.set_title(f"{W} workers, {S}²")
save(fig, "07_paradigm_comparison.png")

# ------------------------------------------------------------------ weak scaling
wk = {}
for r in bench:
    if r["suite"] == "weak":
        wk.setdefault((r["impl"], r["workers"]), []).append((r["t_sim"], r["size"]))
if wk:
    fig, ax = plt.subplots(figsize=(4.8, 3.4))
    for impl in ("openmp", "mpi"):
        ws_ = sorted(w for (i, w) in wk if i == impl)
        if ws_:
            t1 = st.median([t for t, _ in wk[(impl, ws_[0])]])
            ax.plot(ws_, [t1 / st.median([t for t, _ in wk[(impl, w)]]) for w in ws_], "o-", color=C[impl], label=f"{impl}: T(1)/T(p)")
    ax.axhline(1, color="k", ls=":", lw=.8)
    ax.set_xscale("log", base=2); ax.set_xticks([1, 2, 4, 8], ["1", "2", "4", "8"]); ax.set_ylim(0, 1.3)
    ax.set_xlabel("workers (cells per worker ≈ constant)"); ax.set_ylabel("weak-scaling efficiency"); ax.set_title("Weak scaling (512² cells per worker)")
    ax.legend(fontsize=7)
    save(fig, "08_weak_scaling.png")

# ------------------------------------------------------------------ MPI micro / variants
mp = os.path.join(RES, "micro.txt")
if os.path.exists(mp):
    txt = open(mp).read()
    m = re.search(r"# mpi_pingpong.*?\n(bytes,one_way_us,MB_per_s\n(?:[\d.,]+\n)+)", txt)
    if m:
        d = np.array([[float(x) for x in ln.split(",")] for ln in m.group(1).strip().split("\n")[1:]])
        fig, axs = plt.subplots(1, 2, figsize=(9, 3.2))
        axs[0].loglog(d[:, 0], d[:, 1], "o-"); axs[0].set_xlabel("message bytes"); axs[0].set_ylabel("one-way time (µs)")
        axs[0].set_title("MPI ping-pong latency (2 ranks, shared-memory)")
        axs[1].semilogx(d[:, 0], d[:, 2], "o-", color="#d62728"); axs[1].set_xlabel("message bytes"); axs[1].set_ylabel("MB/s"); axs[1].set_title("effective bandwidth")
        save(fig, "09_mpi_pingpong.png")

hv = {}
for r in bench:
    if r["suite"] in ("halo", "period"):
        hv.setdefault((r["suite"], r["variant"]), []).append(r["t_sim"])
if hv:
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.2))
    names = [v for (s, v) in hv if s == "halo"]
    axs[0].bar(range(len(names)), [st.median(hv[("halo", n)]) for n in names], color="#d62728")
    axs[0].set_xticks(range(len(names)), names, fontsize=7); axs[0].set_ylabel("t_sim (s)"); axs[0].set_title("Halo exchange variants (4 ranks, 1024²)")
    ks = sorted([v for (s, v) in hv if s == "period"], key=lambda x: int(x[1:]))
    axs[1].plot([int(k[1:]) for k in ks], [st.median(hv[("period", k)]) for k in ks], "o-", color="#1f77b4")
    axs[1].set_xlabel("rebalance every K steps"); axs[1].set_ylabel("t_sim (s)"); axs[1].set_title("Dynamic LB: rebalancing period (4 ranks, 1024²)")
    save(fig, "10_halo_and_rebalance_period.png")

# ------------------------------------------------------------------ ensemble
en = load("ensemble.csv")
if en:
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.2))
    for mode, col in (("static", "#d62728"), ("dynamic", "#1f77b4")):
        ws_ = sorted({int(r["workers"]) for r in en if r["mode"] == mode})
        t = [st.median([float(r["wall"]) for r in en if r["mode"] == mode and int(r["workers"]) == w]) for w in ws_]
        im = [st.median([float(r["imbalance"]) for r in en if r["mode"] == mode and int(r["workers"]) == w]) for w in ws_]
        axs[0].plot(ws_, t, "o-", color=col, label=mode); axs[1].plot(ws_, im, "o-", color=col, label=mode)
    axs[0].set_xlabel("worker ranks"); axs[0].set_ylabel("wall time (s), 64 scenarios of 256²"); axs[0].set_title("Master-worker ensemble: wall time"); axs[0].legend(fontsize=7)
    axs[1].set_xlabel("worker ranks"); axs[1].set_ylabel("imbalance (max/mean busy)"); axs[1].set_title("Worker load imbalance"); axs[1].axhline(1, color="k", ls=":", lw=.8)
    save(fig, "11_ensemble_master_worker.png")
    chk = {r["checksum"] for r in en}
    print("ensemble checksums distinct values:", len(chk), "(1 expected)")
print("done")
