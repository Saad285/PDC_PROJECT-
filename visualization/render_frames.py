#!/usr/bin/env python3
"""FireGrid visualiser.  Reads FGF1 frames written by the C programs (--dump-dir/--dump-every)
and renders PNG/GIF outputs.  Rendering is deliberately separate from the simulation so it never
contaminates the timing benchmarks.

  python visualization/render_frames.py anim   FRAMES_DIR OUT.gif          # fire spreading animation
  python visualization/render_frames.py sheet  FRAMES_DIR OUT.png          # 6-panel progression sheet
  python visualization/render_frames.py evac   FRAME.fgf  OUT.png          # population / hazard / shelters
  python visualization/render_frames.py prob   FRAME.fgf  OUT.png          # ensemble burn-probability map
"""
import glob, os, struct, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

# 1 NOFUEL, 2 UNBURNED, 3 BURNING, 4 BURNED
CMAP = ListedColormap(["#000000", "#8d99a6", "#3f8f3a", "#ff5a1f", "#2b2118"])  # index 0 unused
LEGEND = [Patch(color="#8d99a6", label="no fuel (road/river/border)"), Patch(color="#3f8f3a", label="vegetation"),
          Patch(color="#ff5a1f", label="burning"), Patch(color="#2b2118", label="burned")]


def read_fgf(path):
    with open(path, "rb") as f:
        if f.read(4) != b"FGF1":
            raise ValueError(f"{path}: not an FGF1 file")
        M, step, nplanes = struct.unpack("<iii", f.read(12))
        planes = [np.frombuffer(f.read(M * M), dtype=np.uint8).reshape(M, M) for _ in range(nplanes)]
    return M, step, planes


def frames(d):
    fs = sorted(glob.glob(os.path.join(d, "frame_*.fgf")))
    if not fs:
        sys.exit(f"no frames in {d} (run a simulation with --dump-dir {d} --dump-every N)")
    return fs


def draw(ax, state, step, M, title=None):
    ax.imshow(state, cmap=CMAP, vmin=0, vmax=4, interpolation="nearest")
    burned = int(((state == 3) | (state == 4)).sum())
    ax.set_title(title or f"step {step}   burned {100.0 * burned / (M * M):.1f}%", fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])


def anim(d, out):
    from PIL import Image
    import io
    imgs = []
    for p in frames(d):
        M, step, pl = read_fgf(p)
        if step == 99999:
            continue
        fig, ax = plt.subplots(figsize=(4.6, 4.9), dpi=90)
        draw(ax, pl[0], step, M)
        ax.legend(handles=LEGEND, loc="upper center", bbox_to_anchor=(.5, -.01), ncol=2, fontsize=6, frameon=False)
        buf = io.BytesIO(); fig.savefig(buf, format="png", bbox_inches="tight"); plt.close(fig)
        buf.seek(0); imgs.append(Image.open(buf).convert("P", palette=Image.ADAPTIVE))
    imgs[0].save(out, save_all=True, append_images=imgs[1:], duration=120, loop=0)
    print("wrote", out, f"({len(imgs)} frames)")


def sheet(d, out):
    fs = [f for f in frames(d) if read_fgf(f)[1] != 99999]
    idx = np.linspace(0, len(fs) - 1, 6).astype(int)
    fig, axs = plt.subplots(2, 3, figsize=(10, 7))
    for ax, i in zip(axs.flat, idx):
        M, step, pl = read_fgf(fs[i]); draw(ax, pl[0], step, M)
    fig.legend(handles=LEGEND, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("FireGrid: wildfire spread (Alexandridis CA model, synthetic terrain, wind from 135°)", fontsize=11)
    fig.tight_layout(rect=(0, .04, 1, .97)); fig.savefig(out, dpi=130); plt.close(fig); print("wrote", out)


def evac(path, out):
    M, step, pl = read_fgf(path)
    if len(pl) < 3:
        sys.exit("frame has no population/flags planes (run the simulation with --evac and --dump-dir)")
    state, pop, flags = pl
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.4))
    draw(axs[0], state, step, M, "final fire state")
    ov = np.ma.masked_where(pop < 4, pop)
    axs[0].imshow(ov, cmap="Blues", alpha=.55, interpolation="nearest")
    axs[1].imshow(state, cmap=CMAP, vmin=0, vmax=4, interpolation="nearest", alpha=.55)
    haz = np.ma.masked_where((flags & 1) == 0, np.ones_like(flags))
    axs[1].imshow(haz, cmap=ListedColormap(["#ffd400"]), alpha=.9, interpolation="nearest")
    unr = np.ma.masked_where((flags & 4) == 0, np.ones_like(flags))
    axs[1].imshow(unr, cmap=ListedColormap(["#ff00aa"]), alpha=1, interpolation="nearest")
    sh = np.argwhere((flags & 2) != 0)
    axs[1].scatter(sh[:, 1], sh[:, 0], marker="*", s=220, c="#00a2ff", edgecolors="k", linewidths=.8, zorder=5, label="shelter")
    axs[1].set_title("emergency view: hazard zone (yellow), shelters (blue stars)", fontsize=9)
    axs[0].set_title("fire state + population density (blue)", fontsize=9)
    axs[1].set_xticks([]); axs[1].set_yticks([]); axs[1].legend(loc="lower right", fontsize=7)
    fig.tight_layout(); fig.savefig(out, dpi=130); plt.close(fig); print("wrote", out)


def prob(path, out):
    M, step, pl = read_fgf(path)
    fig, ax = plt.subplots(figsize=(6, 5.4))
    im = ax.imshow(pl[0] / 255.0 * 100.0, cmap="inferno", vmin=0, vmax=100, interpolation="nearest")
    fig.colorbar(im, ax=ax, label="% of scenarios in which the cell burned")
    ax.set_title("Ensemble burn-probability map (wind/seed/horizon scenarios)", fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout(); fig.savefig(out, dpi=130); plt.close(fig); print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("anim", "sheet", "evac", "prob"):
        sys.exit(__doc__)
    {"anim": anim, "sheet": sheet, "evac": evac, "prob": prob}[sys.argv[1]](sys.argv[2], sys.argv[3])
