"""Draft explainer movie for 'The Klimax Torus' (low-res draft).
Renders frames with matplotlib and pipes them into ffmpeg."""
import subprocess, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, FancyArrowPatch

W, H, DPI, FPS = 640, 360, 100, 15
OUT = sys.argv[1] if len(sys.argv) > 1 else "klimax_draft.mp4"
PHI = (1 + 5 ** 0.5) / 2

BG = "#0b0d14"; FG = "#e8e8ee"; DIM = "#8a8fa3"; GOLD = "#f2c14e"
C_HOLE, C_TUBE, C_MAJ, C_OUT = "#5aa9e6", "#f4a261", "#f2c14e", "#e76f51"

fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI, facecolor=BG)


def ease(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)


def fade(t, start, length=0.6):
    return ease((t - start) / length)


def new_ax(rect=(0, 0, 1, 1), xlim=(-1, 1), ylim=(-1, 1), equal=True):
    ax = fig.add_axes(rect)
    ax.set_facecolor(BG)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    if equal:
        ax.set_aspect("equal", adjustable="datalim")
    ax.axis("off")
    return ax


def caption(text, t=None, start=0, alpha=None, y=0.065, size=10.5, color=FG):
    a = alpha if alpha is not None else (fade(t, start) if t is not None else 1)
    if a <= 0:
        return
    fig.text(0.5, y, text, ha="center", va="center", color=color,
             fontsize=size, alpha=a, wrap=True)


def heading(text, alpha=1):
    fig.text(0.04, 0.93, text, ha="left", va="center", color=GOLD,
             fontsize=12, weight="bold", alpha=alpha)


# ---------- 3D torus wireframe, projected by hand ----------
def torus_lines(ax, R, r, rot, tilt, scale=1.0, color=FG, alpha=1.0, n_u=28, n_v=14, lw=0.7):
    segs, cols = [], []
    base = np.array(matplotlib.colors.to_rgb(color))

    def proj(u, v):
        x = (R + r * np.cos(v)) * np.cos(u)
        y = (R + r * np.cos(v)) * np.sin(u)
        z = r * np.sin(v)
        # spin about z, then tilt about x
        x, y = x * np.cos(rot) - y * np.sin(rot), x * np.sin(rot) + y * np.cos(rot)
        y, z = y * np.cos(tilt) - z * np.sin(tilt), y * np.sin(tilt) + z * np.cos(tilt)
        return x * scale, z * scale, y  # screen x, screen y, depth

    s = np.linspace(0, 2 * np.pi, 60)
    for u0 in np.linspace(0, 2 * np.pi, n_u, endpoint=False):  # tube rings
        X, Y, D = proj(np.full_like(s, u0), s)
        pts = np.stack([X, Y], 1)
        for i in range(len(s) - 1):
            segs.append(pts[i:i + 2]); cols.append(D[i])
    for v0 in np.linspace(0, 2 * np.pi, n_v, endpoint=False):  # long rings
        X, Y, D = proj(s, np.full_like(s, v0))
        pts = np.stack([X, Y], 1)
        for i in range(len(s) - 1):
            segs.append(pts[i:i + 2]); cols.append(D[i])
    cols = np.array(cols)
    span = (R + r)
    depth = 0.25 + 0.75 * (1 - (cols + span) / (2 * span))  # near = bright
    rgba = np.zeros((len(segs), 4))
    rgba[:, :3] = base
    rgba[:, 3] = np.clip(depth, 0, 1) * alpha
    ax.add_collection(LineCollection(segs, colors=rgba, linewidths=lw))


def arrow(ax, p0, p1, color, lw=1.6, alpha=1, both=True):
    style = "<|-|>" if both else "-|>"
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=9,
                                 color=color, lw=lw, alpha=alpha, zorder=5))


def cross_section(ax, R, r, alpha=1, full=True, fill=True):
    ax.plot([0, 0], [-2.2, 2.2], ls="--", color=DIM, lw=0.8, alpha=alpha)
    for sx in ([-1, 1] if full else [1]):
        ax.add_patch(Circle((sx * R, 0), r, facecolor=(0.95, 0.76, 0.31, 0.15 * alpha if fill else 0),
                            edgecolor=(0.91, 0.91, 0.93, alpha), lw=1.3, zorder=1))


# ================= scenes =================
def s_title(t, d):
    ax = new_ax(xlim=(-3, 3), ylim=(-1.7, 1.7))
    torus_lines(ax, PHI, 1, rot=0.35 * t, tilt=1.1, scale=0.7, color=GOLD, alpha=0.35 * fade(t, 0, 1))
    a = fade(t, 0.3, 1.0)
    fig.text(0.5, 0.58, "The Klimax Torus", ha="center", color=FG, fontsize=24, weight="bold", alpha=a)
    fig.text(0.5, 0.45, "the one ring shape whose sizes climb in powers of φ",
             ha="center", color=GOLD, fontsize=12, alpha=fade(t, 1.2))
    fig.text(0.5, 0.18, "Krimsey Lilleth  ·  draft explainer", ha="center", color=DIM,
             fontsize=9, alpha=fade(t, 2.0))


def s_torus(t, d):
    heading("1. A torus")
    ax = new_ax((0, 0.12, 1, 0.78), xlim=(-3, 3), ylim=(-1.5, 1.5))
    torus_lines(ax, PHI, 1, rot=0.5 * t, tilt=1.15 - 0.25 * np.sin(0.4 * t), scale=1.0, color=GOLD)
    caption("A torus is a ring or donut shape.", t, 0.3, y=0.1)
    caption("Two lengths set its shape.", t, 3.0, y=0.04)


def s_R_r(t, d):
    heading("2. The two lengths: R and r")
    ax = new_ax((0.05, 0.15, 0.9, 0.75), xlim=(-3.2, 3.2), ylim=(-1.5, 1.5))
    R, r = PHI, 1
    cross_section(ax, R, r)
    ax.text(0, 1.75, "axis", color=DIM, ha="center", fontsize=8)
    ax.text(-3.1, -1.4, "slice straight through the donut", color=DIM, fontsize=8)
    a1 = fade(t, 0.8)
    if a1 > 0:
        arrow(ax, (0, 0), (R, 0), C_MAJ, alpha=a1)
        ax.text(R / 2, 0.12, "R", color=C_MAJ, ha="center", fontsize=12, weight="bold", alpha=a1)
    a2 = fade(t, 3.5)
    if a2 > 0:
        arrow(ax, (R, 0), (R + r * np.cos(1.1), r * np.sin(1.1)), C_TUBE, alpha=a2)
        ax.text(R + 0.75, 0.5, "r", color=C_TUBE, fontsize=12, weight="bold", alpha=a2)
    caption("R (major radius): from the center line to the middle of the tube.", t, 0.8, y=0.1, size=9.5)
    caption("r (minor radius): how fat the tube is.", t, 3.5, y=0.04, size=9.5)


def s_four(t, d):
    heading("3. Every torus has four built-in sizes")
    ax = new_ax((0.03, 0.2, 0.94, 0.7), xlim=(-0.3, 3.4), ylim=(-1.3, 1.6))
    R, r = PHI, 1
    cross_section(ax, R, r, full=False)
    items = [("inner  R−r", R - r, C_HOLE, 0.5), ("minor  r", r, C_TUBE, 2.5),
             ("major  R", R, C_MAJ, 4.5), ("outer  R+r", R + r, C_OUT, 6.5)]
    ys = [-0.55, -0.8, -1.05, -1.3]
    for (name, val, col, st), yy in zip(items, ys):
        a = fade(t, st)
        if a <= 0:
            continue
        if name.startswith("minor"):
            arrow(ax, (R, 0), (R, r), col, alpha=a)
            ax.text(R + 0.06, 0.5, "r", color=col, fontsize=10, alpha=a)
        else:
            ax.plot([val, val], [yy, 0], color=col, lw=0.8, ls=":", alpha=a)
            ax.plot([val], [0], "o", color=col, ms=5, alpha=a)
        arrow(ax, (0, yy), (val, yy), col, lw=1.3, alpha=a)
        ax.text(val + 0.05, yy, name, color=col, fontsize=8.5, va="center", alpha=a)
    caption("Inner, minor, major, outer. Nobody picks these. The shape fixes them.", t, 0.5, y=0.08, size=9.5)


def s_question(t, d):
    heading("4. The question")
    ax = new_ax((0.12, 0.22, 0.76, 0.6), xlim=(0, 4.4), ylim=(0, 8.8), equal=False)
    vals = [1, 2, 4, 8]
    for i, v in enumerate(vals):
        a = fade(t, 0.8 + 0.5 * i)
        ax.bar(i + 0.6, v, width=0.55, color=GOLD, alpha=0.8 * a)
        ax.text(i + 0.6, v + 0.25, str(v), ha="center", color=FG, fontsize=9, alpha=a)
        if i:
            ax.text(i + 0.1, (v + vals[i - 1]) / 2 + 1.2, "×2", ha="center", color=GOLD, fontsize=9,
                    alpha=fade(t, 3.0))
    caption("Can the four sizes climb by the same multiplier each step?", t, 0.3, y=0.12, size=10)
    caption("Like 1, 2, 4, 8 (each one ×2). Math name: a geometric progression.", t, 3.0, y=0.05, size=9)


def ratio_curves(k):
    return 1 / (k - 1), k, (k + 1) / k


def s_sweep(t, d):
    heading("5. Change the shape and watch")
    # k path: 1.25 -> 1.95 -> PHI
    if t < 6:
        k = 1.25 + (1.95 - 1.25) * ease(t / 6)
    else:
        k = 1.95 + (PHI - 1.95) * ease((t - 6) / 4)
    axL = new_ax((0.01, 0.2, 0.36, 0.68), xlim=(-3.3, 3.3), ylim=(-2.2, 2.2))
    R, r = k, 1
    sc = 1.0
    cross_section(axL, R * sc, r * sc)
    axL.text(0, -2.1, f"R/r = {k:.3f}", color=FG, ha="center", fontsize=10)

    axR = fig.add_axes((0.47, 0.25, 0.49, 0.6), facecolor=BG)
    ks = np.linspace(1.15, 2.0, 300)
    a_, b_, c_ = ratio_curves(ks)
    axR.plot(ks, a_, color=C_TUBE, lw=1.5, label="minor ÷ inner")
    axR.plot(ks, b_, color=C_MAJ, lw=1.5, label="major ÷ minor")
    axR.plot(ks, c_, color=C_OUT, lw=1.5, label="outer ÷ major")
    axR.set_xlim(1.15, 2.0); axR.set_ylim(0.8, 3.2)
    axR.axvline(k, color=FG, lw=0.8, alpha=0.6)
    for val, col in zip(ratio_curves(k), (C_TUBE, C_MAJ, C_OUT)):
        axR.plot([k], [val], "o", color=col, ms=5)
    for s in axR.spines.values():
        s.set_color(DIM)
    axR.tick_params(colors=DIM, labelsize=7)
    axR.set_xlabel("shape  k = R/r", color=DIM, fontsize=8)
    axR.set_ylabel("step multiplier", color=DIM, fontsize=8)
    axR.legend(loc="upper right", fontsize=7, frameon=False, labelcolor=FG)
    end = fade(t, 10.2)
    if end > 0:
        axR.plot([PHI], [PHI], "o", ms=11, mfc="none", mec=FG, alpha=end)
        axR.text(PHI + 0.03, PHI - 0.35, "all three meet:\nk = φ ≈ 1.618", color=FG, fontsize=8, alpha=end)
    caption("Three step multipliers. For a clean climb they must all be equal.", alpha=1 - fade(t, 9.6), y=0.08, size=9.5)
    caption("They agree at exactly one shape: R/r = φ, the golden ratio.", t, 10.2, y=0.08, size=9.5)


def s_powers(t, d):
    heading("6. At R/r = φ")
    ax = new_ax((0.1, 0.24, 0.8, 0.62), xlim=(0, 4.4), ylim=(0, 3.1), equal=False)
    vals = [1 / PHI, 1, PHI, PHI ** 2]
    names = ["inner", "minor", "major", "outer"]
    cols = [C_HOLE, C_TUBE, C_MAJ, C_OUT]
    labs = ["φ⁻¹", "φ⁰", "φ¹", "φ²"]
    for i, v in enumerate(vals):
        a = fade(t, 0.4 + 0.5 * i)
        ax.bar(i + 0.6, v, width=0.55, color=cols[i], alpha=0.85 * a)
        ax.text(i + 0.6, v + 0.08, f"{labs[i]}", ha="center", color=FG, fontsize=11, alpha=a)
        ax.text(i + 0.6, -0.17, f"{names[i]}\n{v:.3f}", ha="center", va="top", color=DIM, fontsize=7.5, alpha=a)
        if i:
            ax.text(i + 0.1, max(v, vals[i - 1]) + 0.45, "×φ", ha="center", color=GOLD, fontsize=9,
                    alpha=fade(t, 3.0))
    caption("The four sizes become four powers of φ in a row. Every step is ×φ.", t, 0.4, y=0.1, size=9.5)
    caption("All of it comes from one fact: φ² = φ + 1.", t, 5.0, y=0.04, size=9.5, color=GOLD)


def s_rim(t, d):
    heading("7. Outer ÷ inner = φ³")
    ax = new_ax((0.05, 0.2, 0.9, 0.7), xlim=(-2.9, 2.9), ylim=(-1.6, 1.6))
    a = fade(t, 0.3)
    th = np.linspace(0, 2 * np.pi, 200)
    ax.fill(PHI ** 2 * np.cos(th), PHI ** 2 * np.sin(th) * 0.55, color=GOLD, alpha=0.15 * a)
    ax.fill(PHI ** -1 * np.cos(th), PHI ** -1 * np.sin(th) * 0.55, color=BG, alpha=a)
    ax.plot(PHI ** 2 * np.cos(th), PHI ** 2 * np.sin(th) * 0.55, color=C_OUT, lw=1.4, alpha=a)
    ax.plot(PHI ** -1 * np.cos(th), PHI ** -1 * np.sin(th) * 0.55, color=C_HOLE, lw=1.4, alpha=a)
    ax.text(0, 0, "inner", color=C_HOLE, ha="center", va="center", fontsize=8, alpha=a)
    ax.text(PHI ** 2 * 0.72, -1.25, "outer", color=C_OUT, fontsize=8, alpha=a)
    caption("Seen from above, the outer edge is φ³ ≈ 4.236 times the inner edge.", t, 0.3, y=0.1, size=9.5)
    caption("That number is the key to stacking them.", t, 3.2, y=0.04, size=9.5)


def s_chain(t, d):
    heading("8. The Klimax chain (the ladder)")
    # Tori T_n: r_n = PHI^(3(n-1)), R_n = PHI*r_n, n from -1..5
    zoom = np.exp(np.log(PHI ** 3) * (ease(t / (d - 2)) * 2.6))  # zoom out ~ phi^7.8
    Wv = 3.0 * zoom
    ax = new_ax((0.0, 0.17, 0.72, 0.74), xlim=(-Wv, Wv), ylim=(-0.75 * Wv, 0.75 * Wv))
    ax.plot([0, 0], [-Wv, Wv], ls="--", color=DIM, lw=0.6)
    palette = ["#5aa9e6", "#f4a261", "#f2c14e", "#e76f51", "#9b8cf2", "#6fd3a7", "#f28fc0", "#5aa9e6"]
    shown = []
    for n in range(-3, 5):
        rn = PHI ** (3 * n); Rn = PHI * rn
        col = palette[n % len(palette)]
        for sx in (-1, 1):
            ax.add_patch(Circle((sx * Rn, 0), rn, facecolor=matplotlib.colors.to_rgba(col, 0.25),
                                edgecolor=col, lw=1))
        # tangency mark at outer rim
        if rn < Wv * 2:
            ax.plot([Rn + rn, -(Rn + rn)], [0, 0], "D", color=FG, ms=3)
        shown.append(n)
    # ladder on the right
    lad = fig.add_axes((0.75, 0.17, 0.22, 0.72), facecolor=BG)
    lad.axis("off")
    lad.set_xlim(0, 1)
    center = 2 + ease(t / (d - 2)) * 7.8  # exponent near view edge
    lad.set_ylim(center - 7, center + 3)
    for k in range(int(np.ceil(center - 6.6)), int(center + 2.6) + 1):
        owner = (k + 1) // 3  # T_n owns phi^(3n-1)..phi^(3n+2)
        col = palette[owner % len(palette)]
        contact = (k - 2) % 3 == 0
        lad.plot([0.35, 0.95], [k, k], color=col, lw=2)
        lad.text(0.3, k, f"$\\varphi^{{{k}}}$", color=FG if contact else col, ha="right", va="center", fontsize=7)
        if contact:
            lad.plot([0.65], [k], "D", color=FG, ms=4)
    caption("Stack Klimax tori so each one just touches the next. Each is φ³ times bigger.", t, 0.3, y=0.09, size=9)
    caption("One torus's outer radius = the next one's inner radius. Every power of φ appears, no gaps.", t, 7.0, y=0.035, size=9,
            color=GOLD)


def s_three(t, d):
    heading("9. Why φ and not some other neat number?")
    ax = new_ax((0.04, 0.22, 0.92, 0.62), xlim=(-0.5, 17.5), ylim=(-2.4, 2.4), equal=False)
    a1 = fade(t, 0.3)
    ax.text(-0.4, 1.9, "R/r = 3:  sizes 1, 2, 3, 4 (each step +1), and chaining still works", color=FG, fontsize=9, alpha=a1)
    ax.plot([0, 17], [1.0, 1.0], color=DIM, lw=0.8, alpha=a1)
    seq = [1, 2, 3, 4, 6, 8, 12, 16]
    for i, v in enumerate(seq):
        a = fade(t, 2.5 + 0.5 * i)
        ax.plot([v, v], [0.75, 1.25], color=C_OUT, lw=2, alpha=a)
        ax.text(v, 0.4, str(v), ha="center", color=C_OUT, fontsize=8, alpha=a)
    ax.text(5.5, 1.45, "steps: ×2, then ×3/2, ×4/3, ×3/2... uneven", color=C_OUT, fontsize=8, alpha=fade(t, 6.5))
    a2 = fade(t, 8)
    ax.text(-0.4, -0.6, "R/r = φ:  every step ×φ", color=FG, fontsize=9, alpha=a2)
    ax.plot([0, 17], [-1.5, -1.5], color=DIM, lw=0.8, alpha=a2)
    k = -1
    while PHI ** k < 17.5:
        ax.plot([PHI ** k] * 2, [-1.75, -1.25], color=GOLD, lw=2, alpha=a2)
        k += 1
    ax.text(10, -2.15, "same ratio forever, nothing skipped", color=GOLD, fontsize=8, alpha=fade(t, 9))
    caption("Chaining multiplies sizes. A +1 pattern gets stretched out of shape. A ×φ pattern survives.", t, 0.3, y=0.1, size=9)
    caption("Only at R/r = φ does each torus's own ladder match the chain's ladder.", t, 9.5, y=0.04, size=9, color=GOLD)


def s_status(t, d):
    heading("10. What's new, what isn't")
    lines = [
        ("Proven in the paper:", GOLD, 0.3),
        ("•  R/r = φ is the only shape whose four sizes climb by one multiplier.", FG, 0.8),
        ("•  Touching Klimax tori form a gapless ladder of every power of φ.", FG, 1.6),
        ("Not new:", GOLD, 3.6),
        ("•  the algebra (φ² = φ + 1); golden chains of touching circles/spheres", FG, 4.1),
        ("    (Coxeter); φ-power tilings (Bryant & Hobill).", FG, 4.1),
        ("Open question:", GOLD, 6.5),
        ("•  shapes φ and φ³ swap roles when chained. Does that mean anything?", FG, 7.0),
    ]
    y = 0.8
    for text, col, st in lines:
        fig.text(0.07, y, text, color=col, fontsize=9.5 if col == FG else 10, alpha=fade(t, st))
        y -= 0.085 if col == FG else 0.095


def s_end(t, d):
    ax = new_ax(xlim=(-3, 3), ylim=(-1.7, 1.7))
    torus_lines(ax, PHI, 1, rot=0.35 * t, tilt=1.1, scale=0.7, color=GOLD, alpha=0.3)
    fig.text(0.5, 0.6, "The Klimax Torus", ha="center", color=FG, fontsize=20, weight="bold", alpha=fade(t, 0))
    fig.text(0.5, 0.48, "Krimsey Lilleth  ·  doi.org/10.5281/zenodo.20821924", ha="center", color=DIM,
             fontsize=9, alpha=fade(t, 0.5))
    fig.text(0.5, 0.4, "preprint, submitted to the Fibonacci Quarterly", ha="center", color=GOLD,
             fontsize=9, alpha=fade(t, 1.0))


SCENES = [(s_title, 5), (s_torus, 7), (s_R_r, 8), (s_four, 10), (s_question, 7), (s_sweep, 14),
          (s_powers, 9), (s_rim, 7), (s_chain, 16), (s_three, 14), (s_status, 11), (s_end, 6)]


def main():
    ff = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba",
                           "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-", "-c:v", "libx264",
                           "-pix_fmt", "yuv420p", "-crf", "26", OUT], stdin=subprocess.PIPE)
    only = sys.argv[2] if len(sys.argv) > 2 else None
    for fn, d in SCENES:
        if only and fn.__name__ != only:
            continue
        nf = int(d * FPS)
        for i in range(nf):
            t = i / FPS
            fig.clf()
            fn(t, d)
            # fade in/out between scenes
            edge = min(t / 0.4, (d - t) / 0.4, 1)
            if edge < 1:
                fig.patches.append(matplotlib.patches.Rectangle((0, 0), 1, 1, transform=fig.transFigure,
                                                                color=BG, alpha=1 - max(edge, 0), zorder=100))
            fig.canvas.draw()
            ff.stdin.write(fig.canvas.buffer_rgba().tobytes())
        print(fn.__name__, "done", flush=True)
    ff.stdin.close(); ff.wait()


if __name__ == "__main__":
    main()
