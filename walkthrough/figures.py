"""Render the central slices of the demonstration on common physical scales."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

from phantom import CENTERS, ECHO_S

INK = "#193342"
BLUE = "#176381"
ORANGE = "#ac481b"
TEAL = "#15765f"
FIELD = "RdBu_r"
SOURCE = "magma"
WHITE = "#ffffff"
MUTED = "#4d6270"
REGION_COLORS = [ORANGE, BLUE, TEAL]


def begin(title, subtitle, height=6.4):
    fig = plt.figure(figsize=(10, height), facecolor=WHITE)
    fig.text(.06, .965, title, color=INK, size=21, weight="bold", va="top")
    fig.text(.06, .895, subtitle, color=MUTED, size=11, va="top")
    return fig


def axes_grid(fig, rows, columns, bottom=.08, top=.80, wspace=.25, hspace=.42):
    return fig.add_gridspec(rows, columns, left=.06, right=.95, bottom=bottom, top=top,
                            wspace=wspace, hspace=hspace)


def slab(data, plane):
    if plane == "axial":
        return data[:, :, 40].T
    return data[:, 56, :].T  # y = +8 mm, B0 along the displayed vertical axis


def tile(fig, spec, data, title, cmap, limits, unit, plane="axial", legends=True):
    ax = fig.add_subplot(spec)
    im = ax.imshow(slab(data, plane), origin="lower", cmap=cmap, vmin=limits[0],
                   vmax=limits[1], interpolation="nearest", aspect="equal")
    ax.set_title(title, color=INK, fontsize=11, weight="bold", pad=5)
    ax.set_axis_off()
    if legends:
        bar = fig.colorbar(im, ax=ax, orientation="horizontal", pad=.038, fraction=.052,
                           shrink=.87, aspect=35, ticks=[limits[0], np.mean(limits), limits[1]])
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=0, labelsize=8, colors=MUTED, pad=2)
        bar.set_label(unit, fontsize=9, color=MUTED, labelpad=1)
    return ax


def save(fig, path):
    fig.savefig(path, dpi=168, facecolor=WHITE)
    plt.close(fig)


def echo_figure(m, target):
    fig = begin("What the scanner records", "Three of seven simulated echoes  •  Axial slice at z = 0 mm")
    grid = axes_grid(fig, 2, 3, bottom=.07, top=.81, wspace=.13, hspace=.47)
    for col, echo in enumerate([0, 3, 6]):
        comp = m["gre"][..., echo]
        tile(fig, grid[0, col], abs(comp), f"Magnitude  ·  {int(1000*ECHO_S[echo])} ms",
             "gray", [0, 1], "signal (a.u.)")
        tile(fig, grid[1, col], np.angle(comp), f"Wrapped phase  ·  {int(1000*ECHO_S[echo])} ms",
             "twilight_shifted", [-np.pi, np.pi], "radians")
    save(fig, target / "01-echoes.png")


def fit_figure(m, target):
    fig = begin("How the echo trains become maps",
                "Center of insert B  •  Seven complex samples at 4 ms intervals  •  Axial R₂* map", height=4.55)
    grid = axes_grid(fig, 1, 3, bottom=.22, top=.69, wspace=.38)
    signal = m["gre"][65, 56, 40, :]
    echo_ms = ECHO_S * 1000
    magnitude = abs(signal)
    phase = np.angle(signal)
    unwrapped = np.unwrap(phase)
    fit_phase = np.polyval(np.polyfit(echo_ms, unwrapped, 1), echo_ms)
    fit_mag = np.exp(np.polyval(np.polyfit(echo_ms, np.log(magnitude), 1), echo_ms))
    panels = [("Magnitude decay", "signal (a.u.)"), ("Phase accumulation", "radians")]
    for i, (title, ylabel) in enumerate(panels):
        ax = fig.add_subplot(grid[0, i])
        ax.set(title=title, xlabel="echo time (ms)", ylabel=ylabel, xticks=echo_ms[::2])
        ax.title.set(fontsize=13, weight="bold", color=INK)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#dae3e6", lw=.7)
        if i == 0:
            ax.plot(echo_ms, fit_mag, color=BLUE, lw=2.3, label="exponential fit")
            ax.scatter(echo_ms, magnitude, color=INK, s=21, zorder=3, label="sample")
        else:
            ax.plot(echo_ms, fit_phase, color=BLUE, lw=2.3, label="unwrapped fit")
            ax.scatter(echo_ms, unwrapped, s=30, facecolors=WHITE, edgecolors=BLUE, zorder=3,
                       label="unwrapped")
            ax.scatter(echo_ms, phase, s=15, marker="x", color=ORANGE, zorder=4, label="wrapped")
        ax.legend(frameon=False, fontsize=8, loc="best")
    tile(fig, grid[0,2], m["rate_fit"], "Fitted R₂*", "viridis", [15, 41], "s⁻¹")
    fig.text(.06, .045, f"Fitted R₂* = {m['rate_fit'][65,56,40]:.2f} s⁻¹     •     "
             f"Fitted total frequency = {m['total_fit'][65,56,40]:.2f} Hz", color=INK, size=10)
    save(fig, target / "02-echo-fits.png")


def inversion_figure(m, target):
    fig = begin("From frequency shift to susceptibility",
                "Coronal slice at y = +8 mm through A and B  •  Main field B₀ points vertically")
    grid = axes_grid(fig, 2, 3, top=.81, bottom=.06, wspace=.19, hspace=.43)
    panels = [(m["total_fit"], "Total frequency", "viridis", [0, 45], "Hz"),
              (m["calibration_hz"], "Neutral-bath calibration", "viridis", [0, 45], "Hz"),
              (m["total_fit"] - m["calibration_hz"], "Local frequency", FIELD, [-6, 6], "Hz"),
              (1000*m["net"], "Assigned susceptibility", FIELD, [-100, 100], "ppb"),
              (1000*m["qsm"], "Regularized inversion", FIELD, [-100, 100], "ppb"),
              (1000*(m["qsm"]-m["net"]), "Estimate minus assigned", FIELD, [-25, 25], "ppb")]
    for i, (data, title, cmap, limits, units) in enumerate(panels):
        tile(fig, grid[i//3, i%3], data, title, cmap, limits, units, plane="coronal")
    save(fig, target / "03-field-inversion.png")


def separation_figure(m, target):
    fig = begin("What can cancel in a QSM voxel?",
                "Axial slice  •  Assigned source magnitudes and estimates from the phantom’s two equations")
    grid = axes_grid(fig, 2, 3, top=.81, bottom=.06, wspace=.16, hspace=.43)
    for row, title in enumerate(["Assigned", "Estimated"]):
        keys = ("para", "dia", "net") if row == 0 else ("para_fit", "dia_fit", "qsm")
        for col, (key, name) in enumerate(zip(keys, ["paramagnetic", "dia. magnitude", "signed net"])):
            data = m["para_fit"] - m["dia_fit"] if row == 1 and col == 2 else m[key]
            ax = tile(fig, grid[row,col], 1000*data,
                      f"{title} {name}", FIELD if col == 2 else SOURCE,
                      [-100, 100] if col == 2 else [0, 125], "ppb")
            if row == col == 0:
                for region,(cx,cy) in CENTERS.items():
                    ax.text(cx+48, cy+48, region, ha="center", va="center", color=WHITE,
                            weight="bold", size=9, bbox=dict(facecolor=INK, edgecolor="none", alpha=.80, pad=1))
    save(fig, target / "04-components.png")


def coverage_figure(m, rows, target):
    fig = begin("Which voxels enter the regional mean?",
                "Atlas denominator, joint support and counts from the regional extractor", height=4.60)
    grid = axes_grid(fig, 1, 3, top=.745, bottom=.18, wspace=.28)
    index = {(row["region"], row["map"]): row for row in rows}
    ax = fig.add_subplot(grid[0,0])
    ax.imshow(slab(m["tissue"], "axial"), cmap=ListedColormap(["#f4f6f5","#dce5e7"]), origin="lower")
    atlas = slab(m["atlas"], "axial")
    ax.imshow(np.ma.masked_equal(atlas,0), cmap=ListedColormap(REGION_COLORS),
              origin="lower", vmin=1, vmax=3, interpolation="nearest")
    for region,(cx,cy) in CENTERS.items():
        ax.text(cx+48,cy+48,region,weight="bold",ha="center",va="center",color=WHITE)
    ax.set_title("Full atlas labels", color=INK, fontsize=12, weight="bold")
    ax.set_axis_off()
    ax = fig.add_subplot(grid[0,1])
    support = m["tissue"].astype(int) + m["common"].astype(int)
    ax.imshow(slab(support,"axial"), cmap=ListedColormap(["#f4f6f5","#eab989","#26796b"]),
              origin="lower", interpolation="nearest")
    for label in (1,2,3):
        ax.contour(atlas==label, levels=[.5], colors=INK, linewidths=.9)
    ax.set_title("Shared support", color=INK, fontsize=12, weight="bold")
    ax.set_axis_off()
    ax = fig.add_subplot(grid[0,2])
    for i, region in enumerate(CENTERS):
        row = index[region, "qsm"]
        value = row["coverage"] * 100
        ax.barh(i, value, color=REGION_COLORS[i], height=.46)
        ax.text(3,i,f"{value:.1f}%",color=WHITE,weight="bold",va="center",size=10)
    ax.axvline(90, color=INK,ls="--",lw=1.4)
    ax.set(xlim=(0,101),yticks=[0,1,2],yticklabels=CENTERS,xticks=[0,50,90],
           xlabel="shared / atlas (%)")
    ax.set_title("3D coverage", color=INK, fontsize=12, weight="bold")
    ax.invert_yaxis()
    ax.spines[["right","top","left"]].set_visible(False)
    ax.tick_params(length=0)
    fig.text(.06,.07,"Green includes voxels retained by both masks. Tan marks excluded tissue. The dashed line is the 90% QC threshold.",
             color=MUTED,size=10)
    save(fig, target / "05-regional-coverage.png")
