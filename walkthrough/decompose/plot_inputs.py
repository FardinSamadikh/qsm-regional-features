"""Plot generated DECOMPOSE input echoes from the MATLAB driver's input MAT."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_mat", type=Path)
    parser.add_argument("output_png", type=Path)
    args = parser.parse_args()
    arrays = loadmat(args.input_mat)
    te = arrays["TE_seconds"].ravel() * 1000
    mag, qsm = arrays["magnitude"], arrays["qsm_ppm"]
    assert mag.shape == qsm.shape == (7, 5, 2, 8)
    assert len({qsm[..., e].tobytes() for e in range(len(te))}) == len(te)
    colors = ["#ae4c20", "#007476", "#526a85"]
    samples = [(6, 0, 0), (0, 4, 0), (0, 0, 0)]
    labels = ["Higher positive-pool fraction", "Higher negative-pool fraction", "Equal pool fractions¹"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.7))
    fig.subplots_adjust(left=.083, right=.96, bottom=.27, top=.72, wspace=.30)
    fig.text(.056, .91, "Three synthetic voxels across eight echoes", fontsize=20, weight="bold", color="#1b3041")
    fig.text(.056, .824, "Inputs to DECOMPOSE-QSM  /  3 T  /  echo times 4–32 ms", fontsize=10.8, color="#506371")
    for dataset, ax, heading, units in zip([mag, qsm], axes, ["Signal magnitude", "Apparent susceptibility"],
                                          ["Normalized amplitude", "Susceptibility (ppm)"]):
        for ix, color, name in zip(samples, colors, labels):
            ax.plot(te, dataset[ix], "o-", color=color, ms=4, lw=1.7, label=name)
        ax.set_title(heading, loc="left", fontsize=12, weight="bold", color="#1b3041")
        ax.set(xlabel="Echo time (ms)", ylabel=units, xticks=[4, 8, 12, 16, 20, 24, 28, 32])
        ax.grid(axis="y", color="#dfe6e9", lw=.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#aab7bd")
    axes[0].set_ylim(0, 1.02)
    axes[1].axhline(0, lw=.6, color="#88979f", zorder=0)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center",
               bbox_to_anchor=(.5, .072), ncol=3, frameon=False, fontsize=9.3)
    fig.text(.056, .035, "¹ Positive and negative fractions are 0.10 each in this voxel. The remaining 0.80 is neutral.",
             fontsize=9, color="#506371")
    args.output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output_png, dpi=165, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
