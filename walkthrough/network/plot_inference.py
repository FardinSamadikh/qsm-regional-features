"""Compare a completed χ-sepnet-R2* run with the walkthrough's digital phantom."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
import nibabel as nib
import numpy as np


CHANNELS = (
    ("Paramagnetic", "para_truth_ppm", "para"),
    ("Diamagnetic magnitude", "dia_truth_ppm", "dia_magnitude"),
    ("Net susceptibility", "net_truth_ppm", "net"),
)


def generate(inputs, inference, destination):
    destination.mkdir(exist_ok=True, parents=True)
    reference = nib.load(inputs / "support.nii.gz")
    mask = np.asarray(reference.dataobj) > 0
    if not mask.any():
        raise ValueError("Empty phantom support")

    def read(folder, name):
        img = nib.load(folder / f"{name}.nii.gz")
        if img.shape != mask.shape or not np.allclose(img.affine, reference.affine, rtol=0, atol=1e-5):
            raise ValueError(f"{name} has a different grid from the phantom")
        data = img.get_fdata()
        if not np.isfinite(data[mask]).all():
            raise ValueError(f"{name} contains nonfinite samples")
        return data

    atlas = read(inputs, "atlas")
    fig, axes = plt.subplots(2, 3, figsize=(10.7, 6.9))
    fig.subplots_adjust(left=.12, right=.97, top=.79, bottom=.18, wspace=.14, hspace=.18)
    fig.text(.055, .94, "What did χ-sepnet recover?", fontsize=24, weight="bold", color="#18353a")
    fig.text(.055, .885, "χ-sepnet-R2* predictions on a seven-echo digital phantom at 3 T",
             fontsize=13, color="#455b60")
    fig.text(.045, .648, "Phantom\ntruth", ha="left", va="center", fontsize=12, weight="bold")
    fig.text(.045, .329, "Network\noutput", ha="left", va="center", fontsize=12, weight="bold")
    z = mask.shape[2] // 2
    rows = []
    for j, (title, known, predicted) in enumerate(CHANNELS):
        truth = 1000 * read(inputs, known)
        output = 1000 * read(inference, predicted)
        norm = Normalize(vmin=0, vmax=125) if j < 2 else TwoSlopeNorm(vcenter=0, vmin=-105, vmax=105)
        for ax, data in zip(axes[:, j], (truth, output)):
            plane = np.ma.masked_where(~mask[:, :, z].T, data[:, :, z].T)
            im = ax.imshow(plane, origin="lower", cmap="viridis" if j < 2 else "RdBu_r",
                           norm=norm, interpolation="nearest", aspect="equal")
            ax.set_axis_off()
        axes[0, j].set_title(title, fontsize=12, weight="bold", pad=4)
        if j == 0:
            for number, letter in enumerate("ABC", start=1):
                x, y = np.argwhere(atlas[:, :, z] == number).mean(axis=0)
                axes[0, j].text(x, y, letter, ha="center", va="center", color="white",
                                fontsize=8, weight="bold",
                                bbox=dict(boxstyle="round,pad=.13", fc="#18252f", ec="none", alpha=.8))
        cax = fig.add_axes([.127 + .291*j, .109, .236, .014])
        bar = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both" if j==2 else "max")
        bar.set_label("Susceptibility (ppb)", fontsize=9)
        bar.ax.tick_params(labelsize=8)
        for label, roi in [("Full support", mask), *[(letter, mask & (atlas == i))
                                                      for i, letter in enumerate("ABC", start=1)]]:
            if not roi.any():
                raise ValueError(f"Missing expected phantom region {label}")
            diff = output[roi] - truth[roi]
            rows.append((label, predicted, int(roi.sum()), truth[roi].mean(), output[roi].mean(),
                         diff.mean(), np.abs(diff).mean()))

    fig.savefig(destination / "network-comparison.png", dpi=150, facecolor="white")
    plt.close(fig)
    with (destination / "network-metrics.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["region", "map", "voxels", "true_mean_ppb", "network_mean_ppb",
                         "bias_ppb", "mean_absolute_error_ppb"])
        for label, name, n, *values in rows:
            writer.writerow([label, name, n, *[f"{v:.4f}" for v in values]])
    # external.py records hashes and acquisition settings without copying model weights.
    provenance = json.loads((inference / "separation.json").read_text())
    (destination / "inference-provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phantom_volumes", type=Path)
    parser.add_argument("inference", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.phantom_volumes, args.inference, args.output)
