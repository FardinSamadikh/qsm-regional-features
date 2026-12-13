"""Select the repository's 40 cortical parcels and measure their source-map coverage."""
import argparse
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Patch
import nibabel as nib
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[3]))
from anatomical_regions import digest, load_sources, read_gre
from atlas_regions import PARCELS, regions


COLORS = {"Frontal": "#ffc35e", "Cingulate": "#ef76ab",
          "Parietal": "#70c9ee", "Temporal": "#76dfae"}


def counts(full, brain, support, bounds):
    total = int(full.sum())
    usable = int(np.count_nonzero(full & brain & support))
    return dict(full_label_voxels=total, in_brain_voxels=int(np.count_nonzero(full & brain)),
                in_slab_voxels=int(full[bounds].sum()), usable_voxels=usable,
                usable_percent=round(100 * usable / total, 3) if total else "")

def regional_metrics(full, brain, support, bounds, source_maps):
    result = counts(full, brain, support, bounds)
    usable = full & brain & support
    for name, arr in source_maps.items():
        result[f"median_{name}_ppm"] = float(np.median(arr[usable])) if usable.any() else ""
    return result


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def figure(path, mag, brain, groups):
    layout = [(2, 51, "Inferior axial"), (2, 77, "Middle axial"), (2, 102, "Superior axial"),
              (1, 93, "Posterior coronal"), (1, 146, "Anterior coronal"),
              (0, 78, "Parasagittal")]
    bounds = np.array(np.where(brain))
    crop = [slice(max(0, low - 6), min(n, high + 7)) for low, high, n in
            zip(bounds.min(1), bounds.max(1), brain.shape)]
    window = np.percentile(mag[brain], [3, 98.7])
    bg, fg = "#111921", "#f0f4f5"
    fig, axes = plt.subplots(2, 3, figsize=(11.6, 8.1), facecolor=bg)
    fig.subplots_adjust(left=.033, right=.967, top=.805, bottom=.090, hspace=.28, wspace=.14)
    fig.text(.043, .938, "Forty selected cortical parcels on the acquired GRE",
             size=19, weight="bold", color=fg)
    fig.text(.043, .888, "First magnitude echo (5.25 ms)   /   SynthSeg-robust parcellation   /   1 mm native grid",
             size=10.4, color="#c2d0d5")
    fig.legend(handles=[Patch(facecolor=c, label=k) for k,c in COLORS.items()], loc="upper left",
               bbox_to_anchor=(.037, .876), ncol=4, frameon=False, labelcolor=fg, fontsize=9.4)
    for ax, (axis, pos, heading) in zip(axes.ravel(), layout):
        sub = tuple(c for i,c in enumerate(crop) if i != axis)
        values = np.take(mag, pos, axis=axis)[sub].T
        ax.set_facecolor(bg)
        ax.imshow(values, origin="lower", cmap="gray", vmin=window[0], vmax=window[1],
                  interpolation="nearest")
        for group, mask in groups.items():
            layer = np.take(mask, pos, axis=axis)[sub].T
            if layer.any():
                color = to_rgba(COLORS[group])
                rgba = np.zeros((*layer.shape, 4))
                rgba[layer] = (*color[:3], .55)
                ax.imshow(rgba, origin="lower", interpolation="nearest")
                ax.contour(layer, levels=[.5], colors=[color], linewidths=.27)
        ax.axis("off")
        ax.set_title(f"{heading}   ·   {'xyz'[axis]} = {pos}", fontsize=10, color=fg, pad=4)
        directions = ("P", "A", "I", "S") if axis == 0 else (
            ("L", "R", "I", "S") if axis == 1 else ("L", "R", "P", "A"))
        for (x, y), txt in zip([(.035,.5),(.965,.5),(.5,.045),(.5,.955)], directions):
            ax.text(x, y, txt, transform=ax.transAxes, ha="center", va="center", fontsize=7.8,
                    color="white", weight="bold", bbox=dict(facecolor=bg, edgecolor="none", pad=.7, alpha=.80))
    fig.text(.043, .045, "Slice indices are zero-based. MRI adapted from Chan, Marques, Spincemaille & Wang "
             "(Zenodo 7795492, CC BY 4.0).", fontsize=8.6, color="#bccad2")
    fig.savefig(path, dpi=175, facecolor=bg)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("magnitude", "brain", "network", "parcellation", "lut", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--qc", type=Path)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    mag, brain, ref = read_gre(args.magnitude, args.brain)
    seg = nib.load(args.parcellation)
    if seg.shape != ref.shape or not np.allclose(seg.affine, ref.affine, rtol=0, atol=1e-4):
        raise ValueError("This native example requires exact agreement with the GRE grid.")
    labels = np.asanyarray(seg.dataobj)
    if not np.isfinite(labels).all() or not np.array_equal(labels, np.rint(labels)):
        raise ValueError("Expected discrete parcellation labels.")
    defs = regions(args.lut)
    source_maps, support, bounds = load_sources(args.network, ref)
    chosen = np.where(np.isin(labels, defs["Selected cortical composite"]), labels, 0).astype(np.int16)
    found = set(np.unique(chosen)) - {0}
    if found != set(defs["Selected cortical composite"]):
        raise ValueError("The example requires every selected parcel to be represented.")
    groups = {key: np.isin(chosen, defs[key]) for key in PARCELS}
    group_rows, parcel_rows = [], []
    for key, names in PARCELS.items():
        group_rows.append(dict(group=key, parcel_count=len(defs[key]),
                               **regional_metrics(groups[key], brain, support, bounds, source_maps)))
        for name in names:
            mean_x = []
            for side in ["lh", "rh"]:
                full_name = f"ctx-{side}-{name}"
                label = defs[full_name][0]
                mask = chosen == label
                mean_x.append(np.where(mask)[0].mean())
                parcel_rows.append(dict(group=key, lut_name=full_name, label_id=label,
                                        **counts(mask, brain, support, bounds)))
            if mean_x[0] >= mean_x[1]:
                raise ValueError(f"Unexpected hemisphere ordering for {name} on the native RAS grid.")
    total = regional_metrics(chosen > 0, brain, support, bounds, source_maps)
    assert all(sum(r[k] for r in group_rows) == total[k] for k in
               ("full_label_voxels", "in_brain_voxels", "in_slab_voxels", "usable_voxels"))
    group_rows.append(dict(group="Composite", parcel_count=40, **total))
    write_csv(out / "group-coverage.csv", group_rows)
    write_csv(out / "parcel-coverage.csv", parcel_rows)
    image = nib.Nifti1Image(chosen, ref.affine)
    image.header.set_xyzt_units("mm")
    nib.save(image, out / "selected-cortical-labels.nii.gz")
    inputs = {"source_magnitude": args.magnitude, "brain_mask": args.brain,
              "parcellation_input": args.parcellation, "network_mask": args.network / "mask.nii.gz",
              "freesurfer_lut": args.lut}
    for key in source_maps:
        inputs[key] = args.network / "prediction" / (key + ".nii.gz")
    provenance = dict(sha256={key: digest(path) for key, path in inputs.items()},
                      native_shape=list(ref.shape), native_orientation="RAS",
                      voxel_volume_mm3=float(abs(np.linalg.det(ref.affine[:3, :3]))),
                      slab_native_bounds_half_open=[[s.start, s.stop] for s in bounds])
    if args.qc:
        with args.qc.open() as f:
            record, = list(csv.DictReader(f))
        provenance["synthseg_estimated_qc"] = {k.strip():float(v) for k,v in record.items() if k.strip().lower() != "subject"}
    (out / "coverage-provenance.json").write_text(json.dumps(provenance, indent=2, allow_nan=False)+"\n")
    figure(out / "cortical-groups.png", mag, brain, groups)


if __name__ == "__main__":
    main()
