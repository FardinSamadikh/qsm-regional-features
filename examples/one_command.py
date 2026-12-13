"""Scientific worker launched by run_example.py inside its private environment."""
from contextlib import nullcontext
import json
import shutil
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import nibabel as nib
from nibabel.processing import resample_from_to
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NETWORK = ROOT / "walkthrough" / "scanner-network"
for folder in (ROOT, NETWORK, NETWORK / "regions", ROOT / "walkthrough" / "scanner"):
    sys.path.insert(0, str(folder))

from atlas_regions import regions
from automatic_regions import segment, REVISION, MODEL_ENVIRONMENT
from anatomical_regions import REGIONS, prepare, measure, load_sources
from consensus_download import MANIFEST, acquisition, checksum, good, lookup_table, verified_file, fetch
from regional import extract
from render import render as render_sources
from render_scanner import locate, read_slice, render as render_scanner
from run import predict
from run_example import options
from volume import binary_mask, volume, write_json


def image_file(path, array, reference, dtype):
    header = reference.header.copy()
    header.set_data_dtype(dtype)
    header.set_slope_inter(1, 0)
    header.set_xyzt_units("mm")
    nib.save(nib.Nifti1Image(array.astype(dtype), reference.affine, header), path)
    return path


def parcellation(anatomy, out, args):
    result = out / "regions" / "synthseg.nii.gz"
    segment(anatomy, result, args.cache, parcellate=True, threads=args.threads)
    ref = volume(anatomy)
    img = nib.load(result)
    if img.ndim != 3:
        raise ValueError("SynthSeg did not return a 3-D label map")
    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, rtol=0, atol=1e-5):
        img = resample_from_to(img, (ref.shape, ref.affine), order=0)
    data = np.asarray(img.dataobj)
    if not np.isfinite(data).all() or not np.array_equal(data, np.rint(data)) or np.min(data) < 0:
        raise ValueError("Parcellation contains invalid labels")
    if not np.any(data > 0):
        raise ValueError("SynthSeg labels do not overlap the anatomy in physical coordinates")
    # The untouched SynthSeg output remains beside the labels sampled on the analysis grid.
    return image_file(result.with_name("native-labels.nii.gz"), data, ref, np.int16)


def features(out, lut, atlas, brain, support, maps, reference):
    definition = regions(lut)
    for name, (pair, _) in REGIONS.items():
        for side, identifier in zip(("Left", "Right"), pair):
            definition[f"{side} {name}"] = [identifier]
    inputs = dict(atlas=atlas, brain=brain, qsm_support=support, separation_support=support, **maps)
    manifest = out / "regional-inputs.json"
    files = {key: path.relative_to(out).as_posix() if out in path.parents else str(path)
             for key, path in inputs.items()}
    write_json(manifest, dict(susceptibility_unit="ppm", dia_convention="magnitude", reference=reference,
                              files=files, regions=definition))
    extract(manifest, out / "features")


def acquired(args, out):
    paths_manager = (locate(args.source) if args.source else
                     nullcontext(acquisition(args.cache / "zenodo-7795492")))
    lut = lookup_table(args.cache / "lookup")
    with paths_manager as paths:
        for name, entry in MANIFEST.items():
            if not good(paths[name], entry["sha256"]):
                raise ValueError(f"The selected public input differs from the versioned release: {name}")
        print("Rendering acquired magnitude, wrapped phase and published reconstruction.", flush=True)
        render_scanner(*read_slice(paths), out / "scanner")
        early = out / "first-echo-brain.nii.gz"
        prepare(SimpleNamespace(magnitude=paths["magnitude"], brain=paths["brain"], output=early))
        print("Generating anatomical regions from the first GRE echo.", flush=True)
        atlas = parcellation(early, out, args)
        qc = out / "regions" / "synthseg.nii.gz.qc.csv"
        work = out / "network"
        replay = NETWORK / "predictions"
        route = None
        if args.models:
            receipt = json.loads((replay / "separation.json").read_text())
            url = ("https://raw.githubusercontent.com/QSMxT/QSM-CI/d43555925c8e957717e0cfdeaa81a5ac4dca4735/"
                   "algorithms/chisepnet/chisep_route.py")
            route = verified_file(args.cache / "route" / "chisep_route.py", receipt["route_sha256"],
                                  lambda: fetch(url, 2 << 20))
        print("Fitting R2*, checking field polarity and preparing the susceptibility maps.", flush=True)
        predict(paths, SimpleNamespace(work=work, threads=args.threads, models=args.models, route=route),
                precomputed=None if args.models else replay)
        render_sources(work, out / "sources")
        print("Measuring deep-gray and cortical regions in native MRI coordinates.", flush=True)
        measure(SimpleNamespace(magnitude=paths["magnitude"], brain=paths["brain"], network=work,
                                segmentation=atlas, output=out / "regions" / "deep-gray", qc=qc))
        subprocess.run([sys.executable, str(NETWORK / "regions/cortical/measure.py"),
                        "--magnitude", str(paths["magnitude"]), "--brain", str(paths["brain"]),
                        "--network", str(work), "--parcellation", str(atlas), "--lut", str(lut),
                        "--qc", str(qc), "--output", str(out / "regions/cortical")], check=True)
        ref = volume(early)
        source_maps, support, _ = load_sources(work, ref)
        native = work / "native"
        native.mkdir()
        maps = {key: image_file(native / f"{key}.nii.gz", array, ref, np.float32)
                for key, array in source_maps.items()}
        mask = image_file(native / "support.nii.gz", support, ref, np.uint8)
        # Archive / temporary-file inputs must stay accessible when the user reopens the manifest.
        for key in ("qsm", "brain"):
            shutil.copyfile(paths[key], native / f"{key}.nii.gz")
        maps["qsm"] = native / "qsm.nii.gz"
        features(out, lut, atlas, native / "brain.nii.gz", mask, maps,
                 "Consensus v0.2.1 FANSI brain-referenced bulk susceptibility.")
    return {"mode": "public-acquired", "doi": "10.5281/zenodo.7795492",
            "source_estimates": "new ONNX inference" if args.models else "verified earlier inference",
            "bulk_qsm": "published FANSI reconstruction", "regions": "SynthSeg-robust cortical parcellation"}


def own_scan(args, out):
    lut = lookup_table(args.cache / "lookup")
    ref = volume(args.anatomy)
    if not np.isfinite(ref.get_fdata(dtype=np.float32)).all():
        raise ValueError("The structural MRI contains nonfinite intensity values")
    maps = dict(qsm=args.qsm, para=args.para, dia_magnitude=args.dia)
    common = np.ones(ref.shape, dtype=bool)
    for path in maps.values():
        common &= np.isfinite(volume(path, reference=ref).get_fdata(dtype=np.float32))
    if args.support:
        support = binary_mask(args.support, ref)
        if not common[support].all():
            raise ValueError("A susceptibility map is nonfinite inside the declared support")
    else:
        support = common
    atlas = parcellation(args.anatomy, out, args)
    labels = volume(atlas, reference=ref).get_fdata(dtype=np.float32)
    brain = image_file(out / "regions/brain.nii.gz", (labels > 0) & (labels != 24), ref, np.uint8)
    mask = image_file(out / "regions/common-coverage.nii.gz", support, ref, np.uint8)
    features(out, lut, atlas, brain, mask, maps, args.reference)
    from matplotlib import pyplot as plt
    from matplotlib.patches import Patch
    from atlas_regions import PARCELS
    definitions = regions(lut)
    groups = [(name, definitions[name], color) for name, color in
              zip(PARCELS, ("#ffbd59", "#fa78a8", "#6ccbee", "#7be3a8"))]
    groups += [(name, ids, color) for name, (ids, color) in REGIONS.items()]
    selected = definitions["Selected cortical composite"]
    deep = [v for ids, _ in REGIONS.values() for v in ids]
    for name, ids in (("selected-cortical-labels", selected), ("deep-gray-labels", deep)):
        image_file(out / "regions" / f"{name}.nii.gz", np.where(np.isin(labels, ids), labels, 0), ref, np.int16)
    spacing = nib.affines.voxel_sizes(nib.as_closest_canonical(ref).affine)
    image = nib.as_closest_canonical(ref).get_fdata(dtype=np.float32)
    labels = np.asarray(nib.as_closest_canonical(nib.load(atlas)).dataobj)
    brain_voxels = np.array(np.where((labels > 0) & (labels != 24)))
    selected_voxels = np.array(np.where(np.isin(labels, selected)))
    # The regional CSV preserves missing labels on limited-coverage scans.
    anchor = np.array(np.where(labels == REGIONS["Putamen"][0][1]))
    if not anchor.size:
        anchor = selected_voxels if selected_voxels.size else brain_voxels
    position = np.rint(np.median(anchor, axis=1)).astype(int)
    pad = np.ceil(5 / spacing).astype(int)
    bounds = [slice(max(0, lo - margin), min(n, hi + margin + 1)) for lo, hi, margin, n in
              zip(brain_voxels.min(axis=1), brain_voxels.max(axis=1), pad, labels.shape)]
    limits = np.percentile(image[(labels > 0) & (labels != 24)], [1, 99])
    fig, axes = plt.subplots(1, 3, figsize=(12, 5))
    for axis, ax in enumerate(axes):
        area = tuple(slc for i, slc in enumerate(bounds) if i != axis)
        img, codes = (np.take(arr, position[axis], axis=axis)[area].T for arr in (image, labels))
        inplane = np.delete(spacing, axis)
        ax.imshow(img, cmap="gray", origin="lower", vmin=limits[0], vmax=limits[1], aspect=inplane[1]/inplane[0])
        for name, ids, color in groups:
            roi = np.isin(codes, ids)
            if roi.any() and not roi.all():
                ax.contour(roi, levels=[.5], colors=[color], linewidths=.7)
        ax.set_title(("Sagittal", "Coronal", "Axial")[axis])
        markers = ("P", "A") if axis == 0 else ("L", "R")
        for edge, marker in zip((.03, .97), markers):
            ax.text(edge, .96, marker, color="white", fontsize=9, ha="center", va="top",
                    transform=ax.transAxes, bbox=dict(facecolor="black", alpha=.5, pad=1, edgecolor="none"))
        ax.axis("off")
    fig.suptitle("Automatic regional boundaries on the supplied anatomy")
    fig.legend(handles=[Patch(color=color, label=name) for name, _, color in groups], ncol=4,
               loc="lower center", frameon=False)
    fig.tight_layout(rect=(0, .12, 1, .93))
    fig.savefig(out / "regions/regional-overlay.png", dpi=150)
    plt.close(fig)
    return {"mode": "own-scan", "source_estimates": "user-supplied co-registered maps",
            "anatomy_sha256": checksum(args.anatomy),
            "valid_support": "supplied binary coverage" if args.support else "finite coverage explicitly selected"}


if __name__ == "__main__":
    stage = Path(sys.argv.pop(1))
    args = options()
    info = (own_scan if args.anatomy else acquired)(args, stage)
    info.update(freesurfer_commit=REVISION, segmentation_environment=MODEL_ENVIRONMENT,
                outputs={p.relative_to(stage).as_posix(): checksum(p)
                         for p in sorted(stage.rglob("*")) if p.is_file()})
    write_json(stage / "result-files.json", info)
