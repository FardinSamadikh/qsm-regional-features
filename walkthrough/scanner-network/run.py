"""Run χ-sepnet on one 64-slice slab from the public Siemens consensus scan."""
import argparse
import hashlib
from importlib.metadata import version
import json
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import binary_erosion

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "walkthrough" / "scanner"))
from render_scanner import locate

# Input field-of-view indexed in the original RAS+ acquisition, zero-based, upper bounds excluded.
INPLANE = (slice(0,176), slice(24,216))
SLAB_Z = slice(36, 100)
DISPLAY_Z = 68


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda: f.read(1024*1024), b""):
            h.update(part)
    return h.hexdigest()


def read_inputs(paths):
    header = loadmat(paths["header"], squeeze_me=True)
    te = np.asarray(header["TE"], dtype=float)
    cf = float(header["CF"])
    b0 = np.asarray(header["B0_dir"], dtype=float)
    if not (np.allclose(te, [0.00525,.01108,.01691,.02274,.02857], rtol=0, atol=1e-8)
            and cf == 123_261_000 and np.allclose(b0, [0,0,1]) and float(header["B0"]) == 3):
        raise ValueError("Header does not match the released Siemens monopolar protocol")
    ref = nib.load(paths["local"])
    if ref.shape != (176,256,144) or not np.allclose(ref.affine[:3,:3], np.eye(3), atol=1e-5):
        raise ValueError("Expected the 1 mm native RAS+ grid associated with this header")
    maps = {}
    for key in ("local","qsm","brain","support","magnitude"):
        img = nib.load(paths[key])
        if img.shape[:3] != ref.shape or not np.allclose(img.affine, ref.affine, atol=1e-4, rtol=0):
            raise ValueError(f"Geometry mismatch in {key}")
        maps[key] = img.get_fdata(dtype=np.float32)
    if maps["magnitude"].shape[3:] != (len(te),):
        raise ValueError("Five echoes expected on last axis")
    for k in ("brain","support"):
        if not np.isin(maps[k], [0,1]).all():
            raise ValueError(f"Nonbinary {k} mask")
        maps[k] = maps[k].astype(bool)
    if (maps["support"] & ~maps["brain"]).any():
        raise ValueError("Inversion mask extends outside the brain mask")
    mag = maps.pop("magnitude")
    valid_mag = np.isfinite(mag).all(axis=3) & (mag > 0).all(axis=3)
    logmag = np.log(np.where(np.isfinite(mag) & (mag>0), mag, 1))
    centered = te - te.mean()
    # Rotated arrays and echo phases never enter this magnitude fit.
    rate = np.zeros(ref.shape, dtype=np.float64)
    for echo, weight in enumerate(-centered / (centered@centered)):
        rate += weight * logmag[..., echo]
    maps["r2star"] = rate.astype(np.float32)
    maps["valid"] = (maps["brain"] & maps["support"] & valid_mag
                     & np.isfinite(maps["local"]) & np.isfinite(rate) & (rate >= 0))
    return ref, maps, cf, te


def polarity_qc(maps, cf):
    # Use the published bulk inversion only for a sign consistency check. Mask-edge effects and
    # referencing prevent this auxiliary calculation from being a reconstruction-accuracy test.
    shape = maps["qsm"].shape
    kx,ky,kz = np.meshgrid(*(np.fft.fftfreq(n) for n in shape), indexing="ij", sparse=True)
    norm = kx**2 + ky**2 + kz**2
    kernel = 1/3 - kz**2 / np.where(norm>0, norm, 1)
    kernel[0,0,0] = 0
    chi = np.where(maps["support"], maps["qsm"], 0)
    prediction = np.fft.ifftn(np.fft.fftn(chi) * kernel).real * (cf*1e-6)
    interior = binary_erosion(maps["valid"], iterations=4)
    corr = float(np.corrcoef(prediction[interior], maps["local"][interior])[0,1])
    if not corr > 0.5:
        raise ValueError(f"Published field/FANSI dipole polarity check failed: {corr:.3f}")
    return {"eroded_voxels": int(interior.sum()), "pearson_r": corr, "erosion_iterations": 4}


def save_native(data, affine, target):
    im = nib.Nifti1Image(data, affine)
    im.header.set_xyzt_units("mm")
    nib.save(im, target)


def predict(paths, args, precomputed=None):
    ref, maps, cf, te = read_inputs(paths)
    crop = INPLANE + (slice(None),)
    if maps["valid"].sum() != maps["valid"][crop].sum():
        raise ValueError("In-plane crop excludes valid tissue")
    report = {"dataset_doi": "10.5281/zenodo.7795492", "B0_dir_voxel": [0,0,1],
              "center_frequency_Hz": cf, "TE_ms": (1000*te).tolist(), "slice_native_z": DISPLAY_Z,
              "input_hashes": {k: sha256(paths[k]) for k in ("header","local","qsm","brain","support","magnitude")},
              "published_inversion_mask_voxels": int(maps["support"].sum()),
              "valid_input_voxels_before_slab_selection": int(maps["valid"].sum()),
              "published_slice_mask_voxels": int(maps["support"][:,:,DISPLAY_Z].sum()),
              "eligible_slice_voxels": int(maps["valid"][:,:,DISPLAY_Z].sum()),
              "software": {"python": platform.python_version(),
                           **{name: version(name) for name in ("numpy","nibabel","scipy","matplotlib")}},
              "field_sign_check": polarity_qc(maps, cf)}
    args.work.mkdir(parents=True, exist_ok=True)
    bounds = INPLANE + (SLAB_Z,)
    affine = ref.slicer[bounds].affine
    mask = maps["valid"][bounds]
    local = np.where(mask, maps["local"][bounds] / (cf*1e-6), 0).astype(np.float32)
    relax = np.where(mask, maps["r2star"][bounds], 0).astype(np.float32)
    save_native(local, affine, args.work/"localfield_ppm.nii.gz")
    save_native(relax, affine, args.work/"R2star.nii.gz")
    save_native(mask.astype(np.uint8), affine, args.work/"mask.nii.gz")
    output = args.work / "prediction"
    if precomputed is None:
        subprocess.run([sys.executable, str(ROOT/"external.py"), "separate",
                        "--localfield", str(args.work/"localfield_ppm.nii.gz"),
                        "--r2star", str(args.work/"R2star.nii.gz"), "--mask", str(args.work/"mask.nii.gz"),
                        "--center-hz", str(cf), "--b0-dir-voxel", "0","0","1",
                        "--route", str(args.route), "--models",str(args.models),
                        "--threads", str(args.threads), "--output", str(output)], check=True)
        report["software"].update({name: version(name) for name in ("onnx", "onnxruntime")})
        report["source_map_origin"] = "New inference on the prepared field and R2star."
    else:
        expected = json.loads((precomputed / "sha256.json").read_text())
        # Compression metadata can vary between platforms. Compare the inference support by voxel.
        support_digest = hashlib.sha256(mask.astype(np.uint8).tobytes(order="C")).hexdigest()
        if expected["support_uint8_c_order"] != support_digest:
            raise ValueError("The recomputed valid support differs from the mask used to produce the supplied maps")
        output.mkdir()
        for name in ("qsmnetme.nii.gz", "para.nii.gz", "dia_magnitude.nii.gz", "net.nii.gz", "separation.json"):
            if sha256(precomputed / name) != expected[name]:
                raise ValueError(f"Invalid bundled source-estimate asset: {name}")
            shutil.copyfile(precomputed / name, output / name)
        report["source_map_origin"] = "Verified output of the documented earlier inference on this same acquisition."
    report["current_prepared_input_hashes"] = {k: sha256(args.work / name) for k, name in
                                               (("mask", "mask.nii.gz"), ("localfield", "localfield_ppm.nii.gz"),
                                                ("r2star", "R2star.nii.gz"))}
    receipt = json.loads((output/"separation.json").read_text())
    report["prepared_file_hashes_match_inference"] = report["current_prepared_input_hashes"] == receipt["input_hashes"]
    report["inference"] = {"native_bounds_half_open": [[s.start,s.stop] for s in bounds],
                             "inference_mask_voxels": int(mask.sum()),
                             "route_sha256": receipt["route_sha256"],"model_hashes":receipt["model_hashes"],
                             "staged_input_hashes":receipt["input_hashes"]}
    (args.work/"run.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="The v0.2.1 ZIP, extracted directory or scanner supplement’s eight flat files")
    p.add_argument("work", type=Path, help="Fresh local directory for input and predicted NIfTIs")
    p.add_argument("--route", type=Path, required=True)
    p.add_argument("--models", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    args = p.parse_args()
    with locate(args.source) as paths:
        predict(paths, args)
