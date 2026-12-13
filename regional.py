"""Extract matched-support regional susceptibilities from co-registered NIfTI maps."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from volume import binary_mask, digest, result_dir, volume, write_json


def extract(bundle, output):
    bundle = Path(bundle)
    cfg = json.loads(bundle.read_text())
    if cfg["susceptibility_unit"] != "ppm" or cfg["dia_convention"] != "magnitude":
        raise ValueError("Input maps must be in ppm and diamagnetic values must be magnitudes")
    if not isinstance(cfg["reference"], str) or not cfg["reference"].strip():
        raise ValueError("Describe the conventional QSM susceptibility reference")
    files = {name: bundle.parent / val for name, val in cfg["files"].items()}
    ref = volume(files["atlas"])
    atlas = np.asanyarray(ref.dataobj)
    if not np.isfinite(atlas).all() or (atlas < 0).any() or (atlas != np.floor(atlas)).any():
        raise ValueError("Atlas must contain nonnegative integer labels")
    mask = binary_mask(files["brain"], ref)
    common = mask & binary_mask(files["qsm_support"], ref) & binary_mask(files["separation_support"], ref)
    if not common.any():
        raise ValueError("The brain and both support masks have no shared voxels")
    maps = {key: volume(files[key], reference=ref).get_fdata(dtype=np.float32)
            for key in ("qsm", "para", "dia_magnitude")}
    if any(not np.isfinite(values[common]).all() for values in maps.values()):
        raise ValueError("Nonfinite susceptibility within shared support")
    if np.any(maps["para"][common] < 0) or np.any(maps["dia_magnitude"][common] < 0):
        raise ValueError("Source map has negative values within shared support; check its convention")
    maps["dia_signed"] = -maps["dia_magnitude"]
    maps["net"] = maps["para"] - maps["dia_magnitude"]
    if "net" in files:
        observed = volume(files["net"], reference=ref).get_fdata(dtype=np.float32)
        if not np.allclose(observed[common], maps["net"][common], atol=2e-6, rtol=0):
            raise ValueError("Supplied net map disagrees with para minus dia magnitude")

    if not isinstance(cfg["regions"], dict) or not cfg["regions"]:
        raise ValueError("At least one named atlas region is required")
    present = set(np.unique(atlas))
    rows = []
    voxel_volume = float(abs(np.linalg.det(ref.affine[:3, :3])))
    for region, ids in cfg["regions"].items():
        if not isinstance(ids, list) or not ids or any(type(i) is not int or i < 1 for i in ids) or len(set(ids)) != len(ids):
            raise ValueError(f"Expected distinct positive atlas labels for {region}")
        roi = np.isin(atlas, ids)
        n = int(roi.sum())
        shared = roi & common
        matched = int(shared.sum())
        coverage = matched / n if n else 0.0
        missing = sorted(set(ids) - present)
        for name, values in maps.items():
            val = values[shared]
            valid = matched > 0 and not missing
            rows.append(dict(region=region, map=name, atlas_voxels=n, matched_voxels=matched,
                             atlas_volume_mm3=n * voxel_volume, coverage=coverage,
                             missing_label_ids=",".join(map(str, missing)),
                             passes_90pct_and_100_voxels=bool(valid and coverage >= 0.90 and matched >= 100),
                             mean_ppm=float(np.mean(val, dtype=np.float64)) if valid else None,
                             median_ppm=float(np.median(val)) if valid else None,
                             sd_ppm=float(np.std(val, dtype=np.float64)) if valid else None))
    with result_dir(output) as out:
        with (out / "regional.csv").open("w", newline="") as handle:
            table = csv.DictWriter(handle, fieldnames=rows[0])
            table.writeheader()
            table.writerows(rows)
        write_json(out / "qc.json", dict(brain_voxels=int(mask.sum()), shared_voxels=int(common.sum()),
                   voxel_volume_mm3=voxel_volume, conventional_qsm_reference=cfg["reference"],
                   dia_input="magnitude", net_equation="para - dia_magnitude", units="ppm",
                   spatial_qc="Same voxel grid checked. Anatomical alignment requires visual review.",
                   input_sha256={k: digest(v) for k, v in files.items()}, manifest_sha256=digest(bundle)))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.manifest, args.output)
