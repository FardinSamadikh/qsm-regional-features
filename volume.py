"""Spatial and numeric checks shared by the QSM examples."""
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
import json
import os
import tempfile

import nibabel as nib
import numpy as np


def volume(path, dimensions=3, reference=None):
    img = nib.load(path)
    if img.ndim != dimensions:
        raise ValueError(f"Expected {dimensions} dimensions for {Path(path).name}")
    if img.header.get_xyzt_units()[0] != "mm":
        raise ValueError(f"Declare spatial units in millimeters for {Path(path).name}")
    affine = img.affine
    if not np.isfinite(affine).all() or abs(np.linalg.det(affine[:3, :3])) < 1e-8:
        raise ValueError("Invalid voxel-to-world affine")
    if reference is not None and (
        img.shape[:3] != reference.shape[:3]
        or not np.allclose(affine, reference.affine, rtol=0, atol=1e-5)
    ):
        raise ValueError(f"Spatial grid mismatch for {Path(path).name}")
    return img


def binary_mask(path, reference):
    data = volume(path, reference=reference).get_fdata(dtype=np.float32)
    if not np.isin(data, [0, 1]).all() or not data.any():
        raise ValueError(f"Expected a nonempty binary mask for {Path(path).name}")
    return data.astype(bool)


def digest(path):
    h = sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def save_map(path, data, reference):
    header = reference.header.copy()
    header.set_data_dtype(np.float32)
    header.set_slope_inter(1, 0)
    nib.save(nib.Nifti1Image(data.astype(np.float32), reference.affine, header), path)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


@contextmanager
def result_dir(target):
    """Publish the output directory after all checks pass."""
    target = Path(target).resolve()
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        raise FileExistsError(f"Choose a new output directory: {target.name}")
    with tempfile.TemporaryDirectory(dir=target.parent) as stage:
        work = Path(stage) / "result"
        work.mkdir()
        yield work
        if target.exists():
            raise FileExistsError(target)
        os.rename(work, target)
