"""Prepare geometry-checked, echo-specific inputs for the optional DECOMPOSE-QSM fit."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import savemat

from volume import binary_mask, digest, result_dir, volume, write_json


def prepare(magnitude, qsm, support, metadata, destination):
    mag = volume(magnitude, 4)
    susc = volume(qsm, 4, mag)
    mask = binary_mask(support, mag)
    settings = json.loads(Path(metadata).read_text())
    times = np.asarray(settings["echo_times_s"], dtype=float)
    b0 = float(settings["field_strength_T"])
    if (mag.shape != susc.shape or times.shape != (mag.shape[-1],) or times.size < 3
            or not np.isfinite(times).all() or not np.all(np.diff(times) > 0)
            or not 0 < times[0] < times[-1] < 1 or not np.isfinite(b0) or b0 <= 0):
        raise ValueError("Expected matched 4D echo series, increasing echo times in seconds and positive B0")
    if settings["qsm_unit"] != "ppm" or not settings["qsm_reference"].strip():
        raise ValueError("Per-echo susceptibility must have a declared reference and units of ppm")
    m = mag.get_fdata(dtype=np.float32)
    q = susc.get_fdata(dtype=np.float32)
    if not np.isfinite(m[mask]).all() or (m[mask] <= 0).any() or not np.isfinite(q[mask]).all():
        raise ValueError("Nonfinite echo data or nonpositive magnitude inside support")
    for a in (m, q):
        a[~mask] = 0
        for i in range(times.size):
            for j in range(i):
                if np.array_equal(a[..., i], a[..., j]):
                    raise ValueError("Repeated echo volumes. Supply genuine echo-specific inputs")
    with result_dir(destination) as out:
        savemat(out/"inputs.mat", dict(magnitude=m, qsm_ppm=q, support=mask.astype(np.uint8),
                B0_T=b0, TE_seconds=times, affine=mag.affine), oned_as="row")
        write_json(out/"inputs.json", dict(echo_times_s=times.tolist(), field_strength_T=b0,
                   qsm_reference=settings["qsm_reference"], qsm_unit="ppm", mask_voxels=int(mask.sum()),
                   sha256={k:digest(p) for k,p in dict(magnitude=magnitude, qsm=qsm,
                                                       support=support, metadata=metadata).items()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("magnitude", "qsm", "support", "metadata", "destination"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    prepare(**vars(args))
