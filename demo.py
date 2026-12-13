"""Generate artificial shapes with known susceptibility values and run regional extraction."""
import argparse
from pathlib import Path

import nibabel as nib
import numpy as np

from regional import extract
from volume import result_dir, write_json


def phantom(target):
    shape = (20, 18, 16)
    labels = np.zeros(shape, np.int16)
    labels[2:10, 3:13, 2:12] = 1
    labels[10:18, 3:13, 2:12] = 2
    brain = labels > 0
    qs = brain.copy()
    qs[2, :, :] = False
    ss = brain.copy()
    ss[17, :, :] = False
    para = np.choose(labels, [0., .08, .025])
    dia = np.choose(labels, [0., .02, .05])
    # Give conventional QSM a distinct reference to illustrate its independence.
    arrays = dict(atlas=labels, brain=brain, qsm_support=qs, separation_support=ss,
                  qsm=(para-dia-.01)*brain, para=para, dia_magnitude=dia, net=para-dia)
    with result_dir(target) as out:
        files = {}
        for name, values in arrays.items():
            file = name + ".nii.gz"
            header = nib.Nifti1Header()
            header.set_xyzt_units("mm")
            header.set_data_dtype(np.float32 if values.dtype.kind == "f" else np.int16)
            nib.save(nib.Nifti1Image(values.astype(header.get_data_dtype()), np.diag([1., 1.2, 1.5, 1.]), header), out/file)
            files[name] = file
        cfg = dict(files=files, susceptibility_unit="ppm", dia_convention="magnitude",
                   reference="Synthetic conventional map has a -0.01 ppm offset within the phantom",
                   regions={"A": [1], "B": [2], "A and B": [1, 2], "Absent example": [3]})
        write_json(out / "bundle.json", cfg)
        extract(out / "bundle.json", out / "features")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    phantom(parser.parse_args().output)
