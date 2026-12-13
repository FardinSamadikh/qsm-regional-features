"""Local adapters for an installed QSMbox preset and the QSM-CI chi-sepnet route."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import nibabel as nib
import numpy as np

from volume import binary_mask, digest, result_dir, save_map, volume, write_json


def unit_vector(x):
    v = np.asarray(x, dtype=float)
    if v.shape != (3,) or not np.isclose(np.linalg.norm(v), 1, atol=1e-4):
        raise ValueError("Expected a unit B0 direction with three finite components")
    return v


def orthogonal_axes(affine):
    axes = affine[:3, :3].copy()
    spacing = np.linalg.norm(axes, axis=0)
    axes /= spacing
    if not np.allclose(axes.T @ axes, np.eye(3), atol=1e-4, rtol=0):
        raise ValueError("The solver expects an orthogonal acquisition grid")
    return axes, spacing


def check_readout(cfg, echo_count):
    if cfg["readout"] == "monopolar":
        return
    if cfg["readout"] != "bipolar":
        raise ValueError("Select monopolar or bipolar from acquisition records")
    groups = np.asarray(cfg["echo_polarity"], dtype=float)
    if (groups.shape != (echo_count,) or not np.isin(groups, [-1, 1]).all()
            or not np.all(groups[1:] == -groups[:-1]) or echo_count < 4):
        raise ValueError("Stock bipolar preset requires alternating polarities and at least two echoes per group")


def reconstruct(args):
    src = Path(args.manifest).resolve()
    cfg = json.loads(src.read_text())
    magnitude, phase = (src.parent / cfg[name] for name in ("magnitude", "phase"))
    mag = volume(magnitude, 4)
    ph = volume(phase, 4, mag)
    te = np.asarray(cfg["echo_times_s"], dtype=float)
    if (ph.shape != mag.shape or te.shape != (mag.shape[3],)
            or te.size < 3 or not np.isfinite(te).all() or not (np.diff(te) > 0).all() or te[0] <= 0):
        raise ValueError("Provide matching 4D volumes and increasing echo times in seconds")
    if cfg["phase_encoding"] != "Siemens signed 4096" or cfg["field_strength_T"] != 3:
        raise ValueError("This adapter supports the 3 T signed Siemens phase protocol")
    check_readout(cfg, te.size)
    vector = unit_vector(cfg["b0_dir_voxel"])
    _, spacing = orthogonal_axes(mag.affine)
    preset = Path(args.preset).resolve()
    if preset.name != "ptbs_cme_002_def_msdi2.m":
        raise ValueError("Pass the configured cme_002_def_msdi2 MATLAB preset")
    match = re.findall(r"^\s*ptb\.readout\s*=\s*'(monopolar|bipolar)'", preset.read_text(), re.M)
    if match != [cfg["readout"]]:
        raise ValueError("The configured preset readout must match the acquisition")
    for e in range(te.size):
        m = np.asanyarray(mag.dataobj[..., e])
        p = np.asanyarray(ph.dataobj[..., e])
        if not np.isfinite(m).all() or np.min(m) < 0 or np.max(m) <= 0:
            raise ValueError("Invalid GRE magnitude")
        if not np.isfinite(p).all() or np.min(p) < -4096 or np.max(p) > 4096:
            raise ValueError("Phase outside the declared Siemens range")
    with result_dir(args.output) as out:
        nib.save(mag, out / "magn_orig.nii")
        nib.save(ph, out / "phase_orig.nii")
        for k, values in {"B0": [3.0], "B0_dir": vector, "TE": te, "res": spacing, "scaling_factor": [4096]}.items():
            np.savetxt(out / f"ptb_{k}.txt", np.array(values).reshape(1, -1))
        receipt = dict(preset=preset.name, preset_sha256=digest(preset),
                       magnitude_sha256=digest(magnitude), phase_sha256=digest(phase),
                       readout=cfg["readout"], echo_times_s=te.tolist(), phase_encoding=cfg["phase_encoding"])
        if not args.prepare_only:
            root = Path(args.qsmbox).resolve()
            if not (root / "master/ptbm_001.m").is_file():
                raise ValueError("QSMbox root must contain master/ptbm_001.m")
            env = dict(os.environ, QSM_TOOLBOX_DIR=str(root), QSM_PRESET_DIR=str(preset.parent))
            expression = ("addpath(getenv('QSM_TOOLBOX_DIR')); "
                          "addpath(fullfile(getenv('QSM_TOOLBOX_DIR'),'master')); "
                          "addpath(getenv('QSM_PRESET_DIR'),'-begin'); "
                          "ptbs_cme_002_def_msdi2('run');")
            subprocess.run([args.matlab, "-batch", expression], env=env, cwd=out, check=True)
            hits = list(out.glob("cme_002_def_msdi2_*/qsm_INTEGRAL_2_MSDI_l*.nii"))
            if len(hits) != 1:
                raise ValueError("QSMbox returned no unique final MSDI map")
            if not np.isfinite(volume(hits[0]).get_fdata(dtype=np.float32)).all():
                raise ValueError("QSMbox returned a nonfinite map")
            shutil.copyfile(hits[0], out / "qsm_msdi_ppm.nii")
            receipt["output_sha256"] = digest(hits[0])
        receipt["stage"] = "inputs prepared" if args.prepare_only else "MSDI returned"
        write_json(out / "reconstruction.json", receipt)


def separate(args):
    loc = volume(args.localfield)
    r2 = volume(args.r2star, reference=loc)
    support = binary_mask(args.mask, loc)
    lf = loc.get_fdata(dtype=np.float32)
    relax = r2.get_fdata(dtype=np.float32)
    if not np.isfinite(lf[support]).all() or not np.isfinite(relax[support]).all():
        raise ValueError("Nonfinite data inside the V-SHARP support mask")
    cf = args.center_hz
    if not np.isfinite(cf) or not 120e6 <= cf <= 135e6:
        raise ValueError("Use the recorded proton center frequency in Hz for the 3 T acquisition")
    # Reorder voxel axes to RAS before the model handles the remaining obliquity.
    native_axes, _ = orthogonal_axes(loc.affine)
    b0_world = native_axes @ unit_vector(args.b0_dir_voxel)
    canonical = nib.as_closest_canonical(loc)
    canon_axes, spacing = orthogonal_axes(canonical.affine)
    b0 = canon_axes.T @ b0_world
    ori = nib.orientations
    n, c = ori.io_orientation(loc.affine), ori.io_orientation(canonical.affine)
    forward = ori.ornt_transform(n, c)
    backward = ori.ornt_transform(c, n)

    route_path, models = Path(args.route).resolve(), Path(args.models).resolve()
    spec = importlib.util.spec_from_file_location("external_chisep_route", route_path)
    if not spec or not spec.loader:
        raise ValueError("Could not load chisep_route.py")
    route = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(route)
    net = route.toolbox_nets(model_dir=str(models), threads=args.threads)
    norm = route.load_norm(str(models / route.NORM_FILE))
    field = ori.apply_orientation(np.where(support, lf, 0), forward) * (cf * 1e-6)
    rates = ori.apply_orientation(np.where(support, relax, 0), forward)
    mask = ori.apply_orientation(support, forward)
    with result_dir(args.output) as out:
        para, dia, total, qsm, _ = route.route(field, rates, mask, 114., b0, cf, spacing, False, net, norm)
        outputs = {"para": para, "dia_magnitude": dia, "net": total, "qsmnetme": qsm}
        if any(v.shape != mask.shape or not np.isfinite(v).all() for v in outputs.values()):
            raise ValueError("Invalid separation output")
        if np.any(para < 0) or np.any(dia < 0) or not np.allclose(total, para-dia, rtol=0, atol=2e-6):
            raise ValueError("Separation output violates the documented source sign convention")
        for name, value in outputs.items():
            save_map(out / (name + ".nii.gz"), ori.apply_orientation(value, backward), loc)
        write_json(out / "separation.json", dict(method="chi-sepnet-R2star", Dr_Hz_per_ppm=114,
                   measured_input="R2star (per second)", R2prime="estimated by R2PRIMEnet",
                   center_frequency_hz=cf, b0_dir_native=list(args.b0_dir_voxel), susceptibility_unit="ppm",
                   dia_storage="nonnegative magnitude", route_sha256=digest(route_path),
                   model_hashes={f: digest(models / f) for f in [*route.FILES.values(), route.NORM_FILE]},
                   input_hashes={k: digest(getattr(args, k)) for k in ("localfield", "r2star", "mask")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    q = commands.add_parser("qsmbox", help="Prepare or run a coil-combined multi-echo MSDI preset")
    q.add_argument("manifest")
    q.add_argument("output")
    q.add_argument("--qsmbox", help="Installed QSMbox root; required when running MATLAB")
    q.add_argument("--preset", required=True)
    q.add_argument("--matlab", default="matlab")
    q.add_argument("--prepare-only", action="store_true")
    s = commands.add_parser("separate", help="Run the QSM-CI chi-sepnet-R2star route")
    for name in ("localfield", "r2star", "mask", "route", "models", "output"):
        s.add_argument("--" + name, required=True)
    s.add_argument("--center-hz", type=float, required=True)
    s.add_argument("--b0-dir-voxel", nargs=3, type=float, required=True)
    s.add_argument("--threads", type=int, default=1)
    options = parser.parse_args()
    if options.command == "qsmbox":
        if not options.prepare_only and not options.qsmbox:
            parser.error("--qsmbox is required to run the preset")
        reconstruct(options)
    else:
        if options.threads < 1:
            parser.error("--threads must be positive")
        separate(options)
