"""Reproduce the five tutorial figures, measured regional table, and phantom error metrics."""
import argparse
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np

from figures import coverage_figure, echo_figure, fit_figure, inversion_figure, separation_figure
from phantom import CENTER_HZ, DR, ECHO_S, LAMBDA, R2, REGIONS, save_echo_series, save_volumes, simulate_and_fit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from regional import extract


def regional_results(maps, volumes, output):
    save_volumes(maps, volumes)
    files = {"atlas": "atlas", "brain": "support", "qsm_support": "qsm_support",
             "separation_support": "separation_support", "qsm": "qsm_ppm", "para": "para_fit_ppm",
             "dia_magnitude": "dia_fit_ppm"}
    manifest = {"files": {k: f"{v}.nii.gz" for k,v in files.items()},
                "susceptibility_unit": "ppm", "dia_convention": "magnitude", "regions": REGIONS,
                "reference": "Mean Tikhonov estimate in neutral bath at x < -36, y < -26, |z| < 12 mm."}
    bundle = volumes / "bundle.json"
    bundle.write_text(json.dumps(manifest, indent=2) + "\n")
    with tempfile.TemporaryDirectory() as temp:
        features = Path(temp) / "features"
        rows = extract(bundle, features)
        for name in ("regional.csv", "qc.json"):
            shutil.copyfile(features / name, output / name)
    return rows


def measure(m, rows):
    tissue = m["tissue"]

    def rmse(estimate, assigned, scale=1):
        return float(np.sqrt(np.mean(((m[estimate][tissue] - m[assigned][tissue]) * scale)**2)))

    means = {}
    for region, labels in REGIONS.items():
        full = np.isin(m["atlas"], labels)
        shared = full & m["common"]
        means[region] = {}
        for key in ("para", "dia", "net", "para_fit", "dia_fit", "qsm"):
            means[region][key] = {"full_ppb": float(m[key][full].mean()*1000),
                                  "shared_ppb": float(m[key][shared].mean()*1000)}
    # Regression checks use model invariants and generous tolerances for numerical fits.
    if not np.allclose(m["para_fit"][tissue]-m["dia_fit"][tissue],
                       np.clip(m["qsm"][tissue], -(m["para_fit"]+m["dia_fit"])[tissue],
                               (m["para_fit"]+m["dia_fit"])[tissue])):
        raise RuntimeError("Component sign convention mismatch")
    for row in rows:
        if row["map"] == "qsm":
            expected = means[row["region"]]["qsm"]["shared_ppb"]
            if abs(1000*row["mean_ppm"] - expected) > .001:
                raise RuntimeError("CSV and independent common-mask mean differ")
    stats = {"field_strength_T": 3, "center_hz": CENTER_HZ, "echo_times_ms": (ECHO_S*1000).tolist(),
             "R2_baseline_per_s": R2, "relaxometric_coefficient_per_s_per_ppm": DR,
             "tikhonov_lambda": LAMBDA, "tissue_voxels": int(tissue.sum()),
             "shared_voxels": int(m["common"].sum()),
             "tissue_rmse": {
                 "total_frequency_Hz": rmse("total_fit","total_hz"),
                 "local_frequency_Hz": rmse("local_fit","localfield",CENTER_HZ*1e-6),
                 "R2star_per_s": rmse("rate_fit","r2star"), "qsm_ppb": rmse("qsm","net",1000),
                 "paramagnetic_ppb": rmse("para_fit","para",1000), "dia_magnitude_ppb": rmse("dia_fit","dia",1000)},
             "insert_B_center": {"total_hz": float(m["total_fit"][65,56,40]),
                                 "R2star_per_s": float(m["rate_fit"][65,56,40])},
             "regional_means": means}
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument("--save-volumes", action="store_true",
                        help="Keep NIfTIs and the regional-extraction manifest in OUTPUT/volumes.")
    args = parser.parse_args()
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    maps = simulate_and_fit()
    with tempfile.TemporaryDirectory() as temp:
        volumes = output / "volumes" if args.save_volumes else Path(temp) / "volumes"
        rows = regional_results(maps, volumes, output)
        if args.save_volumes:
            save_echo_series(maps, volumes)
    stats = measure(maps, rows)
    (output/"metrics.json").write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n")
    echo_figure(maps, output)
    fit_figure(maps, output)
    inversion_figure(maps, output)
    separation_figure(maps, output)
    coverage_figure(maps, rows, output)


if __name__ == "__main__":
    main()
