"""Run the acquired QSM example or measure susceptibility maps for your own scan."""
import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

from automatic_regions import locked

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "examples"))
from consensus_download import checksum, good


def options():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, help="Result directory (default: run/example or run/my-scan)")
    p.add_argument("--cache", type=Path, default=ROOT / ".example-cache", help="Private data, software and model cache")
    p.add_argument("--source", type=Path, help="Use the official downloaded ZIP or extracted files instead of Zenodo")
    p.add_argument("--models", type=Path, help="Recompute public example source predictions with the authors' model files")
    p.add_argument("--threads", type=int, default=2, help="Number of CPU inference threads")
    own = p.add_argument_group("own scan (all same native grid, 3-D, mm; susceptibility in ppm)")
    own.add_argument("--anatomy", type=Path, help="Structural T1w or GRE magnitude NIfTI")
    for key, help_text in [("qsm", "Bulk susceptibility NIfTI"), ("para", "Nonnegative paramagnetic map"),
                           ("dia", "Nonnegative diamagnetic magnitude map")]:
        own.add_argument("--" + key, type=Path, help=help_text)
    own.add_argument("--reference", help="How bulk QSM was referenced")
    mask = own.add_mutually_exclusive_group()
    mask.add_argument("--support", type=Path, help="Common valid susceptibility coverage (binary NIfTI)")
    mask.add_argument("--assume-finite-support", action="store_true",
                      help="Treat every finite map voxel inside segmented anatomy as measured, including zeros")
    a = p.parse_args()
    if a.threads < 1:
        p.error("--threads must be positive")
    if any((a.anatomy, a.qsm, a.para, a.dia, a.reference, a.support, a.assume_finite_support)):
        if not all((a.anatomy, a.qsm, a.para, a.dia, a.reference, a.support or a.assume_finite_support)):
            p.error("Own scans require --anatomy, --qsm, --para, --dia, --reference and a coverage option")
        if a.source or a.models:
            p.error("--source and --models apply only to the public example")
    for k in ("anatomy", "qsm", "para", "dia", "support", "source", "models", "cache", "output"):
        v = getattr(a, k)
        if v is not None:
            setattr(a, k, v.expanduser().resolve())
            if k not in ("cache", "output") and not getattr(a, k).exists():
                p.error(f"Input does not exist: {v}")
    if a.models:
        receipt = ROOT / "walkthrough/scanner-network/predictions/separation.json"
        for name, expected in json.loads(receipt.read_text())["model_hashes"].items():
            if not good(a.models / name, expected):
                p.error(f"Missing or different χ-sepnet model or normalization file: {name}")
    if a.output is None:
        a.output = ROOT / "run" / ("my-scan" if a.anatomy else "example")
    for source in (a.source, a.models, a.anatomy, a.qsm, a.para, a.dia, a.support):
        if source and (a.output == source or a.output in source.parents):
            p.error("Choose an output directory that does not contain your input files")
    if a.cache == a.output or a.output in a.cache.parents or a.cache in a.output.parents:
        p.error("Choose independent output and cache directories")
    return a


def runtime(a):
    if sys.version_info < (3, 9):
        raise ValueError("Python 3.9 or newer is required")
    key = f"{sys.implementation.cache_tag}-{platform.system()}-{platform.machine()}"
    path = a.cache / "software" / (key + ("-onnx" if a.models else ""))
    python = path / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    requirements = ROOT / "walkthrough" / "requirements.txt"
    stamp = "." + checksum(requirements)[:12] + checksum(ROOT / "requirements.txt")[:12]
    extra_requirements = []
    if a.models:
        extra_requirements = ["onnx", "onnxruntime"]
        # The last NumPy 2 wheel for macOS Python 3.9 raises spurious matmul FP warnings in the pinned route.
        if sys.platform == "darwin" and sys.version_info[:2] == (3, 9):
            extra_requirements.append("numpy==1.26.4")
    with locked(a.cache / "python.lock"):
        if not python.is_file() or not (path / stamp).is_file():
            print("Installing the isolated QSM analysis environment.", flush=True)
            subprocess.run([sys.executable, "-m", "venv", str(path)], check=True)
            args = [str(python), "-m", "pip", "--disable-pip-version-check", "install", "--quiet"]
            subprocess.run([*args, "pip==25.1.1"], check=True)
            subprocess.run([*args, "-r", str(requirements), *extra_requirements], check=True)
            (path / stamp).touch()
    return python


def main():
    a = options()
    python = runtime(a)
    env = dict(os.environ, MPLCONFIGDIR=str(a.cache / "matplotlib"), MPLBACKEND="Agg", PYTHONNOUSERSITE="1")
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    worker = ROOT / "examples" / "one_command.py"
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with locked(a.output.parent / ("." + a.output.name + ".qsm.lock")):
        if a.output.exists() and (not a.output.is_dir() or any(a.output.iterdir())):
            receipt = a.output / "result-files.json"
            if not receipt.is_file():
                raise ValueError(f"Output already contains unrelated files. Choose a new --output: {a.output}")
            manifest = json.loads(receipt.read_text())
            expected = manifest["outputs"]
            current = {p.relative_to(a.output).as_posix() for p in a.output.rglob("*") if p.is_file()}
            if set(expected) | {receipt.name} != current or any(
                    checksum(a.output / k) != v for k, v in expected.items()):
                raise ValueError("Existing output was edited. Choose a new --output to preserve those files.")
        with TemporaryDirectory(prefix=".qsm-work-", dir=a.output.parent) as tmp:
            stage = Path(tmp) / "analysis"
            stage.mkdir()
            subprocess.run([str(python), str(worker), str(stage), *sys.argv[1:]], env=env, check=True)
            backup = Path(tmp) / "previous"
            if a.output.exists():
                a.output.rename(backup)
            try:
                stage.rename(a.output)
            except BaseException:
                if backup.exists():
                    backup.rename(a.output)
                raise
    print(f"Results: {a.output}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
