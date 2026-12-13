"""Analytic sources, complex GRE simulation, and a full-volume educational inversion."""
import json
from pathlib import Path

import nibabel as nib
import numpy as np

CENTER_HZ = 127_732_440.0
ECHO_S = np.arange(4, 29, 4) / 1000.0
DR = 114.0  # per second per ppm, shared relaxometric coefficient chosen for the phantom
R2 = 16.0  # per second, known independent baseline in this teaching model
LAMBDA = 0.08  # dimensionless, zero-order Tikhonov regularization
REGIONS = {"A": [1], "B": [2], "C": [3]}
CENTERS = {"A": (-17, 8), "B": (17, 8), "C": (0, -15)}


def simulate_and_fit():
    shape = (96, 96, 80)
    x, y, z = np.ogrid[-48:48, -48:48, -40:40]
    tissue = (x / 40)**2 + (y / 35)**2 + (z / 30)**2 <= 1
    atlas = np.zeros(shape, dtype=np.uint8)
    para = np.where(tissue, 0.018, 0.0)
    dia = np.where(tissue, 0.016, 0.0)
    density = np.where(tissue, 0.92 + 0.10 * x / 40 + 0.06 * y / 35, 0.32)
    for i, (cx, cy) in enumerate(CENTERS.values()):
        radius = (10, 11, 12)[i]
        insert = ((x - cx) / radius)**2 + ((y - cy) / 9)**2 + (z / 10)**2 <= 1
        atlas[insert] = i + 1
        gradient = np.broadcast_to((x - cx) / radius, shape)[insert]
        # B has a common horizontal gradient that cancels in its net susceptibility.
        para[insert] = (0.115, 0.078, 0.023)[i] + (0.010, 0.030, 0.005)[i] * gradient
        dia[insert] = (0.019, 0.076, 0.084)[i] + (0.004, 0.030, 0.011)[i] * gradient
        density[insert] *= (1.10, 0.85, 1.02)[i]
    net = para - dia
    r2star = R2 + DR * (para + dia)

    # One-mm isotropic periodic domain and B0 along voxel +z.
    kernel = dipole_kernel(shape)
    localfield = np.fft.ifftn(kernel * np.fft.fftn(net)).real
    background = np.broadcast_to(22 + 0.46 * x - 0.26 * y + 0.14 * z, shape)
    total_hz = background + localfield * CENTER_HZ * 1e-6
    phi0 = 0.18 + 0.20 * y / 35
    rng = np.random.default_rng(81957)
    gre = signal_stack(density, r2star, total_hz, phi0, rng)
    # A separate scan of a susceptibility-neutral bath measures the imposed background.
    reference = signal_stack(0.65, R2, background, phi0, rng)
    total_fit, rate_fit = fit_echoes(gre)
    calibration_hz, _ = fit_echoes(reference)
    local_fit = (total_fit - calibration_hz) / (CENTER_HZ * 1e-6)

    inverse = kernel / (kernel**2 + LAMBDA**2)
    qsm = np.fft.ifftn(inverse * np.fft.fftn(local_fit)).real
    bath = (x < -36) & (y < -26) & (np.abs(z) < 12)
    qsm -= np.mean(qsm[bath])

    # With a known R2 and an equal coefficient for both sources, R2' supplies the sum.
    source_sum = np.maximum((rate_fit - R2) / DR, 0)
    feasible_net = np.clip(qsm, -source_sum, source_sum)
    para_fit = np.where(tissue, (source_sum + feasible_net) / 2, 0)
    dia_fit = np.where(tissue, (source_sum - feasible_net) / 2, 0)
    # Deliberate edge loss in the separation support cuts the high-source side of B.
    qsm_support = tissue & (y > -31)
    sep_support = tissue & (x <= 19)
    return dict(tissue=tissue, atlas=atlas, para=para, dia=dia, net=net, gre=gre,
                total_hz=total_hz, total_fit=total_fit, background=background,
                calibration_hz=calibration_hz, localfield=localfield, local_fit=local_fit,
                r2star=r2star, rate_fit=rate_fit, qsm=qsm, bath=bath,
                para_fit=para_fit, dia_fit=dia_fit, qsm_support=qsm_support,
                sep_support=sep_support, common=qsm_support & sep_support)


def dipole_kernel(shape):
    """Unitless scalar dipole in FFT ordering for isotropic voxels and B0 along +z."""
    kx, ky, kz = np.meshgrid(*(np.fft.fftfreq(n) for n in shape), indexing="ij", sparse=True)
    norm_sq = kx*kx + ky*ky + kz*kz
    kernel = 1 / 3 - kz*kz / np.where(norm_sq == 0, 1, norm_sq)
    kernel[0, 0, 0] = 0
    return kernel


def signal_stack(m0, r2star, frequency, phase0, rng):
    """Uniform complex Gaussian noise, σ=0.002 per real/imag component in arbitrary units."""
    out = np.empty((*frequency.shape, len(ECHO_S)), dtype=np.complex64)
    for i, te in enumerate(ECHO_S):
        noise = rng.standard_normal(frequency.shape) + 1j * rng.standard_normal(frequency.shape)
        out[..., i] = m0 * np.exp(-r2star * te + 1j * (phase0 + 2 * np.pi * frequency * te)) + 0.002 * noise
    return out


def fit_echoes(signal):
    """Ordinary least-squares slopes with free intercept and time in seconds."""
    centered = ECHO_S - ECHO_S.mean()
    weights = centered / np.sum(centered**2)
    phase = np.unwrap(np.angle(signal), axis=-1)
    field_hz = np.sum(phase * weights, axis=-1) / (2 * np.pi)
    rate = -np.sum(np.log(np.abs(signal)) * weights, axis=-1)
    return field_hz, rate


def save_volumes(maps, target):
    target = Path(target)
    target.mkdir(parents=True, exist_ok=True)
    affine = np.diag([1.0, 1.0, 1.0, 1.0])
    affine[:3, 3] = [-48, -48, -40]
    names = {"localfield_ppm": "local_fit", "r2star_per_s": "rate_fit", "support": "tissue",
             "para_truth_ppm": "para", "dia_truth_ppm": "dia", "net_truth_ppm": "net",
             "atlas": "atlas", "qsm_ppm": "qsm", "para_fit_ppm": "para_fit",
             "dia_fit_ppm": "dia_fit", "qsm_support": "qsm_support",
             "separation_support": "sep_support"}
    for name, key in names.items():
        array = maps[key]
        dtype = np.uint8 if array.dtype.kind in "bu" else np.float32
        image = nib.Nifti1Image(array.astype(dtype), affine)
        image.header.set_xyzt_units("mm")
        nib.save(image, target / f"{name}.nii.gz")


def save_echo_series(maps, target):
    """Optional acquisition-level NIfTIs with phase in radians and monopolar readout."""
    affine = np.diag([1.0, 1.0, 1.0, 1.0])
    affine[:3, 3] = [-48, -48, -40]
    for name, data in (("magnitude_4d", np.abs(maps["gre"])),
                       ("wrapped_phase_rad_4d", np.angle(maps["gre"])),
                       ("calibration_hz", maps["calibration_hz"]),
                       ("total_fit_hz", maps["total_fit"])):
        image = nib.Nifti1Image(data.astype(np.float32), affine)
        image.header.set_xyzt_units("mm")
        nib.save(image, target / f"{name}.nii.gz")
    metadata = {"source": "simulated scalar positive-frequency GRE, monopolar readout",
                "echo_times_s": ECHO_S.tolist(), "field_strength_T": 3,
                "center_frequency_hz": CENTER_HZ, "b0_dir_voxel": [0, 0, 1],
                "magnitude_unit": "arbitrary", "phase_unit": "radian", "phase_range": "[-pi, +pi]"}
    (target / "echoes.json").write_text(json.dumps(metadata, indent=2) + "\n")
