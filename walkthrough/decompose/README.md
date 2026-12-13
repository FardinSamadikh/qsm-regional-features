# Building echo-specific inputs for DECOMPOSE-QSM

This MATLAB example generates a 7 × 5 × 2 synthetic three-pool phantom at 3 T and calls the repository’s native adapter for the external DECOMPOSE-QSM v0.6.6 solver. Eight echo times span 4 to 32 ms in 4 ms increments. Each voxel contains positive, negative and neutral susceptibility pools with separate amplitudes and decay. The neutral pool defines zero ppm. [Three-pool model and susceptibility definitions, Chen et al. (2021)](https://doi.org/10.1016/j.neuroimage.2021.118477)

![Input curves for three generated mixtures. Magnitudes decay in all three. Apparent susceptibility evolves from positive, negative and nearly neutral starting values over the eight echoes.](synthetic-input-echoes.png)

The generator sums the complex signals, takes the magnitude separately at each echo, and derives each echo’s apparent susceptibility from its unwrapped phase. The localized phase convention is $\chi_{\mathrm{app}}(t)=-\mathrm{unwrap}(\arg S(t))/(k t)$ with $k=(2/3)\gamma B_0$ and $\gamma=2\pi\times 42.57748$ rad/s/ppm/T. This numerical example generates localized signals directly and omits spatial dipole inversion, noise and scanner artifacts. In voxel (7, 1, 1), using MATLAB’s one-based indexing, apparent susceptibility changes from **0.02928 ppm** at 4 ms to **0.02252 ppm** at 32 ms. All eight echo maps are distinct. These are generated inputs. [Input generator and solver call](run_synthetic_decompose.m)

**Fit status.** The native adapter accepted the generated echo series. The installed solver stopped at MATLAB’s `imgaussfilt` because the local Image Processing Toolbox was unavailable. The walkthrough therefore supplies no fitted PCS, DCS or composite results from this run. [MathWorks function documentation](https://www.mathworks.com/help/images/ref/imgaussfilt.html)

## Generate the inputs in MATLAB

The inputs-only mode uses base MATLAB. Run from the repository root with a new output directory.

```matlab
addpath('walkthrough/decompose')
run_synthetic_decompose('', fullfile('run','decompose-inputs'), 'inputs')
```

Use Python, SciPy and Matplotlib to reproduce the figure from the generated MAT file.

```sh
python walkthrough/decompose/plot_inputs.py run/decompose-inputs/synthetic-inputs.mat run/synthetic-input-echoes.png
```

## Run with the external solver

Use MATLAB with the dependencies required by the authors’ distribution, including Image Processing Toolbox. Set the environment variable `DECOMPOSE_TOOLBOX` to the solver directory containing `decompose_qsm_arr_v06.p` and `separation_arr_par_alt3s.p`. The script writes the synthetic 4-D inputs before starting the native fit. A completed fit writes the returned PCS, DCS and composite arrays to `synthetic-fit.mat`. Choose a new output directory for each run.

```matlab
% Run from the root of this repository.
addpath('walkthrough/decompose')
run_synthetic_decompose(getenv('DECOMPOSE_TOOLBOX'), fullfile('run','decompose-synthetic'))
```

[Repository MATLAB adapter](../../decompose_qsm_v066.m) · [Back to the QSM walkthrough](../README.md)
