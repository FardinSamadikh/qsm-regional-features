# QSM reconstruction, susceptibility source separation and regional features

This research workflow measures bulk susceptibility and its paramagnetic and diamagnetic components on a shared atlas grid. Two independent processing routes provide the maps. QSMbox performs multiscale dipole inversion (MSDI) on a multi-echo gradient-echo (GRE) acquisition. The χ-sepnet-R2* route takes a background-field-corrected frequency map and an R2* map and uses its own QSMnetME and R2PRIMEnet channels. Atlas measurements retain both conventional and component-derived susceptibility values.

In my Alzheimer’s disease imaging research, I use regional susceptibility measurements to study their relationship with cognitive change. [Research project and methods guide](https://fardinsamadikh.github.io/assets/research-code/qsm-regional-features/)

## Run the acquired scan in one command

Run the example from a checkout of this repository.

```sh
python3 run_example.py
```

The first run downloads eight verified members of the public Siemens GRE release (about 137 MB), the pinned SynthSeg code, its robust, cortical and QC models (about 318 MB), and the Python packages. It creates isolated Python environments and runs segmentation locally on CPU. Allow several GB of disk space for the software, cache and outputs. Python 3.9 or newer with pip and venv is required. The installer uses a prebuilt Surfa package on supported platforms if local compilation fails. Verified assets and segmentations can be reused from `.example-cache/`. Use `--cache` to choose the cache location. The PVS and QSM launchers can share a cache for the common segmentation runtime and weights. Use `--source` for an existing consensus ZIP or extracted acquisition. [Source data](https://doi.org/10.5281/zenodo.7795492) · [SynthSeg segmentation and QC](https://doi.org/10.1073/pnas.2216399120) · [Pinned FreeSurfer implementation](https://github.com/freesurfer/freesurfer/blob/621781f8fcc9e2d4a3cd07efbebc67358d2576e3/mri_synthseg/mri_synthseg)

The command extracts the measured first echo, segments the anatomy, fits R₂* from five echoes, checks field polarity, aligns the native anatomical labels and calculates the regional features. The public authors supplied the local field, FANSI bulk reconstruction and their brain/inversion masks. The default example uses four checksum-verified source estimates from this project’s prior χ-sepnet inference on the same 64-slice volume. For fresh inference, obtain the authors’ matching three ONNX models and normalization file, then run `python3 run_example.py --models /path/to/model-files`. The launcher checks the model hashes and downloads the pinned QSM-CI route. [Available source estimates and provenance](walkthrough/scanner-network/predictions/README.md) · [Model access](https://github.com/SNU-LIST/chi-separation) · [QSM-CI route](https://github.com/QSMxT/QSM-CI/tree/d43555925c8e957717e0cfdeaa81a5ac4dca4735/algorithms/chisepnet)

| Result under `run/example/` | What to inspect |
| --- | --- |
| `scanner/echoes.png`, `scanner/reconstruction.png`, `sources/acquired-sources.png` | Measured echoes, published bulk QSM, R₂* and source estimates |
| `regions/cortical/cortical-groups.png`, `regions/deep-gray/anatomical-regions.png` | Automatically generated native regional boundaries over the first magnitude echo |
| `regions/native-labels.nii.gz`, `regions/synthseg.nii.gz.qc.csv` | Full parcellation in the measurement grid and automated tissue QC |
| `features/regional.csv`, `features/qc.json` | Five susceptibility measures per region, matched voxel counts and coverage |
| `network/run.json`, `result-files.json` | Preparation and inference provenance, result checksums and processing mode |

### Measure your own scan

Supply a 3-D anatomical MRI and co-registered bulk, paramagnetic and diamagnetic magnitude maps in ppm. The launcher derives the cortical and deep-gray masks from your structural image. The coverage image below is the binary intersection of valid bulk and source-estimation coverage from your reconstruction. It defines where the susceptibility values were measured. Anatomical regions are generated independently.

```sh
python3 run_example.py --anatomy T1w.nii.gz --qsm bulk.nii.gz --para para.nii.gz \
  --dia dia_magnitude.nii.gz --support valid_coverage.nii.gz \
  --reference "Mean brain susceptibility subtracted during reconstruction" --output run/my-study
```

Set the reference description to match your acquisition. If every finite value inside the segmented anatomy is a valid measurement, you may use `--assume-finite-support` in place of `--support`. This includes finite zeros. An acquisition with zero-filled missing coverage needs an explicit coverage image. Inspect `regions/regional-overlay.png` and the per-region coverage columns before comparing measurements. The launcher checks dimensions, physical geometry, input units declared by the interface, finite values and source sign conventions. Automatic anatomical resampling uses nearest-neighbor labels. Supply maps already aligned with the 3-D anatomy.

## Follow one scan from echoes to regional measurements

[![Measured magnitude and wrapped phase at the first and fifth echoes of a public 3 T Siemens GRE brain scan. Open the acquisition and FANSI reconstruction guide.](walkthrough/scanner/echoes.png)](walkthrough/scanner/README.md)

Follow the same acquired brain scan from measured echoes to FANSI reconstruction, χ-sepnet source maps and anatomical masks on the magnitude MRI. The synthetic tutorial follows known sources through the same measurement steps and quantifies reconstruction error. [Acquired echoes and FANSI reconstruction](walkthrough/scanner/README.md) · [χ-sepnet on the acquired scan](walkthrough/scanner-network/README.md) · [Anatomical regions on the acquired MRI](walkthrough/scanner-network/regions/README.md) · [Five-stage synthetic walkthrough](walkthrough/README.md) · [χ-sepnet on the phantom](walkthrough/network/README.md)

Acquired images adapted from the v0.2.1 consensus example dataset by Kwok-Shing Chan, José P. Marques, Pascal Spincemaille and Yi Wang. [Dataset](https://doi.org/10.5281/zenodo.7795492) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Regional masks on the acquired brain MRI

[![Six views of the measured first GRE echo with the selected frontal, cingulate, parietal and temporal cortical parcels in four colors.](walkthrough/scanner-network/regions/cortical/cortical-groups.png)](walkthrough/scanner-network/regions/cortical/README.md)

The overlay shows the 40 parcels selected by this repository’s cortical feature extractor, 20 in each hemisphere. Of 416,473 labeled voxels on the full scan, 286,541 (68.8%) had usable susceptibility predictions. A separate guide shows both thalami, caudate nuclei, putamina and pallida on this MRI and on the source maps. [Cortical mask, coverage and downloadable labels](walkthrough/scanner-network/regions/cortical/README.md) · [Deep-gray masks and susceptibility measurements](walkthrough/scanner-network/regions/README.md)

## When opposing susceptibility sources cancel

![Four maps of a synthetic three-insert phantom show paramagnetic susceptibility, diamagnetic magnitude, their difference, and conventional QSM with a minus 12 ppb reference offset. Insert B has a net susceptibility of plus 2 ppb, which becomes minus 10 ppb after referencing.](showcase/synthetic-susceptibility.png)

In insert B, mean paramagnetic susceptibility is 54.9 ppb and diamagnetic magnitude is 52.9 ppb. Their difference is **+2.0 ppb**. Applying the example's −12 ppb reference offset gives **−10.0 ppb** on the conventional map. Insert C has a larger diamagnetic contribution and a net of **−35.0 ppb**. These means use the voxels inside both support masks, including 6,043 of 7,160 voxels in insert B (84.4%). The inputs are generated from analytic shapes. The example runs the regional extractor and uses no external reconstruction or separation solver.

Reproduce the figure from the repository root with the base requirements and Matplotlib:

```sh
python -m pip install -r requirements.txt "matplotlib>=3.7,<4"
python examples/plot_susceptibility.py --output-dir showcase
```

The regional CSV preserves full-precision measurements in ppm. The figure converts them to ppb using 1 ppm = 1,000 ppb. [Download the regional CSV](showcase/regional.csv) · [Figure script](examples/plot_susceptibility.py)

## Run the synthetic example

```sh
python -m pip install -r requirements.txt
python demo.py synthetic_qsm
python -m unittest -v
```

Open `synthetic_qsm/features/regional.csv` and `synthetic_qsm/features/qc.json`. Each artificial region contains 800 voxels, of which 700 have common support. Region A has paramagnetic susceptibility of 0.080 ppm and diamagnetic magnitude of 0.020 ppm, giving a net of +0.060 ppm. Region B has values of 0.025 and 0.050 ppm, giving −0.025 ppm. The artificial conventional QSM map has a separate −0.010 ppm offset to illustrate the effect of its reference. An intentionally absent label generates an empty regional value. This example exercises the analysis and QC on known arrays. External reconstruction and neural-network inference require separate software.

## Conventional QSM from GRE magnitude and phase

Use coil-combined 4D magnitude and wrapped phase in native orientation with echo as the last axis. The adapter expects signed Siemens phase units on the ±4096 scale, matching geometry, echo times in seconds, and 3 T acquisition. The preset handles phase scaling. Supply the main-field direction in the voxel axes, determined from acquisition orientation. Check phase sign and readout polarity against scanner metadata before using a new protocol.

A minimal acquisition manifest is:

```json
{
  "magnitude": "gre_magnitude.nii.gz",
  "phase": "gre_phase_signed.nii.gz",
  "echo_times_s": [0.005, 0.010, 0.015, 0.020],
  "field_strength_T": 3,
  "b0_dir_voxel": [0, 0, 1],
  "phase_encoding": "Siemens signed 4096",
  "readout": "bipolar",
  "echo_polarity": [1, -1, 1, -1]
}
```

Install QSMbox and the MATLAB/toolbox dependencies used by the selected preset. Configure a copy of the `ptbs_cme_002_def_msdi2.m` preset for the actual readout and masking method. The historical preset uses offset correction, 4D phase unwrapping, echo fitting, LBV and variable-radius SMV background removal, followed by MSDI. Some acquisitions need protocol-specific echo selection and polarity handling. The stock bipolar example accepts alternating polarities with at least two echoes per polarity.

```sh
python external.py qsmbox acquisition.json native_msdi \
  --qsmbox "$QSMBOX_ROOT" --preset "$QSMBOX_PRESET"
```

To inspect the GRE stacks and QSMbox parameter files before running MATLAB, supply `--prepare-only` and a new output directory. A completed solve also saves `qsm_msdi_ppm.nii`, the preset hash, and the source hashes. The conventional susceptibility reference depends on the selected reconstruction and any subsequent referencing step. Specify that reference in the regional manifest. [QSMbox source and installation](https://gitlab.com/acostaj/QSMbox)

## Paramagnetic and diamagnetic separation

For the GRE-only branch, prepare three native-grid volumes: a local field **in ppm**, an R2* map **in s⁻¹**, and a binary support mask for that local field. The original preprocessing used magnitude-based brain extraction, ROMEO phase unwrapping with readout-specific offset correction, V-SHARP background-field removal, and ARLO R2* estimation. This adapter starts at those prepared inputs. Use the actual center frequency in Hz and the acquisition's B0 direction in voxel axes. The example frequency and direction below illustrate the argument format.

Install the QSM-CI χ-sepnet route and its Python environment, including SciPy, ONNX and ONNX Runtime. Obtain authorized SNU-LIST model files and the corresponding normalization MAT file. Set `CHISEP_ROUTE` to QSM-CI's `chisep_route.py` and `CHISEP_MODELS` to that model directory.

```sh
python external.py separate --localfield localfield_ppm.nii.gz --r2star r2star_per_s.nii.gz \
  --mask vsharp_support.nii.gz --center-hz 127700000 --b0-dir-voxel 0 0 1 \
  --route "$CHISEP_ROUTE" --models "$CHISEP_MODELS" --output native_separation
```

The adapter passes `Dr = 114 Hz/ppm` and uses R2PRIMEnet to estimate R2′. It converts the input field to Hz, reorders the voxel array into RAS orientation, passes its B0 direction and spacing to the external route, and restores the outputs to the input orientation. It writes positive-source susceptibility, diamagnetic **magnitude**, their difference, and QSMnetME in ppm. A negative regional net is physically consistent with diamagnetic magnitude exceeding the paramagnetic value. Field referencing, support and model assumptions affect comparisons with MSDI. These measurements characterize magnetic susceptibility and do not directly identify tissue composition. [χ-sepnet method](https://doi.org/10.1002/hbm.70136) · [QSM-CI route](https://github.com/QSMxT/QSM-CI/tree/main/algorithms/chisepnet)

### Research implementation and software versions

The source-separation method used here is the 3 T GRE-only **χ-sepnet-R2*** route associated with SNU-LIST χ-separation toolbox v1.1.3. QSMnetME supplies a QSM input channel, R2PRIMEnet supplies an estimated R2′ channel and χ-sepnet estimates the two source components. A separate project benchmark used DECOMPOSE-QSM v0.6.6. Its fitting algorithm and outputs are separate from this workflow.

The QSMbox checkout examined for the reconstruction interface was at commit `06211dfb20eb0d434a6c0deff58e3c878528a66e`. The χ-sepnet adapter targets QSM-CI’s `chisep_route.py` with the SHA-256 checksum `ee244927ac0f7e723d1fc1cbd85543f220316c8ac7a27c8d0a3439642450dbcc`. The matched external model filenames are `240904_QSMnet.onnx`, `240531_R2PRIMEnet.onnx`, `240904_xsepnet.onnx` and `xsepnet_train_patch_norm_factor_inplane_largedegree_romeo_arlo.mat`. Each local separation run records the hashes of the files it used. [Authors' χ-sepnet repository](https://github.com/SNU-LIST/chi_sepnet) · [QSM-CI route](https://github.com/QSMxT/QSM-CI/tree/main/algorithms/chisepnet)

The synthetic regional example, atlas definitions and geometry, sign and coverage checks run with the base Python requirements. QSMbox input staging also uses Python and reads the configuration of your installed preset. Native MSDI inversion and χ-sepnet prediction require their respective external solvers. The test suite checks their input conventions and uses a test double to exercise axis and unit conversions around the network.

## Regional features and quality checks


Register the susceptibility maps and both support masks to a common anatomical reference before extraction. In the research workflow the brain-extracted GRE magnitude supplied the moving image for rigid registration to T1. Apply the corresponding transform to its continuous maps with linear interpolation and to its categorical masks with nearest-neighbor interpolation. QSMbox may reslice internally, so establish the actual geometry and transform for each branch. Inspect atlas overlays and tissue boundaries on T1. A matching affine alone cannot verify anatomical correspondence.

```sh
python regional.py synthetic_qsm/bundle.json another_result
python atlas_regions.py "$FREESURFER_HOME/FreeSurferColorLUT.txt" > cortical_regions.json
```

The demo writes a complete example `bundle.json`. Substitute your NIfTI files, susceptibility reference and region definitions. Set its `regions` object to the contents of `cortical_regions.json` to obtain the selected cortical composite, four bilateral regional groups, and 40 constituent hemispheric parcels. These definitions require the corresponding FreeSurfer aparc+aseg label convention. Other atlases can use their own integer-label lists.

The denominator is the full atlas region. The numerator uses the intersection of the brain mask, MSDI support and separation support. Actual zero-valued susceptibilities inside support remain in the measurements. For each region and map the CSV gives voxel counts, coverage, volume in mm³, mean, median and population SD in ppm. A missing component label suppresses the composite measurement. Optional supplied net maps must agree with paramagnetic susceptibility minus diamagnetic magnitude. The technical coverage flag requires 90% coverage and at least 100 voxels. It is a project-specific review aid. The manifest and image hashes in `qc.json` allow a reader to identify the exact inputs to a run.

## Separate DECOMPOSE-QSM v0.6.6 experiment

The optional MATLAB adapter calls the externally installed `decompose_qsm_arr_v06` function. This model fits genuine **echo-specific magnitude and susceptibility** together. The conventional combined MSDI map cannot supply the required susceptibility series. In the native research branch, individual echo QSM maps were reconstructed from phase with an echo-specific conversion and referenced to their mean within a common brain/phase mask. [Original DECOMPOSE-QSM study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8720043/)

**Toolbox sample benchmark.** From this directory, set `DECOMPOSE_ROOT` to a local v0.6.6 installation including its own `sample_data/test_mag.nii`, `sample_data/test_QSM.nii` and `sample_data/acq_param.mat`. The adapter selects 256 valid voxels, reshapes the sample to 16 × 16 × echoes, and repeats the fit with voxel group sizes 1, 5 and 30. It uses the sample's supplied TE and B0, automatic QSM scaling, 10 iterations and `a_eval = 323.5`. The historical benchmark used four workers. The example runs in serial; its elapsed times are local timings. `completed.mat` reports the PCS and DCS root-mean-square differences from group size 1.

```sh
matlab -batch "decompose_qsm_v066(getenv('DECOMPOSE_ROOT'),'sample_benchmark','sample')"
```

**Native-grid fit.** Prepare matched 4D magnitude and whole-brain-referenced QSM NIfTIs, ordered identically along their final echo axis, a nonempty binary native support mask, and a JSON file with `echo_times_s`, `field_strength_T`, `qsm_unit` set to `ppm`, and a textual `qsm_reference`. `decompose_inputs.py` verifies shape, affine, units, echo count, support and repeated volumes. It creates `inputs.mat` with the two 4D arrays, binary support, TE vector in seconds, field strength in tesla, and original NIfTI affine.

```sh
python decompose_inputs.py magnitude_4d.nii.gz echo_qsm_4d.nii.gz support.nii.gz echoes.json prepared_fit
matlab -batch "decompose_qsm_v066('','','check','prepared_fit/inputs.mat')"
matlab -batch "decompose_qsm_v066(getenv('DECOMPOSE_ROOT'),'native_fit','native','prepared_fit/inputs.mat')"
```

The native fit uses `paraVoxel = 1`, `flag_scale = 0`, `maxIter = 50` and `a_eval = 323.5`. It returns the toolbox's PCS, DCS and composite arrays under their original names in `native_group_1_native.mat`, with the affine, mask, TE and B0. The toolbox also receives a file prefix beneath the results directory. Use the MAT artifact when retaining native geometry. DCS is preserved exactly as returned inside support. Its signed-versus-magnitude convention must be verified for the toolbox build and the acquisition before interpreting it alongside χ-sepnet’s positive diamagnetic magnitudes. The two workflows have independent output directories. The finite-output checks and benchmark differences assess execution and sensitivity to grouping; assessing quantitative accuracy requires an independent reference.
