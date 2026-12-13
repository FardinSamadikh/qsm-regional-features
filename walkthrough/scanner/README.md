# An acquired 3 T scan from echoes to a susceptibility map

These images show one native axial slice from the **public Siemens monopolar GRE acquisition** accompanying the ISMRM QSM consensus recommendations. The first figure uses measured magnitude and phase. The second uses the **reconstruction already published by the dataset authors**. The rendering script reads their NIfTIs, checks alignment and draws the panels. This example illustrates the experimental and physical inputs behind a susceptibility workflow. The QSMbox and source-separation examples elsewhere in this repository use other processing routes. [Consensus example data, version 0.2.1](https://doi.org/10.5281/zenodo.7795492) · [Consensus paper](https://doi.org/10.1002/mrm.30006)

## Read the two measured contrasts

![Same axial brain slice at two echo times. The later magnitude image is darker, and the later wrapped phase develops several bands near the anterior brain. The two columns share intensity and phase scales.](echoes.png)

At each echo, the complex GRE signal has a magnitude $|S|$ and a phase $\arg(S)$. The header contains five echo times of **5.25, 11.08, 16.91, 22.74 and 28.57 ms**, a 33 ms repetition time, a 15° flip angle and a 3 T field setting. The acquired grid is **176 × 256 × 144 at 1 mm isotropic**. These panels show the first and fifth echoes on native slice 68 (zero-based). The display follows the native RAS orientation with patient right on image right.

The magnitude images share a 0–700 a.u. display window. The median within the displayed brain mask falls from **330 to 213 a.u.** The phase panels share a cyclic −π to +π radian scale. The additional late-echo bands show phase accumulating and wrapping through the display range. Field estimation uses the echo-time dependence of phase across the multi-echo acquisition.

## Follow the authors’ reconstruction

![Four aligned panels show a broad anterior shift on the total-field map, finer tissue structure after background-field removal, signed deep-brain contrast on the FANSI QSM map, and the outlines of the brain and smaller inversion masks.](reconstruction.png)

1. **Total frequency shift in Hz.** The archived SEPIA configuration specifies ROMEO total-field calculation with offset correction. The fitted field contains contributions from sources both inside and outside the brain. The display spans ±40 Hz.
2. **Local tissue field in Hz.** The authors selected V-SHARP background-field removal with spherical radii from 12 down to 1 voxel. The display spans ±6 Hz to reveal tissue-scale contrast. Since the field panels use different windows, compare their color bars before comparing amplitudes.
3. **Magnetic susceptibility in ppm.** The archived nonlinear FANSI solve uses total-variation regularization and a brain-mask susceptibility reference. Dipole inversion estimates the spatial susceptibility distribution that accounts for the local field. Here red means more positive and blue more negative susceptibility relative to the reference, displayed over ±0.12 ppm. Bulk QSM can reflect more than one tissue constituent. [FANSI method, Milovic et al.](https://doi.org/10.1002/mrm.27073)
4. **Brain and inversion support.** The cyan outline includes **19,478 voxels** on this slice. The gold QSM outline includes **18,288 voxels**. The local-field and QSM figures display only the inversion support. Across its voxels the middle 96% of QSM values is **−0.0584 to +0.0814 ppm**. These are descriptive slice statistics before display clipping. [Numerical values](slice-statistics.csv)

The authors’ `sepia_config230403160549925.m` identifies SEPIA v1.2.2.4. Its FANSI settings include nonlinear TV, λ = 0.0005, maximum 400 iterations and weak-harmonic correction. SEPIA documents its total and local field outputs in Hz, susceptibility in ppm and the scaled wrapped-phase output in radians. These units matter when passing a local field into an external source-separation tool. [SEPIA paper, Chan and Marques](https://doi.org/10.1016/j.neuroimage.2020.117611) · [SEPIA output definitions](https://sepia-documentation.readthedocs.io/en/v1.2.0/getting_started/Sepia-output.html)

## Reproduce these displays

From the repository root, `python3 run_example.py` generates both displays along with the automated cortical/deep-gray masks, source figures and regional tables. The standalone instructions below describe the acquisition files and rendering stage. [Complete workflow](../../README.md#run-the-acquired-scan-in-one-command)

From the repository root, download the **Data_Result_Code** archive from the cited Zenodo version. It is approximately 6.06 GB, with published MD5 `e816b677a32534ea328d5ef66518dc0b`. The script reads just eight members of the archive into a temporary directory. It also accepts an extracted archive directory or a single directory containing those eight exact basenames.

```sh
python -m pip install numpy scipy nibabel "matplotlib>=3.7,<4"
curl -fL --retry 3 -o QSM_Consensus_Paper_Example_Data_Result_Code_v0.2.1.zip \
  'https://zenodo.org/records/7795492/files/QSM_Consensus_Paper_Example_Data_Result_Code_v0.2.1.zip?download=1'
python walkthrough/scanner/render_scanner.py QSM_Consensus_Paper_Example_Data_Result_Code_v0.2.1.zip
```

The renderer writes `echoes.png`, `reconstruction.png` and `slice-statistics.csv`. Use `--output DIRECTORY` to select a different destination. The table below gives the exact original file locations relative to the archive’s `QSM_Consensus_Paper_Example_Data_Result_Code/derivatives/SEPIA/SIEMENS/Monopolar/GRE/` directory. The prefix `P` denotes `sub-001_ses-SIEMENS_acq-Monopolar_`.

| Relative path | Use |
| --- | --- |
| `sepia_header.mat` | Field strength and echo times |
| `Ppart-mag_GRE.nii.gz` | Four-dimensional magnitude series |
| `Pipeline_FANSI/Ppart-phase_rad.nii.gz` | Measured wrapped phase after the authors’ radian scaling |
| `Pipeline_FANSI/Pfieldmap.nii.gz` | Published total frequency shift |
| `Pipeline_FANSI/Plocalfield.nii.gz` | Published background-field-removed field |
| `Pipeline_FANSI/PChimap.nii.gz` | Published brain-referenced FANSI susceptibility |
| `Pipeline_FANSI/Pmask_brain.nii.gz` | Brain support for displayed magnitude, phase and total field |
| `Pipeline_FANSI/Pmask_QSM.nii.gz` | Inversion support for local field and QSM |

## Attribution and license

**Original data and published reconstructions:** Kwok-Shing Chan, José P. Marques, Pascal Spincemaille and Yi Wang, *Recommended Implementation of Quantitative Susceptibility Mapping for Clinical Research in The Brain: A Consensus of the ISMRM Electro-Magnetic Tissue Properties Study Group*, version 0.2.1. Zenodo records the publication date as **December 10, 2022**. The original dataset is licensed under **Creative Commons Attribution 4.0 International**. [Versioned dataset record](https://zenodo.org/records/7795492) · [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/)

**Figure adaptations:** Fardin Sk Mehr. The two PNGs retain the dataset’s CC BY 4.0 license. Adaptations select one native slice and two echoes, apply the published masks, crop the brain for display, set color scales, and add outlines and labels. The CSV summarizes masked voxel values on the selected slice. All panels derive from the archive files listed above.
