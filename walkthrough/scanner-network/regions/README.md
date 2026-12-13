# Anatomical regions on an acquired GRE scan

Four bilateral deep gray structures were segmented directly on the public consensus scan with **FreeSurfer SynthSeg-robust 2.0**. The input was the brain-masked **5.25 ms first magnitude echo** at its native 1 mm isotropic resolution. The measurements below use the corresponding χ-sepnet-R2* predictions from the [acquired-data workflow](../README.md). The segmentation model saw only the structural magnitude image. The susceptibility estimates played no role in defining its boundaries.

![Full acquired axial brain section and a magnified view of the same section, plus coronal and right sagittal views. Turquoise contours mark the thalamus, amber the caudate, purple the putamen and green the pallidum.](anatomical-regions.png)

The two axial panels show native **z = 64**. The caudate heads border the lateral ventricles. The putamen lies lateral to the pallidum, and the thalamus lies posterior and medial to the lentiform nuclei. The coronal and sagittal details give a second and third view of the estimated boundaries. Left and right in the axial and coronal panels follow the subject’s anatomy. The colored masks use 20% opacity to preserve the underlying MRI contrast. [Download the eight-label native-space NIfTI](deep-gray-labels.nii.gz)

The repository also defines a cortical composite. Its companion figure shows the 40 selected cortical parcels on this same acquired brain and reports the fraction of each group covered by usable predictions. [Cortical mask and regional coverage](cortical/README.md)

## Compare structural boundaries with the two source estimates

![Identical bilateral anatomical contours on the acquired first-echo magnitude, paramagnetic estimate and diamagnetic magnitude. Bright pallidal signal on the paramagnetic map is contained to varying degrees inside the estimated pallidum outlines.](regional-source-maps.png)

The source maps share a 0–0.15 ppm display window. Pixels outside the model’s input support are masked. The figure is a **single slice**. The table measures **all usable 3-D voxels** in each named hemispheric structure. Each 1 mm³ voxel contributes once.

| Segmented region | Full label voxels | Usable 3-D voxels | Usable on shown slice | Median para (ppm) | Median dia magnitude (ppm) | Median net (ppm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Left thalamus | 8,367 | 8,328 | 505 | 0.0278 | 0.0303 | −0.0041 |
| Right thalamus | 8,726 | 8,659 | 520 | 0.0225 | 0.0264 | −0.0049 |
| Left caudate | 3,650 | 3,642 | 114 | 0.0504 | 0.0132 | +0.0383 |
| Right caudate | 3,878 | 3,874 | 71 | 0.0444 | 0.0120 | +0.0342 |
| Left putamen | 5,907 | 5,896 | 350 | 0.0575 | 0.0179 | +0.0381 |
| Right putamen | 5,745 | 5,742 | 354 | 0.0579 | 0.0150 | +0.0421 |
| Left pallidum | 1,367 | 1,367 | 74 | 0.1417 | 0.0088 | +0.1331 |
| Right pallidum | 1,881 | 1,881 | 158 | 0.1393 | 0.0076 | +0.1314 |

The table’s diamagnetic column uses the model’s nonnegative magnitude convention. Net susceptibility is computed at each voxel as para minus dia magnitude, then summarized. Consequently, subtracting the two regional medians can give a different value. The two pallida have the largest median paramagnetic estimates among the eight regions in this scan. These are model-based measurements from one scan. Boundary errors, partial volume and model assumptions influence the estimates. The CSV also supplies quartiles, means and coverage. [Numerical results](anatomical-regions.csv)

## Geometry and quality checks

- **Labels.** The integer map retains FreeSurfer ID pairs 10/49 for thalamus, 11/50 for caudate, 12/51 for putamen and 13/52 for pallidum (left/right). Other structures and background are encoded as zero in the downloadable map. These are automated anatomical predictions. No manual reference segmentation or expert correction was available.
- **Coordinate mapping.** The whole-brain model output had the same 176 × 256 × 144 grid and affine as the input GRE. The prediction volume occupies native indices `x[0:176], y[24:216], z[36:100]`, using Python’s end-exclusive convention. The renderer checked the NIfTI affine and used that integer offset to align the source voxels exactly. This example used no template registration or interpolation of susceptibility values. In all four label pairs, the left centroid had a smaller RAS x-coordinate than its right counterpart.
- **Coverage.** Every voxel of these eight full labels lies within the 3-D prediction slab. The retained measurements also require the brain mask and inference mask. The table distinguishes losses from this masking from the extent of the displayed section.
- **QC.** SynthSeg’s optional QC model reported **0.8450** for thalamus and **0.8365** for the grouped putamen and pallidum. These are model-estimated quality scores. Measured overlap with a human reference would require independent annotations. The code records the native affine, regional centroids, input hashes and the available predicted scores. [Run record](regional-qc.json)

## Reproduce the region measurements

Use the consensus archive’s first-echo magnitude series and published FANSI branch brain mask from the [scanner example](../../scanner/README.md). First produce the `run/acquired-network/` inference directory using the [acquired-source guide](../README.md). Set `GRE` below to the extracted archive directory shown. Run from the repository root.

```sh
REGIONS=walkthrough/scanner-network/regions
GRE=QSM_Consensus_Paper_Example_Data_Result_Code/derivatives/SEPIA/SIEMENS/Monopolar/GRE
MAG="$GRE/sub-001_ses-SIEMENS_acq-Monopolar_part-mag_GRE.nii.gz"
BRAIN="$GRE/Pipeline_FANSI/sub-001_ses-SIEMENS_acq-Monopolar_mask_brain.nii.gz"
python -m pip install nibabel numpy scipy matplotlib
python "$REGIONS/anatomical_regions.py" measure --magnitude "$MAG" --brain "$BRAIN" \
  --segmentation "$REGIONS/deep-gray-labels.nii.gz" --network run/acquired-network \
  --output run/regional-check
```

To regenerate the segmentation itself, configure a FreeSurfer environment providing `mri_synthseg` with the v2.0 robust and QC models. The command below extracts the first echo, zeros all voxels outside the archived brain mask, runs the model on the entire brain, then keeps the eight anatomical labels for analysis. The figure-generation Python environment and FreeSurfer’s runtime may be separate.

```sh
mkdir -p run/segmentation
python "$REGIONS/anatomical_regions.py" prepare --magnitude "$MAG" --brain "$BRAIN" \
  --output run/segmentation/early_brain.nii.gz
mri_synthseg --i run/segmentation/early_brain.nii.gz --o run/segmentation/synthseg.nii.gz \
  --robust --cpu --threads 4 --noaddctab --qc run/segmentation/synthqc.csv
python "$REGIONS/anatomical_regions.py" measure --magnitude "$MAG" --brain "$BRAIN" \
  --segmentation run/segmentation/synthseg.nii.gz --qc run/segmentation/synthqc.csv \
  --network run/acquired-network --output run/regional-rebuilt
```

The published run used FreeSurfer’s official script at commit `621781f8fcc9e2d4a3cd07efbebc67358d2576e3`, TensorFlow-macos 2.15.0, Keras 2.15.0, NumPy 1.26.4, NiBabel 5.2.1, SciPy 1.13.1 and Surfa 0.6.3 for inference. SHA-256 for `synthseg_robust_2.0.h5` was `7bc30bf5c3d204f20c4a6cb5a283aedbcab6af1de927cda783f59b67d19cb01c`, and for `synthseg_qc_2.0.h5` was `fb92e37daa0842bdd8a03bc06a3b36b0d38810e31c714659cedd09119c0abfb7`. The model files are distributed by FreeSurfer. [Pinned inference script](https://github.com/freesurfer/freesurfer/blob/621781f8fcc9e2d4a3cd07efbebc67358d2576e3/mri_synthseg/mri_synthseg) · [Official usage guide](https://surfer.nmr.mgh.harvard.edu/fswiki/SynthSeg)

## Credits

The acquired MRI is from Kwok-Shing Chan, José P. Marques, Pascal Spincemaille and Yi Wang, QSM Consensus example data v0.2.1, Zenodo, December 10, 2022. Adaptations by Fardin Sk Mehr include brain masking, selection of the first echo, SynthSeg-derived deep-gray labels, model-based regional measurements and the cropped displays. The MRI-derived label map and figures here are shared under the dataset’s CC BY 4.0 license. The upstream networks and their authors retain their own licenses. [Dataset and authors](https://doi.org/10.5281/zenodo.7795492) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

Billot and colleagues describe contrast-agnostic segmentation, the robust model and its automated QC. The χ-sepnet paper describes susceptibility source estimation. These papers describe the methods used to calculate the results for this public example. [Original SynthSeg paper](https://doi.org/10.1016/j.media.2023.102789) · [Robust segmentation and QC](https://doi.org/10.1073/pnas.2216399120) · [χ-sepnet](https://doi.org/10.1002/hbm.70136)
