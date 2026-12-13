# The selected cortical composite on an acquired GRE scan

The repository defines a bilateral composite from **40 Desikan–Killiany parcels**. We ran FreeSurfer SynthSeg-robust 2.0 with cortical parcellation on the full, brain-masked **5.25 ms magnitude echo** of the public 1 mm Siemens GRE scan. All 40 label IDs were present. The overlays show the exact selection from the repository’s atlas lookup on that acquisition. Uncolored cortex includes parcels outside this selection. [Region definitions](../../../../atlas_regions.py) · [Desikan et al., original atlas](https://doi.org/10.1016/j.neuroimage.2006.01.021)

![Six native-space views of the acquired GRE. Orange frontal and blue parietal parcels appear anteriorly and posteriorly, green temporal parcels laterally, and the pink cingulate follows the medial arch in the parasagittal view.](cortical-groups.png)

Three axial levels, two coronal levels and a parasagittal section show the spatial extent. L/R, A/P and S/I mark anatomical left/right, anterior/posterior and superior/inferior. The colored areas merge adjacent parcels within each group. The NIfTI retains each original FreeSurfer ID in the native GRE grid and sets unselected voxels to zero. [Download the 40-label NIfTI](selected-cortical-labels.nii.gz)

## How much cortex has usable susceptibility estimates?

Full-volume parcellation selected **416,473 voxels**. The slab used for the accompanying χ-sepnet run contained 299,940 of those voxels. Intersecting the selected labels, the archived brain mask and the valid inference support yielded **286,541 usable voxels (68.802%)**. Coverage is spatially uneven. Only 12.7% of the left caudal middle frontal parcel is usable, compared with 98.4% of left pars triangularis. The table summarizes susceptibility in the sampled cortex of this one scan. [All 40 parcel coverages](parcel-coverage.csv)

| Bilateral selection | Parcels | Full voxels | Usable voxels | Coverage | Median para (ppm) | Median dia magnitude (ppm) | Median net (ppm) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Frontal | 18 | 175,133 | 99,902 | 57.04% | 0.01536 | 0.01740 | −0.00252 |
| Cingulate | 8 | 25,272 | 22,147 | 87.64% | 0.01416 | 0.01769 | −0.00460 |
| Parietal | 8 | 127,026 | 102,215 | 80.47% | 0.01562 | 0.01485 | +0.00053 |
| Temporal | 6 | 89,042 | 62,277 | 69.94% | 0.01405 | 0.01661 | −0.00221 |
| Composite | 40 | 416,473 | 286,541 | 68.80% | 0.01510 | 0.01636 | −0.00145 |

Each 1 mm³ usable voxel receives equal weight. The diamagnetic column is the model’s nonnegative magnitude. The net column takes the median of the signed voxel-wise differences (paramagnetic minus diamagnetic magnitude). The composite row pools all usable masked voxels across the four groups. Each CSV coverage percentage uses the full label as its denominator. The CSV also reports how many voxels lie inside the brain mask and inside the rectangular slab before support filtering. [Full-precision group measurements](group-coverage.csv) · [Acquired susceptibility inference](../../README.md)

## Interpreting the boundaries

SynthSeg used the magnitude image alone to place these parcels. This GRE has substantial intensity variation and limited grey–white contrast in places. The six displayed sections provide a visual check on gross anatomy and hemisphere assignment. Automated QC estimates were **0.7042 for general grey matter** and **0.8356 for general white matter**. These scores apply to tissue classes. No independent human parcel labels were available to measure boundary accuracy. Of the 416,473 selected voxels, 52 fell outside the archived brain mask and were excluded from usable coverage. Regional estimates inherit cortical boundary uncertainty, partial-volume effects and limited slab coverage. [QC values, source hashes and slab bounds](coverage-provenance.json) · [SynthSeg segmentation and QC](https://doi.org/10.1073/pnas.2216399120)

## Reproduce the parcellation and measurements

From the repository root, obtain the public QSM example and run the acquired-data workflow to create `run/acquired-network`. Use a FreeSurfer installation supporting SynthSeg’s `--robust --parc --qc` options with its matching parcellation, robust and QC models. The pinned parcellation weight `synthseg_parc_2.0.h5` has SHA-256 `83bb1de76fb6f173c6dacacd433f81209fc6abb1dbc179a930ec06ecabbeb684`. The example used a CPU with four threads. [Official SynthSeg usage](https://surfer.nmr.mgh.harvard.edu/fswiki/SynthSeg) · [Pinned FreeSurfer implementation](https://github.com/freesurfer/freesurfer/blob/621781f8fcc9e2d4a3cd07efbebc67358d2576e3/mri_synthseg/mri_synthseg) · [Matching lookup table](https://github.com/freesurfer/freesurfer/blob/621781f8fcc9e2d4a3cd07efbebc67358d2576e3/distribution/FreeSurferColorLUT.txt)

```sh
REGIONS=walkthrough/scanner-network/regions
GRE=QSM_Consensus_Paper_Example_Data_Result_Code/derivatives/SEPIA/SIEMENS/Monopolar/GRE
MAG="$GRE/sub-001_ses-SIEMENS_acq-Monopolar_part-mag_GRE.nii.gz"
BRAIN="$GRE/Pipeline_FANSI/sub-001_ses-SIEMENS_acq-Monopolar_mask_brain.nii.gz"
LUT="$FREESURFER_HOME/FreeSurferColorLUT.txt"
mkdir -p run/cortical-seg
python -m pip install numpy scipy nibabel matplotlib
python "$REGIONS/anatomical_regions.py" prepare --magnitude "$MAG" --brain "$BRAIN" \
  --output run/cortical-seg/echo1.nii.gz
mri_synthseg --i run/cortical-seg/echo1.nii.gz --o run/cortical-seg/parc.nii.gz \
  --robust --parc --cpu --threads 4 --noaddctab --qc run/cortical-seg/qc.csv
python "$REGIONS/cortical/measure.py" --magnitude "$MAG" --brain "$BRAIN" \
  --parcellation run/cortical-seg/parc.nii.gz --lut "$LUT" --qc run/cortical-seg/qc.csv \
  --network run/acquired-network --output run/cortical-results
```

To regenerate the image and tables directly from the distributed derivative, pass `$REGIONS/cortical/selected-cortical-labels.nii.gz` as `--parcellation` to the last command and omit `--qc` if a fresh QC CSV is unavailable. The script checks registration, all 40 IDs, hemisphere order, valid support, source signs, and the voxel-wise signed difference. [Measurement script](measure.py)

## Credit

Kwok-Shing Chan, José P. Marques, Pascal Spincemaille and Yi Wang published the original QSM Consensus example data, v0.2.1. Fardin Sk Mehr adapted the data by masking the first magnitude echo, applying SynthSeg parcellation, selecting the study’s parcels, measuring coverage and rendering the overlays. The MRI-derived NIfTI and figure are shared under CC BY 4.0. [Dataset](https://doi.org/10.5281/zenodo.7795492) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Original SynthSeg paper](https://doi.org/10.1016/j.media.2023.102789)
