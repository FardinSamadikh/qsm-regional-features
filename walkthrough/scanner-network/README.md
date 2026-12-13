# χ-sepnet source estimates from an acquired 3 T GRE scan

These figures follow **one real axial slice** from the Siemens monopolar acquisition in the public QSM consensus dataset. The first two panels show the published local field and our five-echo R₂* fit. The other four show outputs of the executed χ-sepnet-R2* route. The model runs on 3D slabs. The figures and measurements describe native slice 68 only. [See the original measured echoes and published FANSI reconstruction](../scanner/README.md) · [Versioned source dataset](https://doi.org/10.5281/zenodo.7795492)

![Six aligned views of one acquired brain slice show the published local field in Hz, magnitude-derived R2-star, QSMnetME's bulk estimate, and predicted paramagnetic, diamagnetic-magnitude and signed difference maps. The same brain and fit-eligibility mask applies to each panel.](acquired-sources.png)

## Prepare the inputs

- **Geometry and echo times.** The supplied SEPIA header records a 176 × 256 × 144 volume at 1 mm isotropic resolution, a 3 T setting, a center frequency of **123,261,000 Hz**, and B₀ along the third voxel axis, **[0, 0, 1]**. The native affine is RAS+ with axes aligned to scanner coordinates. The five magnitude echoes were acquired at 5.25, 11.08, 16.91, 22.74 and 28.57 ms. [SEPIA header convention](https://sepia-documentation.readthedocs.io/en/latest/getting_started/Sepia-header.html) · [Acquisition and consensus recommendations](https://doi.org/10.1002/mrm.30006)
- **Local field.** The consensus authors produced the tissue field with ROMEO and V-SHARP in SEPIA v1.2.2.4. Their archived config has `isInvert = 0`. SEPIA stores this field in Hz. We keep its supplied sign, divide by 123.261 Hz/ppm when staging the repository adapter’s ppm NIfTI, and allow the adapter to convert back to Hz for the model. As an independent sign check, a scalar-dipole forward projection of the published brain-referenced FANSI map correlates **+0.943** with the supplied local field across 855,289 eligible voxels after four iterations of binary erosion. Mask boundaries, regularization and referencing affect this check. The FANSI map is used only for that check. QSMnetME derives its own susceptibility channel from the local field. [SEPIA native field units](https://sepia-documentation.readthedocs.io/en/latest/gui/QSM-standalone.html) · [SEPIA software paper](https://doi.org/10.1016/j.neuroimage.2020.117611)
- **Relaxation and support.** We fit $\log M(t)=a-R_2^*t$ across all five positive magnitude echoes in each voxel, with echo time in seconds and a free intercept. This specific example uses an unweighted log-linear fit. The research workflow's preprocessing used ARLO. We retain voxels inside both published masks with finite positive magnitudes, finite local field and a finite, nonnegative fitted R₂*. Black voids in the panels include rejected voxels. On the displayed slice, **17,319 of 18,288** published inversion-mask voxels satisfy these criteria (94.7%). The entire released inversion mask has 1,591,599 voxels and 1,521,958 meet input QC before selecting a slab.
- **Model.** The external QSMnetME network predicts a bulk susceptibility channel, R2PRIMEnet estimates R₂′ from the measured R₂*, and χ-sepnet predicts nonnegative paramagnetic susceptibility and diamagnetic magnitude. The signed source difference is paramagnetic minus diamagnetic magnitude. We used the official weights with the pinned QSM-CI Python route, its normalization file and $D_r=114$ s⁻¹/ppm. One ppm equals 1,000 ppb. [Kim et al., χ-sepnet](https://doi.org/10.1002/hbm.70136) · [Authors' toolbox](https://github.com/SNU-LIST/chi-separation) · [Exact QSM-CI route](https://github.com/QSMxT/QSM-CI/blob/d43555925c8e957717e0cfdeaa81a5ac4dca4735/algorithms/chisepnet/chisep_route.py)

## Measure two native-slice windows

![Two fixed circular sampling windows overlaid on the native R2-star map. Window 1 averages −12.4 ppb net, and window 2 averages +7.9 ppb net. Each contains 253 eligible voxels.](sampling-windows.png)

The two colored circles are **geometric measurement windows** drawn on an acquired slice. In zero-based native voxel coordinates W1 is centered at (62, 116, 68), W2 at (110, 116, 68). Each includes the 2D voxel centers within a 9-voxel (9 mm) in-plane radius. Both contain 253 eligible voxels out of 253 possible. These circles use no anatomical names or atlas registration. The separate synthetic walkthrough demonstrates full-volume extraction with an atlas. [2D window definitions and measured means](sampling-windows.csv) · [3D atlas extraction and coverage](../README.md#5-check-registration-support-and-regional-means)

| Native sampling window | Paramagnetic (ppb) | Diamagnetic magnitude (ppb) | Signed difference (ppb) |
| --- | ---: | ---: | ---: |
| W1 | 28.1 | 40.5 | −12.4 |
| W2 | 40.0 | 32.1 | +7.9 |

Across all 17,319 eligible slice voxels, the median estimated paramagnetic and diamagnetic magnitudes are **21.72** and **21.39 ppb**. The median voxelwise signed difference is **−0.04 ppb**. The median of differences can differ from the difference of medians. The QSMnetME bulk channel has a median of **−0.29 ppb**. Each map has its own spatial distribution and these measurements have no independent tissue-composition ground truth. [Slice distribution table](slice-values.csv)

## Check sensitivity to through-plane context

![Paired maps of the absolute difference in paramagnetic and diamagnetic predictions between 64- and 48-slice inputs. Both use a 0 to 8 ppb color scale and show localized patches of greater sensitivity on slice 68.](context-sensitivity.png)

Both inference runs retain the full eligible in-plane brain. Their native x and y bounds are [0, 176) and [24, 216). The wider slab spans **z = [36, 100)** with 1,001,902 eligible 3D voxels. The repeat spans **z = [44, 92)** with 774,877. Square brackets include the lower bound and parentheses exclude the upper bound. The displayed slice is at least 31 voxel centers from the wider slab’s two z boundaries and at least 23 from the narrower slab’s. Inference is restricted to these slabs to control memory use. Both runs receive exactly the same eligible mask and measured values on slice 68.

At that slice, the mean absolute difference between the two runs is **1.31 ppb** for the paramagnetic prediction and **1.25 ppb** for diamagnetic magnitude. The corresponding 95th percentiles are **3.86** and **3.62 ppb**. Local differences reach approximately 41 ppb. This comparison measures sensitivity to the selected field of view. A full-volume inference or independent ground truth would answer a different question. [Context sensitivity by map](slab-sensitivity.csv) · [Acquisition, software, model and input hashes](provenance.json)

## Reproduce the inference and figures

Start at the repository root with the v0.2.1 **Data_Result_Code** archive or the same extracted files used in the scanner supplement. The run script locates the same eight members through that supplement's reader. It uses the header, five-echo magnitude, local field, published FANSI map and two masks for this analysis. Obtain the authors' matching model files and set `CHISEP_MODELS` to their directory. Set `CHISEP_ROUTE` to the pinned QSM-CI `chisep_route.py`. The model and its normalization file are external dependencies. The example uses CPU ONNX Runtime and two inference threads. [Archive download and file paths](../scanner/README.md#reproduce-these-displays) · [Recorded model SHA-256 hashes](provenance.json)

```sh
python -m pip install -r walkthrough/requirements.txt onnx onnxruntime
python walkthrough/scanner-network/run.py QSM_Consensus_Paper_Example_Data_Result_Code_v0.2.1.zip \
  run/acquired-network --route "$CHISEP_ROUTE" --models "$CHISEP_MODELS" --threads 2
python walkthrough/scanner-network/render.py run/acquired-network run/acquired-figures
```

The inference script needs a fresh working directory and saves its prepared input NIfTIs and both native-space predictions there. The rendering command writes the three PNGs, three numerical CSVs and a provenance JSON. The working volumes and model files are kept separate from the published figures. [Input preparation and inference](run.py) · [Slice measurement and plotting](render.py)

## Data attribution

Original data and published local field and FANSI reconstruction by **Kwok-Shing Chan, José P. Marques, Pascal Spincemaille and Yi Wang**, *Recommended Implementation of Quantitative Susceptibility Mapping for Clinical Research in The Brain: A Consensus of the ISMRM Electro-Magnetic Tissue Properties Study Group*, v0.2.1. The dataset and this figure adaptation are provided under CC BY 4.0. Adaptations by Fardin Sk Mehr fit R₂*, select slabs, apply χ-sepnet to the measured data, mask and render one slice, and compute descriptive summaries and window measurements. The model authors retain the terms governing their software and weights. [Original dataset and license](https://zenodo.org/records/7795492) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
