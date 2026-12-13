# Running χ-sepnet on the phantom

The top row shows the susceptibility values assigned to the three inserts. The bottom row shows the output of an actual **χ-sepnet-R2\*** inference run on the simulated GRE data. The model receives an estimated local field, an R2\* map and a support mask. The known source maps are used only to evaluate its output. Colors use the same limits within each column.

![Central slice through phantom inserts A, B and C. Top row shows the assigned paramagnetic, diamagnetic magnitude and net susceptibility. Bottom row shows the corresponding network predictions, including underestimated components in B and C.](network-comparison.png)

## Reading insert B

Across the 4,129 voxels in insert B, the assigned means were 78.0 ppb paramagnetic and 76.0 ppb diamagnetic magnitude. The network returned 38.8 and 41.0 ppb. The **net** changed from +2.0 to −2.2 ppb even though the individual components were underestimated by about 39 and 35 ppb. Judging this example by net susceptibility alone would hide most of the component error. A model trained on brain images may behave differently on a geometric phantom. These errors describe this one constructed input. [All regional means, biases and errors](network-metrics.csv)

The model route uses QSMnetME to estimate tissue susceptibility and R2PRIMEnet to estimate the reversible relaxation contribution from R2\*. χ-sepnet uses the resulting channels and the local field to estimate the two sources. Diamagnetic values in this package are positive magnitudes. The figure uses parts per billion, with $1\;\mathrm{ppm}=1000\;\mathrm{ppb}$. [Kim et al., *Human Brain Mapping*, 2025](https://doi.org/10.1002/hbm.70136)

$$
\chi_{\rm net}=\chi_{\rm para}-|\chi_{\rm dia}|,\qquad
\mathrm{MAE}=\frac{1}{N}\sum_{i=1}^{N}|\hat\chi_i-\chi_i|.
$$

## Reproduce the inference

Run these commands from the repository root with Python and the walkthrough plotting dependencies. Obtain the three ONNX files and the normalization file through the authors' χ-separation toolbox. Set `CHISEP_MODELS` to their directory and `CHISEP_ROUTE` to the pinned QSM-CI route below. The recorded hashes identify the exact software, weights and numerical inputs used for this figure. [Authors' toolbox](https://github.com/SNU-LIST/chi-separation) · [QSM-CI route at the matching commit](https://github.com/QSMxT/QSM-CI/blob/d43555925c8e957717e0cfdeaa81a5ac4dca4735/algorithms/chisepnet/chisep_route.py) · [Run provenance](inference-provenance.json)

```sh
python -m pip install -r requirements.txt matplotlib onnx onnxruntime
python walkthrough/make_walkthrough.py --output-dir run/phantom --save-volumes
python external.py separate \
  --localfield run/phantom/volumes/localfield_ppm.nii.gz \
  --r2star run/phantom/volumes/r2star_per_s.nii.gz \
  --mask run/phantom/volumes/support.nii.gz \
  --center-hz 127732440 --b0-dir-voxel 0 0 1 --threads 3 \
  --route "$CHISEP_ROUTE" --models "$CHISEP_MODELS" --output run/network
python walkthrough/network/plot_inference.py run/phantom/volumes run/network run/comparison
```

The script writes the central-slice comparison, the full 3-D regional statistics and the inference record to `run/comparison`. [Back to the QSM walkthrough](../README.md)
