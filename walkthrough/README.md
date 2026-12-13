# How seven GRE echoes become a regional susceptibility measurement

A region can contain sizeable opposing susceptibility sources and still look nearly neutral on a conventional QSM map. This experiment follows three labeled inserts through a synthetic 3 T gradient-echo acquisition, estimates their fields and susceptibility, then measures the same voxels across maps. Every figure uses numerical outputs from the included code. The registered phantom occupies a 96 × 96 × 80 grid with 1 mm isotropic voxels and a signal-producing bath around it.

The companion examples show the same steps on acquired GRE data and run the trained source-separation model. [Acquired 3 T GRE magnitude, phase and FANSI reconstruction](scanner/README.md) · [Acquired χ-sepnet source maps](scanner-network/README.md) · [Anatomical masks and regional measurements on the acquired MRI](scanner-network/regions/README.md) · [χ-sepnet inference on the synthetic phantom](network/README.md)

## 1. Read magnitude and phase at each echo

![Central axial phantom slice. At 4, 16 and 28 ms, the three inserts lose magnitude contrast at different rates and the phase bands pass across the image.](results/01-echoes.png)

At each voxel, the simulated scanner samples a complex signal at 4, 8, 12, 16, 20, 24 and 28 ms. The top row shows its magnitude. The bottom row displays its angle in the principal range of −π to +π radians. The first echo retains most of the signal. By 28 ms, the faster-decaying inserts are darker. The phase colors cycle as the underlying phase passes through ±π. The horizontal color scales match within each row.

The signal is $S(t)=M_0e^{-R_2^*t}e^{i(\phi_0+2\pi f_\mathrm{total}t)}+\epsilon(t)$. Echo time $t$ is in seconds, $f$ in Hz, $R_2^*$ in s⁻¹ and $\phi_0$ in radians. A positive frequency increases phase in this simulation. The script varies proton-density amplitude across the phantom, introduces a spatially varying initial phase, and adds Gaussian noise to the real and imaginary channels with a fixed random seed. A scanner's exported phase scaling, coil combination and readout polarity must be established from its acquisition. [Compare acquired magnitude and phase](scanner/README.md)

## 2. Fit the two echo slopes

![Insert B's magnitude samples follow an exponential decay. The wrapped phase jumps below zero after 16 ms, while the unwrapped samples continue along a straight line. An axial fitted R2-star map shows heterogeneous relaxation.](results/02-echo-fits.png)

Magnitude and phase answer different questions. At the center of B, the slope of log magnitude gives **R₂* = 33.70 s⁻¹**. The temporal slope of unwrapped phase divided by $2\pi$ gives a **total frequency of 27.78 Hz**. Both least-squares fits include a free intercept. These values describe one voxel. The map at right repeats the fit at every voxel.

Adjacent echoes are 4 ms apart. Temporal unwrapping is unambiguous for noiseless frequency magnitudes below 125 Hz in this model. The maximum assigned frequency magnitude across the grid is below 62 Hz. Temporal unwrapping would need additional constraints when successive echo phases can advance by more than π. Across the 175,679 tissue voxels here, the root-mean-square errors against the assigned frequency and R₂* are **0.024 Hz** and **0.152 s⁻¹**, respectively.

## 3. Remove the imposed background and invert the dipole field

![In a coronal section, subtracting a separate bath calibration from total frequency reveals opposite field lobes outside insert A. The inversion localizes the positive insert and underestimates its assigned susceptibility.](results/03-field-inversion.png)

**Read the top row from left to right.** The total frequency contains a smooth imposed background plus the field of the inserts and surrounding phantom tissue. The script simulates and fits a separate scan of a susceptibility-neutral bath in exactly the same background. Subtracting this fitted calibration leaves the local frequency, with **0.039 Hz RMS error** against the known simulated local frequency. The matched bath scan is a convenience of this experiment. The research pipeline estimates the background from the GRE data with methods such as LBV/variable-radius SMV in the selected QSMbox preset and V-SHARP in the source-separation preprocessing.

**Read the bottom row from left to right.** The assigned susceptibility creates a nonlocal field. Along the main-field direction, a field disturbance extends beyond the boundary of A. For $B_0$ along voxel +z, the scalar forward model uses $D(\mathbf{k})=1/3-k_z^2/|\mathbf{k}|^2$ with $D(0)=0$. The local field in ppm is $b=\mathcal{F}^{-1}\{D\,\mathcal{F}(\chi)\}$ for susceptibility $\chi$ in ppm. Multiplying $b$ by the center frequency in Hz and $10^{-6}$ gives the local frequency in Hz. Here the center frequency is 127,732,440 Hz. The simulation and inversion use the same periodic 3D grid and measure signal throughout the bath. [Wharton, Schäfer and Bowtell, dipole inversion and its ill-conditioning](https://doi.org/10.1002/mrm.22334)

The educational inversion solves a zero-order Tikhonov problem with $\lambda=0.08$. Each Fourier coefficient of the measured $b$ is multiplied by $D/(D^2+\lambda^2)$. This attenuates poorly determined frequencies around the dipole's zero cone. The script sets the mean susceptibility in a remote neutral-bath ROI to zero, since the DC coefficient does not determine an absolute susceptibility. The tissue-wide QSM RMS error is **4.83 ppb**, but A's mean falls from **+96.0 ppb assigned to +76.7 ppb reconstructed**. The error panel uses a narrower ±25 ppb scale to show where the inversion loses contrast. The research adapter calls QSMbox's multiscale dipole inversion (MSDI), a separate reconstruction algorithm. [Acosta-Cabronero et al., MSDI](https://doi.org/10.1016/j.neuroimage.2018.07.065) · [QSMbox implementation](https://gitlab.com/acostaj/QSMbox)

## 4. Separate opposing source contributions under explicit assumptions

![Top row gives assigned paramagnetic and diamagnetic magnitudes and their signed difference. Insert B is conspicuous in both source maps and nearly invisible on the signed map. Bottom row shows source estimates from the displayed two-equation model.](results/04-components.png)

Let $p\geq0$ denote the paramagnetic susceptibility and $d\geq0$ the **magnitude** of the diamagnetic susceptibility. The signed diamagnetic contribution is $-d$, and the net is $p-d$. A net of +2 ppb alone could represent 2 and 0 ppb, 78 and 76 ppb, or many other pairs. For B the phantom assigns the latter pair as its **full-region means**. Both maps vary from left to right, even though their difference stays fixed throughout B.

To make the second source of information inspectable, the phantom assigns a known uniform $R_2=16$ s⁻¹ and a common source relaxometric coefficient $D_r=114$ s⁻¹/ppm. It generates $R_2^*=R_2+D_r(p+d)$. The fitted decay therefore supplies a noisy sum estimate $s=\max(0,(R_2^*-R_2)/D_r)$. Given the reconstructed signed net $n$, the script restricts $n$ to $[-s,s]$ and solves $p=(s+n)/2$ and $d=(s-n)/2$ inside the phantom. The lower row shows those estimates. The tissue-wide source RMS errors are **2.50 ppb** for $p$ and **2.51 ppb** for $d$. The same assumed relaxation law generates and estimates the data, so these errors measure this controlled example. Biological tissue requires independent relaxation information, calibration or learned assumptions. [Shin et al., susceptibility and transverse-relaxation model](https://doi.org/10.1016/j.neuroimage.2021.118371)

| Method | Additional information and output |
| --- | --- |
| Two-equation teaching fit shown above | Uses the assigned uniform R₂ and shared coefficient with Tikhonov QSM. Gives two positive source magnitudes and their signed difference. |
| Research χ-sepnet-R2* route | Receives a local field, R₂* and support. QSMnetME estimates QSM, R2PRIMEnet estimates R₂′ and χ-sepnet predicts the two source magnitudes. The adapter records the external model hashes. [Run on this phantom](network/README.md) · [Kim et al., original paper](https://doi.org/10.1002/hbm.70136) · [Authors' implementation](https://github.com/SNU-LIST/chi_sepnet) |
| Independent DECOMPOSE-QSM v0.6.6 branch | Fits a multi-pool model from **echo-specific** magnitude and QSM series. Its adapter preserves the native PCS/DCS signs and grouping settings. Its outputs do not supply the source maps above. [Illustrated DECOMPOSE inputs and MATLAB pre-fit check](decompose/README.md) · [Repository adapter and sample benchmark](../README.md#separate-decompose-qsm-v066-experiment) · [Chen et al., original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8720043/) |

## 5. Check registration, support and regional means

![Atlas labels A, B and C on the simulated geometry. The intersection of the two coverage masks excludes the right side of B. A and C retain 100 percent coverage while B retains 66.7 percent.](results/05-regional-coverage.png)

The synthetic labels and maps already share an affine and a 1 mm grid. For an anatomical atlas, first register the acquisition to the anatomical reference, resample continuous maps with continuous interpolation and categorical labels with nearest-neighbor interpolation, and inspect the overlay. The extractor checks matching geometry, finite values and sign conventions. A matching affine alone cannot detect a misregistered atlas.

The numerator counts atlas voxels retained by the tissue mask, QSM mask and source-separation mask together. The denominator counts the full atlas label. One designed mask removes an inferior rim, and the other removes the high-x side of B. All values below are means on the same retained voxels, measured by the repository's regional extractor. The research CSV reports ppm. The figures and table use ppb, where 1 ppm = 1,000 ppb.

| Insert | Shared / atlas voxels | Coverage | Paramagnetic estimate (ppb) | Diamagnetic magnitude estimate (ppb) | Conventional QSM (ppb) | QC flag |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| A | 3,743 / 3,743 | 100% | 105.4 | 28.6 | +76.7 | Pass |
| B | 2,754 / 4,129 | 66.7% | 70.2 | 68.7 | +1.5 | Review |
| C | 4,487 / 4,487 | 100% | 29.6 | 77.4 | −47.8 | Pass |

B's estimated mean paramagnetic source is **77.8 ppb over its full label** and **70.2 ppb over shared support**. The missing voxels come from the high-value side of B. Its assigned net remains +2.0 ppb in either mask. An apparently stable net can conceal a change in which source-rich voxels were measured. The example's review flag combines at least 90% regional coverage with at least 100 retained voxels. [Measured regional CSV](results/regional.csv) · [Full and shared means and fit errors](results/metrics.json) · [QC report and input hashes](results/qc.json)

## Reproduce the figures and table

From the repository root, run:

```sh
python -m pip install -r walkthrough/requirements.txt
python walkthrough/make_walkthrough.py --output-dir walkthrough/results
python -m unittest discover -s walkthrough -p 'test_*.py'
```

The five PNG panels, CSV and JSON files use a fixed random seed. To keep the scalar maps and the regional manifest for inspection, supply a fresh output directory and add `--save-volumes`. The generator writes compressed NIfTI volumes with a common RAS+ affine into `OUTPUT/volumes/`. Run `python regional.py OUTPUT/volumes/bundle.json OUTPUT/reextracted` to repeat the regional step independently. The optional volumes include the magnitude and wrapped phase stacks, echo times in seconds, fitted total and calibration fields in Hz, local field in ppm, R₂* in s⁻¹, susceptibility inputs in ppm and atlas labels. The phase NIfTI uses radians and a simulated monopolar readout. The Siemens signed-integer bipolar preset in the research adapter expects a different acquisition representation. Axial and coronal panels show individual slices of 3D arrays. Metrics and regional statistics use the full 3D volume.

A local verification run using Python 3.12.14, NumPy 2.5.5, NiBabel 5.5.0 and Matplotlib 3.11.2 regenerated all five figures and optional NIfTIs in about two seconds with a warm font cache. Timings depend on hardware and environment. The image generator requires NumPy, NiBabel and Matplotlib. The project base requirements also include SciPy. The phantom simulation, ordinary least-squares echo fits, Tikhonov inversion, two-equation decomposition, five figures, tests and regional extraction run offline. Figures here use no patient data. [Signal, dipole and source equations in Python](phantom.py) · [Reproduction script](make_walkthrough.py) · [Regional extractor](../regional.py)
