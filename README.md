# TEM Size Lab

**Imaging Conditions and the Reliability of Automated TEM Nanoparticle Size Measurements**  
Zihang Sun | Department of Chemistry, University of Southern California  
MASC 534, Fall 2026 | Software configuration v1.1.0 | Documentation: 8 December 2026

## I. Abstract / Overview

TEM Size Lab is a MATLAB application for investigating how image formation affects automated nanoparticle size measurements. A known population of spheres, prolate ellipsoids, round-ended rods, or hexagonal plates is converted into a thickness map, exponential bright-field transmission, a blurred and pixel-integrated image, and Poisson electron counts. An adaptation of the supplied TEM analysis pipeline then segments the image without access to particle truth. Measured sizes and detection outcomes are compared with continuous geometric reference values. Available MATLAB records report 12 baseline and 7 morphology validation checks passed. An analytical threshold benchmark predicts a measured diameter of 6.63481 nm for a 7 nm sphere; the implemented benchmark returns 6.63061 nm. This demonstrates that a reproducible automated measurement can retain systematic size bias. The application supports dose-pixel-size scans to find conditions meeting explicit accuracy and detection criteria. A complete performance scan has not yet been reported, so no optimal imaging condition is claimed here.

## II. Introduction: Physical Background

### A. Scientific question and measured quantities

TEM size analysis depends on both the specimen and the definition of its image boundary. The NIST TEM sizing protocol treats the measurement as a projected size and discusses imaging and preparation factors that affect it [1]. This project asks: **For a fixed particle population and analysis procedure, which combinations of electron dose, pixel size, and effective image blur provide reliable size measurements?**

The primary quantity is the area-equivalent circular diameter, with supplementary maximum and minimum Feret diameters:

**Equation (1)**

```math
d_A = 2\sqrt{\frac{A}{\pi}}, \qquad
r_F = \frac{F_{\max}}{F_{\min}}.
```

Here, $`A`$ is projected area in nm<sup>2</sup>; $`d_A`$, $`F_{\max}`$, and $`F_{\min}`$ are in nm; and $`r_F`$ is dimensionless. Feret diameters describe the maximum and minimum distances between parallel supporting lines. A sphere has $`d_A=F_{\max}=F_{\min}`$ equal to its geometric diameter. Other shapes require separate area and caliper measurements. The equivalent-ellipse axes returned by `regionprops` are based on second moments and should not be interpreted as physical rod length and width [2].

### B. Particle populations and morphology

Each generated sample contains one morphology. Diameters are monodisperse or lognormally distributed. For an arithmetic mean diameter $`m`$ and coefficient of variation $`c_v`$, the lognormal parameters are

**Equation (2)**

```math
\begin{aligned}
s_{\ln}^{2} &= \ln(1+c_v^2), \\
m_{\ln} &= \ln\!\left(\frac{m}{d_0}\right)-\frac{s_{\ln}^{2}}{2}, \\
d_A &= d_0\exp(m_{\ln}+s_{\ln}Z), \qquad Z\sim\mathcal{N}(0,1).
\end{aligned}
```

where $`d_0=1`$ nm makes the logarithm dimensionless. The realized finite sample need not have exactly the requested mean or CV. Particles are placed without overlap using conservative enclosing circles and a prescribed gap. An impossible packing raises an error; it does not silently discard particles.

**Table I. Analytic geometries at a specified area-equivalent diameter $`d_A`$.** Set $`A=\pi d_A^2/4`$. Coordinates $`(u,v)`$ are measured from the particle center in its rotated in-plane frame. The parameter $`\eta\geq1`$ is the projected length-to-width ratio for ellipsoids and rods; $`\tau`$ is plate thickness divided by $`d_A`$. All lengths are in nm.

| Solid and orientation | Dimensions determined by $`d_A`$ | Beam-direction thickness $`t(u,v)`$ | Volume; true Feret dimensions |
| :--- | :--- | :--- | :--- |
| Sphere | $`R=d_A/2`$ | $`2\sqrt{\max(0,R^2-u^2-v^2)}`$ | $`4\pi R^3/3`$; $`F_{\max}=F_{\min}=2R`$ |
| Prolate ellipsoid; long axis in image plane | $`a=d_A\sqrt{\eta}/2`$; $`b=c=d_A/(2\sqrt{\eta})`$ | $`2c\sqrt{\max(0,1-u^2/a^2-v^2/b^2)}`$ | $`4\pi abc/3`$; $`F_{\max}=2a`$, $`F_{\min}=2b`$ |
| Spherocylinder; long axis in image plane | $`r=\sqrt{A/[\pi+4(\eta-1)]}`$; straight half-length $`s=r(\eta-1)`$ | $`2\sqrt{\max(0,r^2-v^2-[\max(\lvert u\rvert-s,0)]^2)}`$ | $`2\pi r^2s+4\pi r^3/3`$; $`F_{\max}=2(s+r)`$, $`F_{\min}=2r`$ |
| Regular hexagonal prism; face-on | Circumradius $`R_h=\sqrt{2A/(3\sqrt3)}`$; thickness $`H=\tau d_A`$ | $`H`$ inside the hexagon; zero outside | $`AH`$; $`F_{\max}=2R_h`$, $`F_{\min}=\sqrt3R_h`$ |

The hexagon interior satisfies $`\lvert v\rvert\leq\sqrt3R_h/2`$ and $`\lvert u\rvert+\lvert v\rvert/\sqrt3\leq R_h`$. In-plane orientations can be fixed or random. Out-of-plane tilt is not modeled. Equal $`d_A`$ fixes projected area, but does **not** fix particle volume or central thickness; consequently, equal-area shapes can produce different contrast.

![Four equal-area morphologies and their noiseless transmission](docs/scientific/figures/figure_1_morphologies.png)

**FIG. 1.** Noiseless forward-model images of particles with $`d_A=7`$ nm and equal projected area, 38.4845 nm<sup>2</sup>. Ellipsoid and rod aspect ratios are 3; plate thickness is 1.4 nm. In-plane angles are 0, 37, 71, and 23 degrees, respectively. Parameters: $`\mu=0.10`$ nm<sup>-1</sup>, $`T_b=0.9`$, $`\sigma_b=0.27`$ nm, $`p=0.2`$ nm, and supersampling $`q=4`$. Images come from the independent numerical fixture used in the MATLAB comparison; the common grayscale represents transmission. These are forward-model examples, not segmented MATLAB results. Original figure generated for this project.

### C. Effective bright-field image formation

For a uniform material, thickness is converted into transmission by

**Equation (3)**

```math
T(x,y)=T_b\exp[-\mu t(x,y)].
```

$`T`$ and $`T_b`$ are dimensionless transmitted fractions relative to incident electrons, and $`\mu`$ is an effective attenuation coefficient in nm<sup>-1</sup>. Scattering-contrast thickness measurements support an exponential approximation under appropriate conditions [3]. In this application, $`\mu`$ represents removal of electrons from the modeled bright-field signal; it is not an absorption-only coefficient or a calibrated universal material constant. The default value is illustrative.

A normalized Gaussian intensity point-spread function (PSF) represents effective blur, followed by pixel-area averaging:

**Equation (4)**

```math
\begin{aligned}
G_{\sigma_b}(x,y) &= \frac{\exp[-(x^2+y^2)/(2\sigma_b^2)]}{2\pi\sigma_b^2}, \\
\bar{T}_{ij} &= \frac{1}{p^2}\int_{\text{pixel }ij}(G_{\sigma_b}*T)(x,y)\,\mathrm{d}x\,\mathrm{d}y.
\end{aligned}
```

The blur width $`\sigma_b`$ and pixel size $`p`$ are in nm. When $`\sigma_b=0`$, the convolution is omitted. The numerical implementation samples thickness at subpixel midpoints with spacing $`p/q`$, blurs transmission with a kernel truncated at approximately four standard deviations, and averages each $`q\times q`$ block. Outside the simulated field, the blur uses the uniform background $`T_b`$.

Incident electron dose $`D_e`$ is the number of incident electrons per specimen area, in electrons/nm<sup>2</sup>. It is converted into the expected transmitted count in a pixel by

**Equation (5)**

```math
\lambda_{ij}=D_e p^2\bar{T}_{ij}, \qquad
N_{ij}\sim\operatorname{Poisson}(\lambda_{ij}).
```

Counts in different pixels are sampled independently. The image supplied to the analysis is

**Equation (6)**

```math
\begin{aligned}
I_{ij} &= \frac{N_{ij}}{D_e p^2}, \\
\mathbb{E}[I_{ij}] &= \bar{T}_{ij}, \\
\operatorname{Var}(I_{ij}) &= \frac{\bar{T}_{ij}}{D_e p^2}.
\end{aligned}
```

Thus, reducing pixel size improves spatial sampling but decreases electrons per pixel at fixed area dose. For example, $`D_e=2000`$ electrons/nm<sup>2</sup>, $`p=0.2`$ nm, and $`\bar T=0.7`$ give 56 expected electrons per pixel. Also, 1 electron/angstrom<sup>2</sup> equals 100 electrons/nm<sup>2</sup>. Real detector modulation transfer and detective quantum efficiency can alter this ideal relationship [4]; these effects are not included here.

This is an effective mass-thickness/amplitude-contrast model. It does not calculate coherent propagation, diffraction contrast, a contrast-transfer function, accelerating-voltage dependence, or defocus. The blur control must therefore be interpreted as an effective spatial width, not a microscope defocus setting.

### D. An analytical size-bias benchmark

Even a noise-free sphere does not necessarily produce its full geometric diameter after thresholding. For radius $`R`$, relative contrast is $`C(r)=1-\exp[-2\mu\sqrt{R^2-r^2}]`$. A fixed contrast cutoff $`C_*`$ selects a minimum thickness and an apparent diameter:

**Equation (7)**

```math
\begin{aligned}
t_* &= -\frac{\ln(1-C_*)}{\mu}, \\
d_{\mathrm{threshold}} &= 2\sqrt{R^2-(t_*/2)^2}, \qquad 0<t_*<2R.
\end{aligned}
```

The measured boundary lies inside the true projected boundary because the sphere becomes thinner toward its edge. If the cutoff exceeds the central contrast, no finite-area particle is detected. Equation (7) applies to an isolated sphere with no blur or noise and with morphology and watershed disabled. It is a controlled benchmark, not a prediction for the default contrast-enhanced Otsu workflow.

## III. Methods: Product Description and Instructions

### A. Installation and launch

Use MATLAB R2021a or newer with **Image Processing Toolbox** and **Statistics and Machine Learning Toolbox**. The latter provides Poisson sampling. The optional CNN also requires Deep Learning Toolbox and the original `netUpdated.mat`; neither is needed for the main size-analysis experiment. Python is only used for independent checks and documentation figures.

Place the project in a writable folder and set MATLAB's Current Folder to the directory containing `defaultConfig.m`. Run:

```matlab
checkEnvironment
addpath('tests')
runValidation
runMorphologyValidation
TEMAnalysisApp
```

The app requires a graphical MATLAB desktop. `result = runDemo;` runs a noninteractive demonstration and exports its results. Validation reports are written to `outputs/matlab_validation.csv` and `outputs/morphology_validation.csv`. A failed assertion should be investigated before using a scan as scientific evidence.

### B. Inputs and interactive operation

**Table II. Principal default inputs in `defaultConfig.m`.** These values define a reproducible illustrative experiment, not calibrated settings for a specific TEM or material.

| Group | Input and units | Default |
| :--- | :--- | :--- |
| Population | Count; mean $`d_A`$ (nm); arithmetic CV | 60; 7; 0.15 |
| Distribution and shape | Distribution; morphology | Lognormal; sphere |
| Shape controls | Ellipsoid/rod $`\eta`$; plate $`\tau`$ | 2.5; 0.3, used only for the relevant shape |
| Geometry | Square field width; gap; edge margin (nm) | 160; 3; 8 |
| Orientation | In-plane angle | Random; fixed-angle option available |
| Image sampling | Pixel size $`p`$ (nm/pixel); supersampling $`q`$ | 0.2; 4 |
| Signal | $`D_e`$ (electrons/nm<sup>2</sup>); $`\mu`$ (nm<sup>-1</sup>); $`T_b`$ | 2000; 0.10; 0.9 |
| Blur | Gaussian width $`\sigma_b`$ (nm) | 0.25 |
| Randomness | Sample seed; single-image noise seed | 42; 101 |
| Analysis | Median width; morphology radius; h-min suppression (nm) | 1.0; 0.35; 0.25 |
| Area filter | Minimum retained component area (nm<sup>2</sup>) | 3 |

In **Simulation**, choose the sample settings and click **Generate**. Keep **Lock current sample** selected when comparing imaging conditions. Change dose, pixel size, attenuation, background transmission, or blur, then click **Simulate & analyze**. The field width must be an integer multiple of pixel size; the supersampled image must remain within the configured 25-million-pixel limit.

The results show simulated intensity, true and detected contours, size distributions, and one-to-one size comparisons. The measurement selector switches among area-equivalent diameter, maximum/minimum Feret diameter, and Feret aspect ratio. Selecting a table row displays a particle crop. Cyan contours indicate truth, orange contours detections, and magenta crosses true particles without an accepted one-to-one match.

### C. Automatic analysis and its relationship to the supplied pipeline

`analyzeTEM(image, pixelNm, analysisConfig)` accepts the image, pixel calibration, and analysis settings; it receives no sample positions, true diameters, or morphology labels. It adapts the sequence in the supplied `preprocessingTEM.m`, credited to Emily Williamson and Aaron Ghrist (2021):

1. Convert transmission to a fixed preprocessing scale with white point 1.25; optionally apply `imadjust` and contrast-limited adaptive histogram equalization.
2. Apply a median filter and a global Otsu threshold [5]. Dark regions become the particle foreground.
3. Erode the foreground, remove small components and border objects, then dilate. Hole filling is optional and off by default.
4. Apply watershed to the negative distance transform after h-minima suppression to reduce oversegmentation [6]. Relabel the remaining connected components.
5. Measure area, centroid, perimeter, equivalent diameter, Feret dimensions, and supplementary shape descriptors using `regionprops` [2].

In the default `physical` mode, filter lengths and area cutoffs are specified in nm or nm<sup>2</sup> and converted to pixels. The realized integer parameters are recorded. `legacy_pixels` instead uses the original parameter scales: a 10-by-10 median window, disk radius 5 pixels, minimum area 900 pixels, and h-minimum 1 pixel. It is an adapted implementation, not a claim of bitwise identity with the original full pipeline.

The `fixed_contrast` mode bypasses enhancement and median filtering and thresholds raw transmission relative to a background estimated from border pixels. Morphology remains active unless explicitly disabled. The analytical benchmark disables morphology and watershed as required by Eq. (7).

Automation removes repeated manual tracing decisions, but retains algorithmic bias. Analysis settings should be selected using development samples and then frozen for evaluation. The optional CNN/crop/clustering branch is exploratory, is not needed for size scans, and has not been validated as a physical shape classifier for these simulated images.

### D. Association, metrics, and acceptance criteria

Truth remains a continuous geometric quantity. Pixel-center truth masks are used only to associate objects spatially. An overlap graph connects a true and detected object when their intersection is at least 15% of the smaller raster area. Only isolated one-to-one pairs with intersection-over-union (IoU) at least 0.25 are accepted. Split, merged, and complex associations do not contribute favorable matched-size errors.

For $`M`$ accepted matches, $`N_t`$ true particles, and $`N_d`$ detections, the reported strict detection metrics are

**Equation (8)**

```math
\mathrm{recall}=\frac{M}{N_t}, \qquad
\mathrm{precision}=\frac{M}{N_d}.
```

For matched diameters $`d_i`$ and $`\hat d_i`$, the relative RMSE and population mean bias are

**Equation (9)**

```math
\begin{aligned}
\mathrm{rRMSE} &= 100\sqrt{\frac{1}{M}\sum_{i=1}^{M}\left(\frac{\hat{d}_i-d_i}{d_i}\right)^2}, \\
B_{\mathrm{pop}} &= 100\left(\frac{\overline{\hat{d}}_{\text{all detections}}}{\overline{d}_{\text{all truth}}}-1\right).
\end{aligned}
```

Both are percentages. Population bias includes all detected objects, so missed particles, spurious detections, and merged objects can alter it. Report it alongside recall, precision, matched bias/RMSE, distribution SD/CV, and split/merge counts. With no detections, precision and size errors are undefined (`NaN`), not zero; the run fails qualification. Feret errors are supplementary outputs and do not currently enter the pass criteria.

The default user-defined gates are recall and precision at least 0.95, absolute population bias at most 5%, and matched relative RMSE at most 10%. These are illustrative project criteria, not published universal acceptance limits.

### E. Reproducible runs and parameter scans

The following example uses the programmatic interface. Each exported run requires a new output folder.

```matlab
cfg = defaultConfig;
cfg.sample.morphology = 'rod';
cfg.sample.aspectRatio = 3;
sample = generateSample(cfg.sample);
result = runExperiment(cfg, sample);
runFolder = fullfile(pwd, 'outputs', ['rod_' datestr(now,30)]);
exportRun(result, runFolder);
```

For a controlled scan, hold the same sample, attenuation, blur, and analysis settings fixed. The default grid contains doses `[100 500 2000 10000]` electrons/nm<sup>2</sup> and pixel sizes `[0.16 0.2 0.4 0.8]` nm/pixel. With three independent noise repeats, this is 48 runs per sample. `runSweep` always enables Poisson noise and records each noise seed. To increase the number of repeats and export the tables:

```matlab
cfg.sweep.repeats = 10;    % 160 runs for the default grid
scanFolder = fullfile(pwd, 'outputs', ['scan_' datestr(now,30)]);
mkdir(scanFolder);
checkpoint = fullfile(scanFolder, 'checkpoint.mat');
sweep = runSweep(sample, cfg, checkpoint);
writetable(sweep.runs, fullfile(scanFolder, 'sweep_runs.csv'));
writetable(sweep.summary, fullfile(scanFolder, 'sweep_summary.csv'));
```

An existing checkpoint resumes only with an identical sample and configuration. Cancellation preserves completed runs. A condition qualifies only if all expected runs finish successfully and the pass fraction reaches the specified threshold, default 0.9. With three repeats this requires all three to pass; with ten it requires at least nine. Failed computations and incomplete scans do not qualify.

For the final performance study, repeat the scan for each morphology and for independently generated sample seeds, keeping development and evaluation samples separate. Plot bias, relative RMSE, recall, precision, and qualification over dose and pixel size. Noise-repeat variation at one fixed sample measures image-noise sensitivity; variation across sample seeds measures population/layout sensitivity. The lowest qualifying tested dose at a given pixel size is a **conditional operating recommendation**, and may not exist on the selected grid.

### F. Outputs and reproduction of this documentation

**Table III. Exported products and their interpretation.**

| File | Contents and use |
| :--- | :--- |
| `result.mat` | Authoritative run: floating-point image/count data, sample, settings, analysis, and evaluation |
| `config.json`, `truth.csv` | Parameters and continuous geometric truth |
| `measurements.csv` | One row per detection, including area-equivalent and Feret measurements |
| `matches.csv`, `detection_status.csv` | Object association, size errors, misses, splits, merges, and false detections |
| `metrics.csv` | Run-level detection metrics, size errors, and qualification |
| `simulated_display.png` | Fixed-scale 16-bit display image; clipped at the display white point |
| `comparison.png`, `error_by_size.png`, `morphology_comparison.png` | Exported diagnostic figures when figure export is enabled |
| Sweep checkpoint and exported CSV tables | Sample/configuration, run seeds and status, metrics, and condition summaries |

Do not use the display PNG as a substitute for raw transmission or electron counts. The independent figures in this README can be regenerated with `python docs/scientific/make_figures.py` after installing the packages in `docs/scientific/requirements.txt`. This regenerates documentation figures; it does not run MATLAB or replace its validation tests. Evidence sources and their scope are recorded in [the evidence note](docs/scientific/EVIDENCE.md).

## IV. Results: Quantitative Analysis and Validation

### A. Available execution evidence

The project contains separate MATLAB records reporting **12/12 baseline checks** and **7/7 morphology checks** passed. These are available execution records collected on 8 December 2026, not a newly rerun combined suite for this documentation. Copies are included as [baseline validation](docs/scientific/data/matlab_validation.csv) and [morphology validation](docs/scientific/data/morphology_validation.csv). The morphology record includes successful rod matching/export and simulation-analysis-evaluation integration for all three added shapes.

**Table IV. Selected quantitative checks from the MATLAB validation records.** Transmission errors are dimensionless; geometry errors are relative unless stated otherwise. More digits are retained only where available in the exported evidence.

| Check | Analytical/reference value | Recorded result | Interpretation |
| :--- | :--- | :--- | :--- |
| Sphere volume from integrated thickness | $`4\pi(3.5\ \mathrm{nm})^3/3`$ | Relative error $`1.453\times10^{-6}`$ | Thickness integration agrees with solid geometry |
| Supersampling convergence at $`p=0.4`$ nm | $`q=16`$ numerical reference | RMS differences: $`9.3513\times10^{-5}`$ at $`q=4`$; $`2.6971\times10^{-5}`$ at $`q=8`$ | Finer integration reduces error; $`q=16`$ is not exact truth |
| Sphere forward-image fixture | Independent Python implementation | Maximum absolute difference $`1.693\times10^{-7}`$ | Agreement between two implementations of the same model |
| Four-shape forward-image fixture | Independent Python implementation | Maximum absolute difference $`2.9938\times10^{-7}`$ | Added geometries propagate consistently through image formation |
| Uniform-field Poisson counts | Mean = variance = 36 electrons/pixel | Mean 36.0087; variance 35.8739 | Consistent with the stipulated Poisson model in a 400-by-400-pixel sample |
| Raster-circle measurement at $`p=0.05`$ nm | $`d_A=7`$ nm | 6.99686 nm | Approximately -0.0449% pixelization error, without segmentation |
| Fixed-threshold sphere benchmark | Eq. (7): 6.63481 nm | 6.63061 nm | About -0.0633% relative to analytical prediction |

Other passing checks cover zero attenuation, deterministic sample/noise generation, preservation of the caller's RNG state, object-association edge cases, empty images, impossible packing, crop coordinates, checkpoint resume, shape rotation, and the sphere limit of unit-aspect-ratio ellipsoids and rods. Independent numerical agreement verifies implementation; it does not validate these physical assumptions against an experimental microscope.

### B. A systematic bias remains without noise

For $`R=3.5`$ nm, $`\mu=0.10`$ nm<sup>-1</sup>, and contrast cutoff $`C_*=0.20`$, Eq. (7) predicts 6.63481 nm, or **5.22% below the true diameter**. MATLAB returns 6.63061 nm with $`p=0.05`$ nm and $`q=8`$. The small numerical discrepancy is consistent with finite pixel sampling. The main 5% size deficit is instead a boundary-definition effect. Increasing electron dose alone cannot remove this particular noise-free threshold bias.

![Analytical threshold benchmark and supersampling convergence](docs/scientific/figures/figure_2_validation.png)

**FIG. 2.** (a) Analytical radial contrast of a 7 nm sphere with no blur or noise. The 0.20 cutoff selects radius 3.31740 nm, smaller than the geometric radius of 3.5 nm. (b) Recorded MATLAB RMS transmission differences relative to a $`q=16`$ image for a 7 nm sphere at $`p=0.4`$ nm and $`\sigma_b=0.25`$ nm. Values are taken from `matlab_validation.csv`; the line connects two tested supersampling factors and does not imply a fitted convergence law. Original figure.

### C. Morphology and raster metrology

The morphology test compares an obliquely oriented rod against its continuous geometric dimensions. The exported fixture uses $`d_A=7`$ nm, $`\eta=3`$, angle 37 degrees, and $`p=0.05`$ nm.

**Table V. Rod measurements from the saved MATLAB identity-mask fixture.** The test deliberately supplies the truth raster as the detection labels; this evaluates geometry measurement, matching, and CSV export, **not segmentation accuracy on a noisy image**.

| Quantity | Continuous truth | Raster measurement | Relative error |
| :--- | ---: | ---: | ---: |
| Area-equivalent diameter (nm) | 7.000000 | 7.000954 | +0.01363% |
| Maximum Feret diameter (nm) | 11.151174 | 11.220071 | +0.61785% |
| Minimum Feret diameter (nm) | 3.717058 | 3.786643 | +1.87205% |
| Feret aspect ratio | 3.000000 | 2.963066 | -1.23115% |

Source: [the exported rod match](docs/scientific/data/rod_identity_matches.csv). The larger relative error in minimum Feret diameter shows that excellent area-equivalent accuracy does not ensure equally accurate width or aspect ratio. Pixelized boundaries can affect caliper estimates even when the correct object has been identified.

### D. Dose and pixel size: physical tradeoff and current scope

![Same sphere population under three dose and pixel-size conditions](docs/scientific/figures/figure_3_conditions.png)

**FIG. 3.** Independent forward-model illustration using the same 25 spheres in an 80 nm field, sampled from a 7 nm mean/15% CV population with seed 42. Panels use (a) 2000 electrons/nm<sup>2</sup> and 0.2 nm/pixel, (b) 50 electrons/nm<sup>2</sup> and 0.2 nm/pixel, and (c) 2000 electrons/nm<sup>2</sup> and 0.8 nm/pixel. All use $`\mu=0.10`$ nm<sup>-1</sup>, $`T_b=0.9`$, $`\sigma_b=0.25`$ nm, and $`q=4`$, with noise seeds 100-102. Images use the same display scale, 0-1.25. This original illustration uses the independent implementation and does not report MATLAB segmentation performance.

At $`p=0.2`$ nm, background pixels contain 72 expected electrons at dose 2000 and 1.8 at dose 50. The corresponding ideal relative count noise is 11.8% and 74.5%. At $`p=0.8`$ nm and dose 2000, the background expectation increases to 1152 electrons and the relative count noise falls to 2.95%, but a 7 nm particle spans only 8.75 pixels instead of 35. These values follow from Eq. (5); they are not measured diameter uncertainties.

The available tests establish mathematical consistency and functioning software paths. They do not yet provide full bias/RMSE/detection maps over the default scan or an experimentally validated optimum. The scan described in Sec. III E is the required next measurement for a quantitative recommendation. A setting with visually smooth images may still fail the size or detection gates.

## V. Discussion: Limitations and Future Improvements

### A. Model and implementation limitations

The effective transmission model neglects lattice contrast, diffraction, coherent phase contrast, multiple-scattering details, support-film texture, contamination, charging, and beam-induced changes. It does not map accelerating voltage or aperture settings to $`\mu`$, or defocus and aberrations to a PSF. Real detector gain, read noise, MTF, and DQE are also absent [4]. Therefore, increasing dose carries no modeled radiation-damage penalty; an unrestricted dose optimum would not be physically meaningful.

The sample model excludes projected overlaps and out-of-plane tilt. Ellipsoids and rods lie in-plane; hexagonal plates are face-on. Its size distribution is a distribution of projected area-equivalent diameters, not volumes or hydrodynamic sizes. Comparing morphologies at equal area also changes thickness and volume, so differences cannot be attributed to boundary shape alone. Conservative packing and a finite field further restrict the simulated population.

Thresholding, filtering, morphology, and watershed can introduce size-dependent or shape-dependent selection. Integer rounding of physical filter dimensions also changes the effective filter as pixel size changes. A small matched RMSE can coexist with many missed particles; detection metrics and the all-detection population bias are essential. A CNN trained on another image domain requires independent validation before its outputs receive a physical interpretation.

### B. Uncertainty and next experiments

Noise repeats quantify random imaging variability for one specimen. Independent specimen seeds are needed to examine variation in sampled sizes and arrangements. For independent, unbiased particle measurements, the ideal standard error of a sample mean scales as

**Equation (10)**

```math
\mathrm{SE}(\overline{d})\approx\frac{s_d}{\sqrt{n}}.
```

where $`s_d`$ is the sample standard deviation and $`n`$ the number of particles. This sampling relation does not correct threshold bias, missed-particle selection, or correlated measurement errors, and the current app does not claim confidence-interval coverage from it.

The next study should complete dose-pixel scans with frozen analysis settings, add independent sample seeds, and report both between-noise and between-sample variability. Separate scans over blur, effective attenuation, and morphology would identify which factors change the qualifying region. Subsequent experimental work should calibrate pixel scale, background, attenuation, and detector response using a reference specimen, then test predictions on held-out real TEM images. Modeling tilted particles, realistic backgrounds, overlaps, and detector transfer should precede any claim of general instrument recommendations. Coherent/multislice image formation would be a further extension for specimens dominated by phase or diffraction contrast.

### C. Competing and complementary characterization methods

Different techniques can constrain nanoparticle size but need not measure the same quantity. Meli *et al.* compared AFM, DLS, SAXS, SEM, and transmission-mode SEM, highlighting measurement definition and uncertainty [7].

**Table VI. Complementary size measurements and the quantities that must be reconciled.**

| Technique | Primary size information | Relevance and comparison limits |
| :--- | :--- | :--- |
| TEM / transmission-mode electron imaging | Individual projected outlines | Sensitive to contrast, segmentation, preparation, and calibration |
| Dynamic light scattering (DLS) | Hydrodynamic size in suspension | Solvation, ligands, and aggregation complicate comparison with a dry core |
| Small-angle X-ray scattering (SAXS) | Ensemble size/shape parameters | Inference depends on scattering contrast and the assumed particle model |
| Atomic force microscopy (AFM) | Height and surface topography | Complements lateral plate dimensions; probe shape affects lateral measurements |

These methods offer complementary experimental checks. Agreement must be judged after matching the size definition and uncertainty model, rather than assuming every reported diameter is interchangeable.

**Attribution and reproducibility.** The image-analysis sequence was adapted from the supplied `preprocessingTEM.m` by Emily Williamson and Aaron Ghrist (2021); preprocessing and crop changes are described in the project's `docs/PROVENANCE.md`. Zihang Sun is the project owner. ChatGPT/Codex assisted with implementation, documentation, and numerical checks. Figures 1-3 are original calculations/plots, with no reproduced journal artwork. Source hashes and evidence scope accompany this README; the final repository revision and execution records should remain linked when results are updated.

## VI. References

References use a consistent numbered style with author initials, article titles, journal, volume, pages/article number, year, and DOI, following the scientific organization requested for this project and the [AIP Style Manual](https://publishing.aip.org/wp-content/uploads/2021/03/AIP_Style_4thed.pdf).

1. J. E. Bonevich and W. K. Haller, *Measuring the Size of Nanoparticles Using Transmission Electron Microscopy (TEM)*, NIST-NCL joint assay protocol, version 1.1 (National Institute of Standards and Technology, 2010). [Protocol](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=854083).
2. The MathWorks, Inc., "regionprops: Measure properties of image regions," *Image Processing Toolbox Documentation*, accessed 8 December 2026. [Documentation](https://www.mathworks.com/help/images/ref/regionprops.html).
3. H.-R. Zhang, R. F. Egerton, and M. Malac, "Local thickness measurement through scattering contrast and electron energy-loss spectroscopy," Micron **43**, 8-15 (2012). [doi:10.1016/j.micron.2011.07.003](https://doi.org/10.1016/j.micron.2011.07.003).
4. G. McMullan, S. Chen, R. Henderson, and A. R. Faruqi, "Detective quantum efficiency of electron area detectors in electron microscopy," Ultramicroscopy **109**, 1126-1143 (2009). [doi:10.1016/j.ultramic.2009.04.002](https://doi.org/10.1016/j.ultramic.2009.04.002).
5. N. Otsu, "A threshold selection method from gray-level histograms," IEEE Trans. Syst. Man Cybern. **9**, 62-66 (1979). [doi:10.1109/TSMC.1979.4310076](https://doi.org/10.1109/TSMC.1979.4310076).
6. F. Meyer, "Topographic distance and watershed lines," Signal Process. **38**, 113-125 (1994). [doi:10.1016/0165-1684(94)90060-4](https://doi.org/10.1016/0165-1684(94)90060-4).
7. F. Meli, T. Klein, E. Buhr, C. G. Frase, G. Gleber, M. Krumrey, A. Duta, S. Duta, V. Korpelainen, R. Bellotti, G. B. Picotto, R. D. Boyd, and A. Cuenat, "Traceable size determination of nanoparticles, a comparison among European metrology institutes," Meas. Sci. Technol. **23**, 125005 (2012). [doi:10.1088/0957-0233/23/12/125005](https://doi.org/10.1088/0957-0233/23/12/125005).
