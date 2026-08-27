# Spatiotemporal Beam Dynamics in Optical Fibers Under Continuous-Wave and Pulsed Excitation

**Master's Thesis — Photonic Engineering**  
**Mohammad Anas Khan**  
Sapienza University of Rome / Université Jean Monnet

<p align="center">
  <img src="figures/setup/experimental_overview.png" width="850" alt="Overview of the experimental platforms used in the project">
</p>

<p align="center"><i>Experimental investigation of optical beam propagation in GRIN multimode and hollow-core fibers under CW and ultrashort-pulse excitation.</i></p>

---

## Abstract

This work investigates the spatial and spectral evolution of optical beams propagating in graded-index multimode fibers (GRIN MMFs) and hollow-core fibers under continuous-wave and ultrashort-pulse excitation. The study combines spatial beam profiling, optical power measurements, temporal pulse characterization, spectral analysis, and spatial correlation measurements.

Continuous-wave experiments were performed at 1550 nm using an input power of approximately 22 mW and GRIN MMF propagation lengths ranging from 1 m to approximately 54 km. No clear beam self-cleaning was observed under the investigated CW conditions. Instead, temporal modulation of the multimode output pattern became increasingly pronounced with propagation length. Spatial correlation analysis was used to quantify the evolution of the transverse intensity distribution.

Ultrashort-pulse experiments were subsequently performed using a PHAROS laser at 1550 nm with a measured pulse duration of approximately 190 fs and an average input power of approximately 20 mW. The output evolved from a speckled pattern at 3 m to a broad flat-top distribution at 150 m and a more concentrated profile at 1 km and 8 km. Significant nonlinear spectral broadening was observed, requiring a 12 nm band-pass filter centered at 1550 nm to evaluate the spatial beam at the wavelength of interest. The filtered measurements were consistent with nonlinear beam self-cleaning at the longer propagation lengths.

Finally, a Spark ultrashort-pulse laser operating near 1030 nm was used to investigate a double-clad hypocycloid core-contour Kagome hollow-core photonic crystal fiber. Near-field and power-dependent spectral measurements revealed a clear dependence of the output spectrum on the launched optical power.

---

## Research Overview

The experimental work consisted of three complementary investigations:

1. **Continuous-wave propagation in GRIN multimode fiber** — investigation of temporal beam modulation and spatial correlation over propagation lengths from 1 m to approximately 54 km.
2. **Ultrashort-pulse propagation in GRIN multimode fiber** — investigation of nonlinear beam evolution, spectral broadening, and beam self-cleaning using the PHAROS laser at 1550 nm.
3. **Ultrashort-pulse propagation in hollow-core fiber** — characterization of near-field output and power-dependent spectral response using the Spark laser near 1030 nm.

### Experimental platforms

<p align="center">
  <img src="figures/setup/cw_setup.png" width="800" alt="CW GRIN multimode fiber experimental setup">
</p>

<p align="center"><b>Figure 3.2.</b> Experimental setup for continuous-wave propagation measurements in GRIN multimode fiber.</p>

<p align="center">
  <img src="figures/setup/pharos_setup.png" width="850" alt="PHAROS GRIN multimode fiber experimental setup">
</p>

<p align="center"><b>Figure 3.3.</b> Experimental setup used for nonlinear propagation measurements in GRIN multimode fiber using the PHAROS laser.</p>

<p align="center">
  <img src="figures/setup/hcf_setup.png" width="800" alt="Hollow-core fiber experimental setup">
</p>

<p align="center"><b>Figure 3.4.</b> Experimental setup used for hollow-core fiber characterization using the Spark ultrashort-pulse laser.</p>

---

# 1. Continuous-Wave Propagation in GRIN Multimode Fiber

The CW investigation used a **1550 nm** source with an input power of approximately **22 mW**. Propagation lengths from **1 m to approximately 54 km** were investigated.

### Spatial and temporal beam evolution

<p align="center">
  <img src="figures/results/cw_short_beam_evolution.png" width="900" alt="Temporal evolution of the CW output beam for short GRIN multimode fiber lengths">
</p>

<p align="center"><b>Figure 4.1.</b> Temporal evolution of the output beam profile for 1 m, 2.5 m, 150 m, and 1 km GRIN multimode fiber propagation lengths.</p>

At short propagation distances, the output pattern remained relatively stable, whereas temporal changes in the relative intensity and position of individual lobes became increasingly visible at longer lengths.

<p align="center">
  <img src="figures/results/cw_beam_evolution.png" width="900" alt="Temporal evolution of the CW output beam for short GRIN multimode fiber lengths">
</p>

<p align="center"><b>Figure 4.1.</b> Temporal evolution of the output beam profile for 1 km, 5 km, 9 km, and 18 km GRIN multimode fiber propagation lengths.</p>


For the longest configurations, the pronounced temporal modulation of the transverse intensity distribution became more evident:

<p align="center">
  <img src="figures/results/cw_long_beam_evolution.png" width="900" alt="Temporal evolution of the output beam for long GRIN multimode fiber configurations">
</p>

<p align="center"><b>Figure 4.2.</b> Temporal evolution of the output beam profile for selected long GRIN multimode fiber propagation lengths.</p>

### Spatial correlation analysis

A two-dimensional spatial correlation was calculated using MATLAB `corr2` to quantify the temporal evolution of the output beam relative to the initial pattern.

<p align="center">
  <img src="figures/results/temporal_correlation.png" width="900" alt="Temporal correlation of the CW output beam">
</p>

<p align="center"><b>Figure 4.4.</b> Temporal correlation coefficient between the initial output beam profile and subsequent frames during the CW measurements.</p>

**Main CW result:** no clear and persistent transition towards a stable self-cleaned beam was observed under the available CW excitation conditions. Instead, the output showed increasingly pronounced temporal modal modulation with propagation length.

---

# 2. Ultrashort-Pulse Propagation in GRIN Multimode Fiber

The nonlinear GRIN MMF measurements used a **PHAROS laser at 1550 nm** with a measured pulse duration of approximately **190 fs**. The average input power was reduced to approximately **20 mW** immediately before the fiber.

### PHAROS laser characterization

<p align="center">
  <img src="figures/results/pharos_characterization.png" width="900" alt="PHAROS autocorrelation and optical spectrum measurements">
</p>

<p align="center"><b>Figure 4.5.</b> Autocorrelation measurement and OSA trace of the PHAROS pulse at 1550 nm.</p>

The experiments were performed for fiber lengths of **3 m, 150 m, 1 km, and 8 km**.

### Beam evolution with propagation length

#### 3 m

<p align="center">
  <img src="figures/results/pharos_3m.png" width="800" alt="PHAROS output after 3 m of GRIN multimode fiber">
</p>

<p align="center"><b>Figure 4.7.</b> Output beam profile after 3 m of GRIN multimode fiber under PHAROS pulsed excitation.</p>

The 3 m output exhibits a strongly speckled pattern characteristic of multimode interference.

#### 150 m

<p align="center">
  <img src="figures/results/pharos_150m.png" width="900" alt="PHAROS output after 150 m of GRIN multimode fiber with and without spectral filtering">
</p>

<p align="center"><b>Figure 4.8.</b> Output beam profiles and spectral measurements after 150 m of GRIN multimode fiber, before and after a 12 nm band-pass filter centered at 1550 nm.</p>

At 150 m, the output evolved into a broad flat-top or sun-like distribution. Simultaneous spectral broadening was observed, motivating the use of a narrow band-pass filter for wavelength-specific spatial evaluation.

#### 1 km

<p align="center">
  <img src="figures/results/pharos_1km.png" width="900" alt="PHAROS output and spectrum after 1 km of GRIN multimode fiber">
</p>

<p align="center"><b>Figure 4.9.</b> Beam and spectral measurements after 1 km of GRIN multimode fiber, without and with the 12 nm band-pass filter centered at 1550 nm.</p>

The unfiltered output showed a pronounced central concentration. After spectral filtering, the spatial profile around 1550 nm could be evaluated more reliably by reducing contributions from spectrally broadened components.

#### 8 km

<p align="center">
  <img src="figures/results/pharos_8km.png" width="900" alt="PHAROS output and spectrum after 8 km of GRIN multimode fiber">
</p>

<p align="center"><b>Figure 4.10.</b> Beam and spectral measurements after 8 km of GRIN multimode fiber, without and with the 12 nm band-pass filter centered at 1550 nm.</p>

The 8 km measurement showed a similarly concentrated output together with significant nonlinear spectral broadening. The persistence of the concentrated spatial profile after spectral filtering provides stronger evidence that the observed beam evolution is associated with nonlinear spatial mode dynamics rather than solely with broadband spectral output.

**Main pulsed result:** compared with the CW experiment, ultrashort-pulse excitation produced substantially stronger nonlinear spatial and spectral evolution, consistent with nonlinear beam self-cleaning at the longer GRIN MMF propagation lengths.

---

# 3. Hollow-Core Fiber Measurements

The final part of the project investigated a **double-clad hypocycloid core-contour Kagome hollow-core photonic crystal fiber** using a Spark ultrashort-pulse laser operating near **1030 nm**.

The HCF work included laser characterization, near-field imaging, and power-dependent spectral measurements.

### Spark laser characterization

<p align="center">
  <img src="figures/results/spark_autocorrelation.png" width="850" alt="Spark laser pulse autocorrelation characterization">
</p>

<p align="center"><b>Figure 4.11.</b> Autocorrelation measurement of the Spark laser pulse used for the hollow-core fiber experiments.</p>

The Spark source was characterized using an intensity autocorrelation measurement before the HCF measurements.

### HCF near-field characterization

<p align="center">
  <img src="figures/results/hcf_near_field.png" width="850" alt="Measured near-field output profiles of the hollow-core fiber">
</p>

<p align="center"><b>Figure 4.12.</b> Measured near-field output profiles of the double-clad hypocycloid core-contour Kagome hollow-core photonic crystal fiber.</p>

The near-field output was recorded using approximately 17 mW average input power with a 19 mm focal-length lens. The measurements visualize the transverse output distribution and the characteristic core and microstructured-cladding profile.

### Power-dependent spectral response

<p align="center">
  <img src="figures/results/hcf_spectra.png" width="850" alt="Power-dependent hollow-core fiber output spectra">
</p>

<p align="center"><b>Figure 4.13.</b> Output spectra from the hollow-core fiber for input powers of 20 mW and 100 mW.</p>

The measurements demonstrate a clear dependence of the output spectral response on the launched optical power, with substantially broader spectral emission at higher input power.

---

# Main Results at a Glance

| Excitation | Fiber platform | Main observation |
|---|---|---|
| Continuous-wave | GRIN MMF | Increasing temporal modulation of the multimode output pattern |
| Ultrashort-pulse | GRIN MMF | Nonlinear spatial evolution, spectral broadening, and beam self-cleaning at longer lengths |
| Ultrashort-pulse | Hollow-core fiber | Power-dependent spectral evolution |

---

# Numerical Modelling

The thesis also discusses multimode propagation using the **generalized multimode nonlinear Schrödinger equation (GMMNLSE)** as a framework for describing the coupled evolution of spatial modes, dispersion, and nonlinear interactions.

The numerical modelling complements the experimental investigation by providing a theoretical framework for interpreting spatiotemporal beam dynamics in multimode propagation.

---

# Measurement and Analysis Methods

- Beam-profile imaging with infrared-sensitive cameras
- Optical power measurements
- Intensity autocorrelation for pulse characterization
- Optical spectrum analyzer (OSA) measurements
- 12 nm band-pass spectral filtering around 1550 nm
- Two-dimensional spatial correlation analysis using MATLAB `corr2`
- Image normalization and visualization
- Multimode propagation modelling using GMMNLSE

---

# Repository Structure

```text
.
├── README.md
├── thesis/
│   └── Thesis.pdf
└── figures/
    ├── setup/
    │   ├── experimental_overview.png
    │   ├── cw_setup.png
    │   ├── pharos_setup.png
    │   └── hcf_setup.png
    └── results/
        ├── cw_short_beam_evolution.png
        ├── cw_beam_evolution.png
        ├── cw_long_beam_evolution.png
        ├── temporal_correlation.png
        ├── pharos_characterization.png
        ├── pharos_3m.png
        ├── pharos_150m.png
        ├── pharos_1km.png
        ├── pharos_8km.png
        ├── spark_autocorrelation.png
        ├── hcf_near_field.png
        └── hcf_spectra.png
```

---

# Full Thesis

The complete 29-page thesis is available here:

**[Download the full thesis](thesis/Thesis.pdf)**

---

# Author

**Mohammad Anas Khan**  
MS Photonic Engineering  
Sapienza University of Rome / Université Jean Monnet

**Supervisor:** Prof. Stefan Wabnitz  
**Co-Supervisor:** Dr. Vittorio Cecconi

---

## Keywords

`Optical Fibers` · `Spatiotemporal Dynamics` · `GRIN MMF` · `Hollow-Core Fiber` · `Beam Self-Cleaning` · `Modal Noise` · `Spatial Correlation` · `Nonlinear Optics` · `Ultrashort Pulses` · `Spectral Broadening` · `GMMNLSE`
