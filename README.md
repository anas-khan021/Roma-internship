# Beam Self-Cleaning in GRIN Multimode Fibers: CW vs Pulsed Excitation

## Overview

This project investigates nonlinear propagation phenomena in graded-index multimode fibers (GRIN MMFs), with a particular focus on:

* Dynamic modal evolution under CW excitation
* Temporal speckle modulation
* Beam self-cleaning (BSC)
* Comparison between CW and pulsed laser excitation

The current experimental setup uses a 1550 nm CW laser coupled into a 62.5 µm core GRIN multimode fiber. Temporal modulation patterns have been observed, motivating numerical simulations and future experiments with higher-power pulsed sources.

---

## Current Experimental Configuration

### Fiber

* Type: GRIN Multimode Fiber
* Manufacturer: Thorlabs
* Model: G651A1a (OM4)
* Core Diameter: 62.5 µm
* Core Radius: 31.25 µm
* Numerical Aperture (NA): ~0.275

### CW Laser

* Wavelength: 1550 nm
* Output Power after EDFA: 21 mW
* Power after coupling lens: ~19 mW
* Launch Method: Free-space lens coupling

### Observations

The output beam exhibits:

* Speckle-like modal patterns
* Temporal fluctuations
* Power-dependent modulation
* Faster modulation for longer fiber lengths
* Faster modulation at higher powers

Fiber lengths investigated:

* 100 m
* 1 km
* 5 km
* 8 km

---

# Why Beam Self-Cleaning Is Not Observed with 20 mW CW

Beam self-cleaning is driven by the Kerr nonlinearity and requires strong nonlinear mode coupling.

The nonlinear phase accumulation is approximately:

φNL = γPL

where:

* γ = nonlinear coefficient
* P = optical power
* L = fiber length

Although increasing fiber length increases the accumulated phase, a 20 mW CW source is generally far below the power levels used in beam self-cleaning experiments.

At kilometer-scale propagation, the following effects dominate:

* Random mode coupling
* Polarization scrambling
* Temperature fluctuations
* Mechanical perturbations
* Dynamic modal interference

As a result, the observed phenomenon is more consistent with:

* Dynamic speckle evolution
* Modal noise
* Time-varying modal interference

rather than Kerr beam self-cleaning.

---

# Typical Beam Self-Cleaning Conditions

Most published beam self-cleaning experiments use:

| Parameter      | Typical Value |
| -------------- | ------------- |
| Wavelength     | 1030–1064 nm  |
| Fiber Length   | 1–50 m        |
| Pulse Duration | ps–ns         |
| Peak Power     | kW–100 kW     |
| Fiber Type     | GRIN MMF      |

Under these conditions:

* Higher-order modes transfer energy to lower-order modes.
* The output beam develops a bright central lobe.
* Speckle contrast decreases.
* Beam quality improves.

---

# Future Work: Pulsed Excitation

## Planned Laser Source

Pharos Laser

Assumed parameters:

* Wavelength: 1030 nm (user adjustable)
* Pulse Duration: 12 ps
* Repetition Rate: 32 MHz

Future simulations may also explore:

* 1330 nm operation
* Variable pulse duration
* Variable repetition rate
* Variable average power

---

# Why Pulsed Lasers Are Better for Beam Self-Cleaning

The important parameter is peak power:

Ppeak = Epulse / τpulse

Example:

* Pulse Energy = 1 µJ
* Pulse Duration = 10 ps

Results in:

Ppeak = 100 kW

This is many orders of magnitude larger than a 20 mW CW source and can drive strong Kerr nonlinear interactions.

---

# Recommended Research Directions

## 1. CW Modal Dynamics

Investigate:

* Temporal speckle evolution
* Power dependence
* Polarization dependence
* Fiber-length dependence
* Modal decorrelation time

Metrics:

* Speckle contrast
* Frame-to-frame correlation
* Correlation decay time

---

## 2. Pulsed Beam Self-Cleaning

Investigate:

* Beam self-cleaning threshold
* Nonlinear mode coupling
* Kerr dynamics
* Beam quality evolution

Metrics:

* Central-lobe power fraction
* Beam radius
* Effective mode number
* M² beam quality factor
* Speckle contrast

---

# Simulation Goals

## CW Simulation

Features:

* Multimode propagation
* Random mode coupling
* Environmental perturbations
* Weak Kerr effects
* Near-field intensity
* Far-field intensity
* Temporal evolution videos
* Correlation analysis

Fiber Length Range:

1 m → 50 km

---

## Pulsed Simulation (GMMNLSE)

Features:

* Kerr nonlinearity
* Self-phase modulation (SPM)
* Cross-phase modulation (XPM)
* Intermodal coupling
* Dispersion
* Raman effects (optional)
* Beam self-cleaning dynamics

Fiber Length Range:

1 m → 50 km

Outputs:

* Near-field beam profile
* Far-field beam profile
* Beam evolution vs distance
* GIF/MP4 videos
* M² analysis
* Self-cleaning metrics

---

# Conclusion

With the current 1550 nm CW laser (~20 mW), classical Kerr beam self-cleaning is not expected, even when increasing fiber length to several kilometers.

The observed dynamics are more likely caused by:

* Modal interference
* Random mode coupling
* Polarization evolution
* Environmental perturbations

To observe beam self-cleaning reliably, a higher-power pulsed source such as a Pharos laser is the preferred approach.

The project therefore naturally divides into two complementary studies:

1. **Long-fiber CW modal dynamics**
2. **Pulsed nonlinear beam self-cleaning**

