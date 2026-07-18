# -*- coding: utf-8 -*-
"""
Created on Thu Jul 16 14:48:49 2026

@author: Khan
"""

"""
================================================================================
 GRADED-INDEX MULTIMODE FIBER (GRIN MMF) — CW DYNAMIC SPECKLE SIMULATION
================================================================================

Reproduces experimentally observed temporal modulation / dynamic speckle
evolution at the output of a long GRIN multimode fiber (Thorlabs GIF625 /
G651A1 - OM4 equivalent, 62.5 um core, NA = 0.275) under CW illumination at
1550 nm.

PHYSICAL MODEL
---------------
1. Modal basis: Parabolic-index (GRIN) fibers are well approximated, in the
   paraxial regime, by a 2-D quantum-harmonic-oscillator eigenvalue problem.
   The transverse eigenmodes are therefore Hermite-Gaussian (HG) modes
   psi_{m,n}(x,y), with propagation constants that decrease with the modal
   group number q = m + n (Gloge & Marcatili; Okamoto, "Fundamentals of
   Optical Waveguides"):

        beta_{m,n} = k0 * n1 * sqrt(1 - 2*sqrt(2*Delta)*(m+n+1)/V)

   with V = k0 * a * NA (normalized frequency), Delta = NA^2/(2 n1^2).

2. Field superposition:   E(x,y,z=L) = sum_m A_m(t) * psi_m(x,y) * exp(i*phi_m(t))

3. Dynamics (what makes the speckle pattern evolve in time under CW
   operation) is modeled as the accumulation, along the fiber, of:
     - static modal dispersion (beta_m * L)
     - a slowly time-varying RANDOM MODE COUPLING matrix C(t) (unitary,
       power conserving) representing environmental perturbations
       (micro-bending, vibration) whose cumulative strength scales with
       fiber length.
     - a per-mode ENVIRONMENTAL PHASE random walk (thermal / mechanical
       drift), whose step size scales as sqrt(length) (accumulated
       independent perturbations along the fiber).
     - a WEAK KERR (self-phase-modulation) phase per mode, proportional to
       optical power and fiber length, which grows the dynamics with power.

   This is a phenomenological coupled-mode model (not a full
   beam-propagation / NLSE solver), but it reproduces the correct
   qualitative and quantitative TRENDS reported experimentally:
   slower decorrelation for short fibers, faster for long fibers, and
   stronger/faster dynamics with increasing launched power.

OUTPUTS
-------
 - Near-field intensity images  (fiber output facet)
 - Far-field intensity images   (Fourier / Fraunhofer plane)
 - >=300 PNG frames each for near field & far field
 - MP4 + GIF animations for near field & far field
 - Speckle contrast vs frame
 - Frame-to-frame / frame-to-reference correlation vs time, with
   exponential-decay fit -> decorrelation time
 - Publication-quality summary plots with axes & colorbars

Author: khan
================================================================================
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import eval_hermite
from scipy.linalg import expm
from scipy.optimize import curve_fit
import imageio.v2 as imageio

# ==============================================================================
# 1. USER-ADJUSTABLE PARAMETERS
# ==============================================================================

# ---- Required top-level parameters ------------------------------------------
fiber_length   = 100.0        # [m]   valid range: 1 -> 50000
power          = 0.019        # [W]   valid range: 1e-3 -> 1.0  (19 mW default)
wavelength     = 1550e-9      # [m]
core_diameter  = 62.5e-6      # [m]
NA             = 0.275

# ---- Launch conditions (free-space lens coupling) ----------------------------
input_beam_waist  = 20e-6     # [m]  1/e^2 input Gaussian spot radius at facet
launch_offset_x   = 3.0e-6    # [m]  lateral launch offset
launch_offset_y   = 0.0       # [m]
launch_tilt_x_deg = 0.6       # [deg] angular tilt of launch beam
launch_tilt_y_deg = 0.0       # [deg]

# ---- Modal basis / grid -------------------------------------------------------
n_modes        = 55           # number of guided HG modes to retain
grid_size      = 128          # near-field computational grid (grid_size x grid_size)
window_factor  = 3.2          # computational window = window_factor * core_diameter
far_field_pad  = 256          # zero-padded grid size for far-field FFT

# ---- Fiber loss ----------------------------------------------------------------
attenuation_dB_per_km = 0.35  # typical silica MMF attenuation @ 1550 nm

# ---- Kerr nonlinearity ----------------------------------------------------------
enable_kerr            = True
n2_silica               = 2.6e-20   # [m^2/W] nonlinear refractive index of silica
kerr_strength_multiplier = 1.0      # demo knob to scale Kerr-induced dynamics

# ---- Environmental perturbation / random mode coupling (calibration) -----------
coupling_coefficient      = 0.09    # rad, per-km scale of random unitary coupling
env_phase_coefficient     = 0.035   # rad, per-sqrt(km) scale of phase random walk
power_coupling_enhancement = 0.5    # extra coupling growth with power (0-1 W range)

# ---- Temporal evolution ----------------------------------------------------------
n_frames       = 300          # minimum 300 frames
time_per_frame = 0.01         # [s] physical time represented by one simulation frame
video_fps      = 20           # playback frame rate for MP4/GIF

# ---- Misc ---------------------------------------------------------------------
random_seed = 42
output_dir  = "grin_mmf_output"


# ==============================================================================
# 2. PHYSICAL / MATERIAL FUNCTIONS
# ==============================================================================

def sellmeier_silica(wavelength_m):
    """Refractive index of fused silica via the Sellmeier equation.

    Parameters
    ----------
    wavelength_m : float, wavelength in meters

    Returns
    -------
    float : refractive index (dimensionless)
    """
    lam_um = wavelength_m * 1e6
    B1, B2, B3 = 0.6961663, 0.4079426, 0.8974794
    C1, C2, C3 = 0.0684043**2, 0.1162414**2, 9.896161**2
    lam2 = lam_um**2
    n2 = 1 + (B1 * lam2) / (lam2 - C1) + (B2 * lam2) / (lam2 - C2) + (B3 * lam2) / (lam2 - C3)
    return np.sqrt(n2)


def compute_fiber_parameters(wavelength_m, core_diameter_m, NA_val, core_doping=0.006):
    """Compute derived fiber/waveguide parameters.

    Returns dict with: a (core radius), n1 (core index), n_clad, Delta,
    k0, V (normalized frequency), w0 (fundamental HG mode radius, approx).
    """
    a = core_diameter_m / 2.0
    n_clad = sellmeier_silica(wavelength_m)
    n1 = n_clad + core_doping           # approximate GeO2-doped core index bump
    Delta = NA_val**2 / (2.0 * n1**2)
    k0 = 2.0 * np.pi / wavelength_m
    V = k0 * a * NA_val
    # Approximate fundamental-mode spot size for a parabolic-index fiber
    # (harmonic-oscillator ground-state analogy), Okamoto-type approximation.
    w0 = a * np.sqrt(2.0 / V)
    return dict(a=a, n1=n1, n_clad=n_clad, Delta=Delta, k0=k0, V=V, w0=w0)


# ==============================================================================
# 3. MODAL BASIS (HERMITE-GAUSSIAN MODES OF THE GRIN FIBER)
# ==============================================================================

def generate_guided_modes(n_modes_requested, k0, n1, NA_val, a, max_group=80):
    """Enumerate guided Hermite-Gaussian (m,n) mode indices, sorted by modal
    group number q = m+n (ascending), keeping only modes for which the
    parabolic-index propagation-constant formula yields a real (guided) beta.

    Returns
    -------
    mode_list : list of (m, n) tuples, length <= n_modes_requested
    n_available : total number of guided modes found (for user feedback)
    """
    Delta = NA_val**2 / (2.0 * n1**2)
    V = k0 * a * NA_val
    candidates = []
    for q in range(max_group + 1):
        arg = 1.0 - 2.0 * np.sqrt(2 * Delta) * (q + 1) / V
        if arg <= 0:
            break
        for m in range(q + 1):
            n = q - m
            candidates.append((m, n, q))
    candidates.sort(key=lambda t: (t[2], t[0]))
    n_available = len(candidates)
    n_use = min(n_modes_requested, n_available)
    if n_use < n_modes_requested:
        print(f"[info] Only {n_available} guided HG modes exist for this V-number; "
              f"using {n_use} modes instead of the requested {n_modes_requested}.")
    mode_list = [(m, n) for (m, n, q) in candidates[:n_use]]
    return mode_list, n_available


def hermite_gaussian(m, n, X, Y, w0):
    """Unnormalized Hermite-Gaussian mode amplitude on grid X,Y."""
    Xn = np.sqrt(2.0) * X / w0
    Yn = np.sqrt(2.0) * Y / w0
    Hm = eval_hermite(m, Xn)
    Hn = eval_hermite(n, Yn)
    return Hm * Hn * np.exp(-(X**2 + Y**2) / w0**2)


def build_mode_basis(mode_list, X, Y, w0, dx, dy):
    """Build a (n_modes, Ny, Nx) complex array of discretely-normalized
    Hermite-Gaussian mode fields (unit power each)."""
    fields = np.zeros((len(mode_list),) + X.shape, dtype=np.complex128)
    for i, (m, n) in enumerate(mode_list):
        f = hermite_gaussian(m, n, X, Y, w0).astype(np.complex128)
        norm = np.sqrt(np.sum(np.abs(f)**2) * dx * dy)
        fields[i] = f / norm
    return fields


def propagation_constants(mode_list, k0, n1, NA_val, a):
    """Propagation constant beta_{m,n} for each mode (parabolic-index
    harmonic-oscillator approximation)."""
    Delta = NA_val**2 / (2.0 * n1**2)
    V = k0 * a * NA_val
    betas = np.zeros(len(mode_list))
    for i, (m, n) in enumerate(mode_list):
        q = m + n
        arg = max(1.0 - 2.0 * np.sqrt(2 * Delta) * (q + 1) / V, 1e-8)
        betas[i] = k0 * n1 * np.sqrt(arg)
    return betas


# ==============================================================================
# 4. LAUNCH CONDITION & MODE DECOMPOSITION
# ==============================================================================

def gaussian_launch_field(X, Y, x0, y0, w_in, k0, tilt_x_deg, tilt_y_deg):
    """Gaussian input beam at the fiber facet with lateral offset and
    angular tilt (linear phase ramp, small-angle/paraxial approximation)."""
    r2 = (X - x0)**2 + (Y - y0)**2
    amplitude = np.exp(-r2 / w_in**2)
    tilt_x = np.deg2rad(tilt_x_deg)
    tilt_y = np.deg2rad(tilt_y_deg)
    phase = k0 * (np.tan(tilt_x) * X + np.tan(tilt_y) * Y)
    return amplitude * np.exp(1j * phase)


def decompose_into_modes(E_in, mode_fields, dx, dy):
    """Project an arbitrary input field onto the (orthonormal, discretely
    normalized) mode basis via numerical overlap integrals."""
    return np.array([np.sum(E_in * np.conj(mf)) * dx * dy for mf in mode_fields])


# ==============================================================================
# 5. RANDOM PERTURBATIONS: MODE COUPLING & ENVIRONMENTAL PHASE NOISE
# ==============================================================================

def random_hermitian(n):
    """Random complex Hermitian matrix (generator of a random unitary via
    matrix exponential -> physically represents lossless random mode
    coupling from micro-bends / perturbations)."""
    G = np.random.randn(n, n) + 1j * np.random.randn(n, n)
    return (G + G.conj().T) / 2.0


# ==============================================================================
# 6. FAR-FIELD / DIFFRACTION
# ==============================================================================

def compute_far_field(E, pad_size):
    """Fraunhofer far field via zero-padded FFT of the near-field amplitude."""
    Ny, Nx = E.shape
    pad_y, pad_x = (pad_size - Ny) // 2, (pad_size - Nx) // 2
    Epad = np.pad(E, ((pad_y, pad_size - Ny - pad_y), (pad_x, pad_size - Nx - pad_x)))
    F = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(Epad)))
    return np.abs(F)**2


# ==============================================================================
# 7. METRICS
# ==============================================================================

def speckle_contrast(I, mask=None):
    """Speckle contrast C = std(I)/mean(I)."""
    vals = I[mask] if mask is not None else I.ravel()
    m = np.mean(vals)
    return np.std(vals) / m if m > 0 else 0.0


def pearson_corr(a, b):
    """Normalized Pearson cross-correlation coefficient between two images."""
    a = a.ravel() - a.mean()
    b = b.ravel() - b.mean()
    denom = np.sqrt(np.sum(a**2) * np.sum(b**2))
    return float(np.sum(a * b) / denom) if denom > 0 else 0.0


def exp_decay(t, tau, c_inf):
    return (1.0 - c_inf) * np.exp(-t / tau) + c_inf


def fit_decorrelation_time(times, correlation):
    """Fit correlation(t) to an exponential decay and return time constant tau."""
    try:
        popt, _ = curve_fit(exp_decay, times, correlation,
                             p0=[times[-1] / 4 + 1e-6, 0.05],
                             bounds=(0, [times[-1] * 100 + 1, 1.0]),
                             maxfev=20000)
        return popt[0], popt[1]
    except Exception as e:
        print(f"[warning] exponential fit failed ({e}); returning NaN")
        return np.nan, np.nan


# ==============================================================================
# 8. VIDEO / IMAGE EXPORT HELPERS
# ==============================================================================

def colorize_stack(stack, cmap_name="inferno", vmax_percentile=99.5):
    """Vectorized colorization of an intensity stack (T,H,W) -> uint8 RGB
    (T,H,W,3) using a consistent global color scale across all frames."""
    vmax = np.percentile(stack, vmax_percentile)
    vmax = vmax if vmax > 0 else 1.0
    norm = np.clip(stack / vmax, 0, 1)
    cmap = plt.get_cmap(cmap_name)
    rgba = cmap(norm)                      # (T,H,W,4) float in [0,1]
    rgb = (rgba[..., :3] * 255).astype(np.uint8)
    return rgb, vmax


def save_png_frames(stack, vmax, out_dir, prefix, cmap_name="inferno"):
    """Save every frame of an intensity stack as an individual PNG file."""
    os.makedirs(out_dir, exist_ok=True)
    for t in range(stack.shape[0]):
        fname = os.path.join(out_dir, f"{prefix}_{t:04d}.png")
        plt.imsave(fname, stack[t], cmap=cmap_name, vmin=0, vmax=vmax)


def save_mp4(frames_uint8, path, fps):
    """Save an (T,H,W,3) uint8 RGB stack as an MP4 video (OpenCV, with
    imageio fallback)."""
    try:
        import cv2
        h, w = frames_uint8.shape[1:3]
        fourcc = cv2.VideoWriter_fourcc(*"mp4v")
        writer = cv2.VideoWriter(path, fourcc, fps, (w, h))
        for f in frames_uint8:
            writer.write(cv2.cvtColor(f, cv2.COLOR_RGB2BGR))
        writer.release()
        print(f"[ok] Saved MP4 (OpenCV): {path}")
    except Exception as e:
        print(f"[warning] OpenCV MP4 export failed ({e}); trying imageio...")
        try:
            imageio.mimwrite(path, frames_uint8, fps=fps, quality=8, macro_block_size=None)
            print(f"[ok] Saved MP4 (imageio): {path}")
        except Exception as e2:
            print(f"[warning] MP4 export failed entirely ({e2}). Skipping MP4.")


def save_gif(frames_uint8, path, fps):
    """Save an (T,H,W,3) uint8 RGB stack as an animated GIF."""
    try:
        imageio.mimsave(path, frames_uint8, fps=fps, loop=0)
        print(f"[ok] Saved GIF: {path}")
    except Exception as e:
        print(f"[warning] GIF export failed ({e}).")


# ==============================================================================
# 9. MAIN SIMULATION
# ==============================================================================

def run_simulation():
    np.random.seed(random_seed)

    # ---- validate / clip user parameters -----------------------------------
    L = float(np.clip(fiber_length, 1.0, 50000.0))
    P = float(np.clip(power, 1e-3, 1.0))

    # ---- derived fiber parameters -------------------------------------------
    fp = compute_fiber_parameters(wavelength, core_diameter, NA)
    a, n1, Delta, k0, V, w0 = fp["a"], fp["n1"], fp["Delta"], fp["k0"], fp["V"], fp["w0"]
    print(f"Fiber params: n1={n1:.5f}, Delta={Delta:.5f}, V={V:.2f}, w0={w0*1e6:.2f} um")

    # ---- computational grid ---------------------------------------------------
    window = window_factor * core_diameter
    x = np.linspace(-window / 2, window / 2, grid_size)
    y = np.linspace(-window / 2, window / 2, grid_size)
    dx = x[1] - x[0]
    dy = dx
    X, Y = np.meshgrid(x, y)

    # ---- modal basis -----------------------------------------------------------
    mode_list, n_available = generate_guided_modes(n_modes, k0, n1, NA, a)
    N = len(mode_list)
    mode_fields = build_mode_basis(mode_list, X, Y, w0, dx, dy)
    betas = propagation_constants(mode_list, k0, n1, NA, a)
    print(f"Using {N} guided modes (of {n_available} available), "
          f"mode groups up to q={mode_list[-1][0]+mode_list[-1][1]}")

    # ---- launch field & modal decomposition ------------------------------------
    E_launch = gaussian_launch_field(X, Y, launch_offset_x, launch_offset_y,
                                      input_beam_waist, k0,
                                      launch_tilt_x_deg, launch_tilt_y_deg)
    A0 = decompose_into_modes(E_launch, mode_fields, dx, dy)
    A0 = A0 * np.sqrt(P / np.sum(np.abs(A0)**2))     # normalize to launched power

    # ---- loss & nonlinearity setup ----------------------------------------------
    alpha_lin = attenuation_dB_per_km * np.log(10) / 10.0 / 1000.0   # [1/m]
    L_eff = (1.0 - np.exp(-alpha_lin * L)) / alpha_lin if alpha_lin > 0 else L
    atten_amp = np.exp(-alpha_lin * L / 2.0)                          # amplitude atten.

    Aeff = np.pi * w0**2
    gamma_kerr = 2.0 * np.pi * n2_silica / (wavelength * Aeff)        # [1/(W*m)]

    # ---- perturbation strengths (grow with fiber length) -------------------------
    L_km = L / 1000.0
    coupling_strength = coupling_coefficient * L_km * (1.0 + power_coupling_enhancement * P)
    env_phase_std = env_phase_coefficient * np.sqrt(L_km)
    print(f"Coupling strength/frame = {coupling_strength:.4f} rad, "
          f"env phase std/frame = {env_phase_std:.4f} rad")

    # ---- preallocate frame stacks -------------------------------------------------
    I_nf_stack = np.zeros((n_frames, grid_size, grid_size), dtype=np.float32)
    I_ff_stack = np.zeros((n_frames, far_field_pad, far_field_pad), dtype=np.float32)

    C_cum = np.eye(N, dtype=np.complex128)
    phi_env_cum = np.zeros(N)

    print("Running temporal evolution loop...")
    for t in range(n_frames):
        # -- random mode coupling step (unitary, power-conserving) --
        H_step = random_hermitian(N)
        dC = expm(1j * coupling_strength * H_step)
        C_cum = dC @ C_cum

        # -- environmental phase random walk --
        phi_env_cum = phi_env_cum + np.random.randn(N) * env_phase_std

        # -- static modal dispersion + environmental phase, with loss --
        phase_total = betas * L + phi_env_cum
        A_lin = A0 * np.exp(1j * phase_total) * atten_amp

        # -- random mode coupling redistributes power/phase among modes --
        A_mixed = C_cum @ A_lin

        # -- weak Kerr self-phase-modulation (power & length dependent) --
        if enable_kerr:
            phi_NL = kerr_strength_multiplier * gamma_kerr * np.abs(A_mixed)**2 * L_eff
            A_t = A_mixed * np.exp(1j * phi_NL)
        else:
            A_t = A_mixed

        # -- synthesize near field & compute far field --
        E_nf = np.einsum('m,mij->ij', A_t, mode_fields)
        I_nf = np.abs(E_nf)**2
        I_ff = compute_far_field(E_nf, far_field_pad)

        I_nf_stack[t] = I_nf
        I_ff_stack[t] = I_ff

        if (t + 1) % 50 == 0 or t == 0:
            print(f"  frame {t+1}/{n_frames}")

    # ---- metrics -----------------------------------------------------------------
    core_mask = (X**2 + Y**2) <= a**2

    fx = np.fft.fftshift(np.fft.fftfreq(far_field_pad, d=dx))
    FX, FY = np.meshgrid(fx, fx)
    theta_map = np.arcsin(np.clip(wavelength * np.sqrt(FX**2 + FY**2), 0, 1))
    ff_mask = theta_map <= np.arcsin(min(NA * 1.3, 0.999))

    contrast_nf = np.array([speckle_contrast(I_nf_stack[t], core_mask) for t in range(n_frames)])
    contrast_ff = np.array([speckle_contrast(I_ff_stack[t], ff_mask) for t in range(n_frames)])

    corr_nf_ref = np.array([pearson_corr(I_nf_stack[t][core_mask], I_nf_stack[0][core_mask])
                             for t in range(n_frames)])
    corr_ff_ref = np.array([pearson_corr(I_ff_stack[t][ff_mask], I_ff_stack[0][ff_mask])
                             for t in range(n_frames)])

    times = np.arange(n_frames) * time_per_frame
    tau_nf, cinf_nf = fit_decorrelation_time(times, corr_nf_ref)
    tau_ff, cinf_ff = fit_decorrelation_time(times, corr_ff_ref)
    print(f"Decorrelation time (near field): {tau_nf*1000:.2f} ms")
    print(f"Decorrelation time (far field):  {tau_ff*1000:.2f} ms")

    results = dict(
        X=X, Y=Y, x=x, y=y, dx=dx, dy=dy, theta_map=theta_map, fx=fx,
        mode_list=mode_list, betas=betas, mode_fields=mode_fields,
        I_nf_stack=I_nf_stack, I_ff_stack=I_ff_stack,
        contrast_nf=contrast_nf, contrast_ff=contrast_ff,
        corr_nf_ref=corr_nf_ref, corr_ff_ref=corr_ff_ref,
        times=times, tau_nf=tau_nf, tau_ff=tau_ff, cinf_nf=cinf_nf, cinf_ff=cinf_ff,
        core_mask=core_mask, ff_mask=ff_mask, fiber_params=fp,
        L=L, P=P,
    )
    return results


# ==============================================================================
# 10. PLOTTING
# ==============================================================================

def plot_field_examples(stack, x_axis, y_axis, indices, title, xlabel, ylabel,
                         fname, cmap="inferno"):
    n = len(indices)
    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 4))
    if n == 1:
        axes = [axes]
    vmax = np.percentile(stack, 99.5)
    for ax, idx in zip(axes, indices):
        im = ax.imshow(stack[idx],
                        extent=[x_axis[0], x_axis[-1], y_axis[0], y_axis[-1]],
                        origin="lower", cmap=cmap, vmin=0, vmax=vmax)
        ax.set_title(f"{title} — frame {idx}")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        fig.colorbar(im, ax=ax, label="Intensity (a.u.)", fraction=0.046, pad=0.04)
    plt.tight_layout()
    plt.savefig(fname, dpi=200)
    plt.show()


def plot_correlation(results, fname):
    times = results["times"]
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    ax.plot(times, results["corr_nf_ref"], color="tab:blue", lw=1.4, label="Near-field correlation")
    ax.plot(times, results["corr_ff_ref"], color="tab:red", lw=1.4, label="Far-field correlation")
    if not np.isnan(results["tau_nf"]):
        ax.plot(times, exp_decay(times, results["tau_nf"], results["cinf_nf"]),
                 "--", color="navy", lw=1.2, label=f"NF fit (τ={results['tau_nf']*1000:.1f} ms)")
    if not np.isnan(results["tau_ff"]):
        ax.plot(times, exp_decay(times, results["tau_ff"], results["cinf_ff"]),
                 "--", color="darkred", lw=1.2, label=f"FF fit (τ={results['tau_ff']*1000:.1f} ms)")
    ax.axhline(1 / np.e, ls=":", color="gray", label="1/e threshold")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Correlation coefficient g(t)")
    ax.set_title(f"Speckle decorrelation — L = {results['L']:.0f} m, P = {results['P']*1000:.1f} mW")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(fname, dpi=200)
    plt.show()


def plot_speckle_contrast(results, fname):
    fig, ax = plt.subplots(figsize=(7.5, 5.0))
    frames = np.arange(len(results["contrast_nf"]))
    ax.plot(frames, results["contrast_nf"], color="tab:blue", lw=1.2, label="Near-field contrast")
    ax.plot(frames, results["contrast_ff"], color="tab:red", lw=1.2, label="Far-field contrast")
    ax.axhline(np.mean(results["contrast_nf"]), ls="--", color="navy", alpha=0.6)
    ax.axhline(np.mean(results["contrast_ff"]), ls="--", color="darkred", alpha=0.6)
    ax.set_xlabel("Frame number")
    ax.set_ylabel("Speckle contrast  C = σ(I)/⟨I⟩")
    ax.set_title("Speckle contrast evolution")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(fname, dpi=200)
    plt.show()


def plot_mode_overview(results, fname):
    """Overview figure: launch spot, a few low-order mode fields, and the
    propagation-constant spectrum."""
    mode_fields = results["mode_fields"]
    betas = results["betas"]
    x, y = results["x"], results["y"]
    fig, axes = plt.subplots(1, 4, figsize=(17, 4))
    for i, ax in enumerate(axes[:3]):
        idx = [0, 2, 5][i]
        m, n = results["mode_list"][idx]
        im = ax.imshow(np.abs(mode_fields[idx])**2,
                        extent=[x[0]*1e6, x[-1]*1e6, y[0]*1e6, y[-1]*1e6],
                        origin="lower", cmap="viridis")
        ax.set_title(f"HG mode (m={m}, n={n})")
        ax.set_xlabel("x (µm)"); ax.set_ylabel("y (µm)")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    ax4 = axes[3]
    q = [m + n for (m, n) in results["mode_list"]]
    ax4.plot(q, betas, "o", ms=3)
    ax4.set_xlabel("Mode group number q = m+n")
    ax4.set_ylabel(r"Propagation constant $\beta$ (rad/m)")
    ax4.set_title("Modal propagation-constant spectrum")
    ax4.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(fname, dpi=200)
    plt.show()


# ==============================================================================
# 11. MAIN ENTRY POINT
# ==============================================================================

def main():
    os.makedirs(output_dir, exist_ok=True)
    nf_png_dir = os.path.join(output_dir, "frames_nearfield")
    ff_png_dir = os.path.join(output_dir, "frames_farfield")

    print("=" * 70)
    print("GRIN MMF CW Dynamic Speckle Simulation")
    print("=" * 70)

    results = run_simulation()

    # ---- 1 & 2: representative near-field / far-field images -------------------
    x_um = results["x"] * 1e6
    y_um = results["y"] * 1e6
    plot_field_examples(results["I_nf_stack"], x_um, y_um, [0, n_frames // 2, n_frames - 1],
                         "Near field", "x (µm)", "y (µm)",
                         os.path.join(output_dir, "nearfield_examples.png"))

    theta_mrad = np.arcsin(np.clip(wavelength * results["fx"], -1, 1)) * 1e3
    plot_field_examples(results["I_ff_stack"], theta_mrad, theta_mrad,
                         [0, n_frames // 2, n_frames - 1],
                         "Far field", "θx (mrad)", "θy (mrad)",
                         os.path.join(output_dir, "farfield_examples.png"))

    plot_mode_overview(results, os.path.join(output_dir, "mode_basis_overview.png"))

    # ---- 3: temporal evolution — PNG frames, MP4, GIF ---------------------------
    print("Saving PNG frame sequences...")
    rgb_nf, vmax_nf = colorize_stack(results["I_nf_stack"])
    rgb_ff, vmax_ff = colorize_stack(results["I_ff_stack"])
    save_png_frames(results["I_nf_stack"], vmax_nf, nf_png_dir, "nearfield")
    save_png_frames(results["I_ff_stack"], vmax_ff, ff_png_dir, "farfield")

    print("Encoding videos / GIFs...")
    save_mp4(rgb_nf, os.path.join(output_dir, "nearfield_video.mp4"), fps=video_fps)
    save_mp4(rgb_ff, os.path.join(output_dir, "farfield_video.mp4"), fps=video_fps)
    save_gif(rgb_nf, os.path.join(output_dir, "nearfield_animation.gif"), fps=video_fps)
    save_gif(rgb_ff, os.path.join(output_dir, "farfield_animation.gif"), fps=video_fps)

    # ---- 4: quantitative metrics -------------------------------------------------
    plot_correlation(results, os.path.join(output_dir, "correlation_vs_frame.png"))
    plot_speckle_contrast(results, os.path.join(output_dir, "speckle_contrast.png"))

    print("=" * 70)
    print(f"Mean near-field speckle contrast: {np.mean(results['contrast_nf']):.3f}")
    print(f"Mean far-field speckle contrast:  {np.mean(results['contrast_ff']):.3f}")
    print(f"Decorrelation time (near field):  {results['tau_nf']*1000:.2f} ms")
    print(f"Decorrelation time (far field):   {results['tau_ff']*1000:.2f} ms")
    print(f"All outputs saved under: {os.path.abspath(output_dir)}")
    print("=" * 70)

    return results


if __name__ == "__main__":
    sim_results = main()