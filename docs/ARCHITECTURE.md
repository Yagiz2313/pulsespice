# PulseSPICE Engine Architecture & Numerical Methods

This document details the mathematical formulations, semiconductor device models, sparse linear algebra, and adaptive time-integration algorithms implemented in the **PulseSPICE C++14 Core**.

---

## 1. Modified Nodal Analysis (MNA) Formulation

Every circuit with $N$ non-ground voltage nodes and $M$ branch-current elements (`V`, `L`, `E`, `H`) is assembled into a $(N + M) \times (N + M)$ block system:

$$\begin{bmatrix} G & B \\ C & D \end{bmatrix} \begin{bmatrix} \mathbf{v} \\ \mathbf{j} \end{bmatrix} = \begin{bmatrix} \mathbf{i}_s \\ \mathbf{e}_s \end{bmatrix}$$

- **$G \in \mathbb{R}^{N \times N}$**: Conductance / Jacobian stamps from resistors, VCCS (`G`), linearized diodes, BJTs, MOSFETs, switches, and dynamic capacitor companion conductances.
- **$B, C$**: Incidence matrices connecting branch currents $\mathbf{j}$ (voltage sources, inductors, VCVS, CCVS) to node KCL equations and constitutive branch constraints.
- **$D \in \mathbb{R}^{M \times M}$**: Inductive companion impedances ($-\frac{\alpha L}{\Delta t}$ on diagonals, $-\frac{\alpha M_{ij}}{\Delta t}$ on off-diagonals for mutual coupling `K1 L1 L2 k`).

---

## 2. Hybrid Sparse / Dense LU Linear Solver

PulseSPICE implements **both** dense and sparse direct solvers in `core/src/linalg.cpp` (real and complex variants):

- **Dense LU with Partial Pivoting + Iterative Refinement** (`mna_size < 128`):
  - Cache-friendly contiguous row-major factorization followed by one `long double` residual iterative refinement pass, achieving $\sim 10^{-15}$ KCL residual.
- **Row-Oriented Sparse LU with Threshold Markowitz Tie-Breaking** (`mna_size >= 128`):
  - Maintains compressed sorted sparse rows and dynamic column-to-row adjacency lists.
  - Exploits the invariant that columns $< k$ are eliminated, enabling $O(1)$ front-of-row lookup for column $k$.
  - Uses a **0.1 partial-pivoting threshold** combined with **minimum row degree (Markowitz) tie-breaking** to balance numerical stability against fill-in growth.
  - Uses a dense scatter/gather workspace per elimination row to avoid hash-map allocation overhead.

---

## 3. Nonlinear Semiconductor Models & Convergence Aids

### 3.1 Physical Models (`core/src/devices.cpp`)
1. **Shockley Diode (`D`)**:
   - Exponential forward law $I_d = I_S (e^{V_j / (N V_T)} - 1)$ with C1 linear extension above $\exp(40)$ to prevent floating-point overflow.
   - Reverse avalanche breakdown (`BV`, `IBV`).
   - Exact intrinsic series resistance `RS` resolved via safeguarded 1-D inner Newton-Raphson ($V_j + R_S I_d(V_j) = V_d$), yielding exact $g_{\text{eff}} = \frac{g_d}{1 + R_S g_d}$ without adding auxiliary matrix nodes.
   - Voltage-dependent junction depletion capacitance $C_j(V_j)$ + diffusion transit capacitance $\tau_T g_d$.
2. **BJT Ebers-Moll + Early Effect (`Q` — NPN & PNP)**:
   - Unified polarity-normalized formulation ($s = +1$ NPN, $s = -1$ PNP) with forward/reverse exponential junctions, Early base-width modulation $q_b = (1 - V_{BC}/V_{AF})^{-1}$, exact 2×2 analytical Jacobian partials, and `CJE`/`CJC`/`TF`/`TR` dynamic capacitances.
3. **MOSFET Shichman-Hodges Level-1 (`M` — NMOS & PMOS)**:
   - Cutoff, Triode (Linear), and Saturation regimes with channel-length modulation (`LAMBDA`), exact analytical $g_m$ and $g_{ds}$, automatic drain-source reversal handling ($V_{DS} < 0$), and overlap capacitances (`CGS`, `CGD`).
4. **Smooth Voltage-Controlled Switch (`S`)**:
   - $C^\infty$ log-conductance interpolation via $\tanh\left(\frac{V_{\text{ctrl}} - V_T}{V_H}\right)$ between $1/R_{\text{OFF}}$ and $1/R_{\text{ON}}$ with exact cross-derivative $\frac{\partial I}{\partial V_{\text{ctrl}}}$, eliminating chatter in high-frequency SMPS converters.

### 3.2 3-Tier SPICE DC Convergence Ladder (`core/src/solver.cpp`)
1. **Direct Damped Newton-Raphson** with SPICE3 **`pnjlim`** (junction voltage limiting around $V_{\text{crit}} = N V_T \ln\frac{N V_T}{\sqrt{2} I_S}$) and **`fetlim`**.
2. **Gmin Stepping**: Sweeps shunt conductance $G_{\min}$ logarithmically from $10^{-3}\text{ S} \to 10^{-12}\text{ S}$ while warm-starting each step from the previous solution.
3. **Source Stepping**: Adaptively ramps independent source scaling $\alpha: 0 \to 1$, halving step size on failure and recovering cleanly on strongly nonlinear or bistable circuits.

---

## 4. Adaptive Transient Integration & LTE Control

PulseSPICE supports three implicit companion-model integrators:
- **Backward Euler (BE)**: First-order, L-stable, numerically damped (ideal for stiff switching).
- **Trapezoidal (TRAP)**: Second-order, A-stable, zero numerical damping (ideal for resonators/oscillators).
- **Variable-Step Gear-2 (BDF2)**: Second-order, stiffly stable with variable step ratio $r = \Delta t_n / \Delta t_{n-1}$:
  $$a_0 = \frac{1 + 2r}{1 + r}, \quad a_1 = -(1 + r), \quad a_2 = \frac{r^2}{1 + r}$$

### Local Truncation Error (LTE) Controller
- Pre-collects exact waveform **breakpoints** (`PULSE` rise/fall/width corners, `PWL` vertices, `EXP` delays) so switching transitions are never skipped.
- Estimates second-order divided-difference LTE on all node voltages and inductor branch currents; rejects & shrinks $\Delta t$ when $\text{LTE} > \text{tol}$ or NR fails, and expands $\Delta t$ smoothly in quiet segments.

---

## 5. Spectral FFT & Multi-Threaded Monte Carlo

- **Radix-2 Cooley-Tukey FFT (`core/src/fft.cpp`)**: Resamples non-uniform adaptive transient waveforms onto a uniform power-of-2 grid, applies a Hann window (compensated for coherent gain and ENBW = 1.5 bins), uses parabolic sub-bin peak interpolation for exact fundamental frequency, and reports **THD (%)**, **THD (dB)**, **SNR**, **SINAD**, and **ENOB**.
- **Multi-Threaded Monte Carlo (`core/src/montecarlo.cpp`)**: Perturbs components with per-element `tol=` (Gaussian $3\sigma$ or Uniform) across all logical CPU threads (`CreateThread` on Windows MinGW / `std::thread` on POSIX/MSVC), aggregating ghost traces, $\pm 1\sigma$/min-max waveform envelopes, and figure-of-merit histograms.
