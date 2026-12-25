# PulseSPICE

A standalone C++14 SPICE3-compatible analog/mixed-signal circuit simulator with a Python SDK and a browser-based oscilloscope/Bode analysis studio.

The core solver has zero external C++ dependencies and implements Modified Nodal Analysis (MNA), a hybrid Dense/Sparse LU solver, physical nonlinear semiconductor models, adaptive Local Truncation Error (LTE) time integration, Radix-2 FFT spectral analysis, and multi-threaded Monte Carlo tolerance sweeps.

## Architecture

```mermaid
flowchart LR
    subgraph UI["Web Studio (HTML5 Canvas / SVG)"]
        ED["SPICE3 Netlist Editor & .param Sliders"]
        SC["Oscilloscope + Dual Cursors A/B + LTE Δt(t)"]
        BD["Bode Magnitude/Phase & Group Delay"]
        SP["Radix-2 FFT Spectrum (THD/SNR/ENOB)"]
        MC["Monte Carlo Envelope & Yield Histogram"]
    end

    subgraph PY["Python SDK & REST Server"]
        SDK["pulsespice.Circuit / Engine / metrics"]
        API["ThreadingHTTPServer REST API"]
    end

    subgraph CPP["C++14 Core (pulsespice)"]
        PAR["SPICE3 Parser + .subckt Flattener"]
        DEV["Device Models (D, BJT, MOSFET, Switch, K)"]
        MNA["Hybrid Dense / Sparse LU (Real & Complex)"]
        SOL["OP / DC / AC / Adaptive LTE TRAN"]
        FFT["Radix-2 Hann FFT"]
        MCT["Multi-Threaded Monte Carlo Pool"]
    end

    UI <--> API
    SDK --> CPP
    API --> SDK
    PAR --> SOL
    DEV --> SOL
    MNA --> SOL
    SOL --> FFT
    SOL --> MCT
```

## Capabilities

- **Netlist Parser**: Standard SPICE3 syntax, engineering suffixes (`f` to `T`), `.param` recursive arithmetic expressions, `.model`, hierarchical `.subckt`/`.ends` flattening, `.ic`, `.options`, inline component tolerances (`tol=`), and capacitor `ESR` / inductor `DCR` expansion.
- **Devices**: `R`, `C`, `L`, mutual inductance (`K`), independent `V`/`I` sources (`DC`, `AC`, `SIN`, `PULSE`, `PWL`, `EXP`, `CHIRP`), controlled sources (`E`, `G`, `F`, `H`), Shockley diode (`RS`, `BV`, `CJO`, `TT`), Ebers-Moll + Early BJT (`NPN`/`PNP`), Shichman-Hodges Level-1 MOSFET (`NMOS`/`PMOS`), and smooth `tanh` voltage-controlled switch (`S`).
- **Linear Algebra**: Dense LU with partial pivoting and iterative refinement for small circuits ($N < 128$), switching automatically to row-oriented Sparse LU with threshold Markowitz tie-breaking for larger networks ($N \ge 128$). Both real and complex MNA systems are supported.
- **DC Convergence**: Newton-Raphson with SPICE3 `pnjlim`/`fetlim` voltage limiting, backed by automatic Gmin stepping ($10^{-3}\text{ S} \to 10^{-12}\text{ S}$) and adaptive source stepping.
- **Transient & Frequency Analysis**: Trapezoidal, variable-step Gear-2 (BDF2), and Backward Euler integration with adaptive LTE step control and `PULSE`/`PWL` breakpoint alignment; Q-point linearized AC small-signal Bode sweeps with unwrapped phase and group delay; Radix-2 Hann-windowed FFT (`THD`, `SNR`, `SINAD`, `ENOB`).
- **Parallel Monte Carlo**: Multi-threaded tolerance sweeps (Gaussian $3\sigma$ and Uniform) across CPU cores, outputting waveform envelopes (`min`/`max`, `±1σ`) and scalar metric histograms.

See [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) for the mathematical formulations and companion models.

## Benchmarks

Measured on AMD Ryzen 5 3500U (GCC `-O3`, 2D resistive interconnect mesh):

| Nodes ($N$) | MNA Dim | Input NNZ | Sparse Factor NNZ | Dense LU (ms) | Sparse LU (ms) | Speedup | Max $\|\Delta x\|_\infty$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 32 | 33 | 114 | 184 | 0.012 | 0.037 | 0.32x | $2.58 \times 10^{-14}$ |
| 128 | 129 | 462 | 1,122 | 0.194 | 0.228 | 0.85x | $7.99 \times 10^{-15}$ |
| 256 | 257 | 928 | 2,862 | 1.038 | 0.532 | 1.95x | $2.71 \times 10^{-14}$ |
| 600 | 601 | 2,184 | 10,425 | 6.832 | 2.991 | 2.28x | $2.76 \times 10^{-14}$ |
| 800 | 801 | 2,916 | 13,235 | 12.491 | 3.344 | 3.74x | $8.22 \times 10^{-15}$ |

- **Parallel Monte Carlo**: 200 complex AC runs of the Sallen-Key Butterworth `.subckt` filter (36,200 complex MNA solves + 200 DC OP solves across 8 threads) complete in `278.8 ms` (`fc = 9999.81 Hz` nominal vs `10000 Hz` theoretical).
- **Verification**: 25 C++ unit tests and 12 Python analytical physics tests covering Tellegen power balance, closed-form RC/RLC responses, Shockley diode KVL, MOSFET Level-1 operating points, 100 kHz Buck SMPS inductor ripple, Sallen-Key Butterworth roll-off, Wien-Bridge self-oscillation, and coupled transformers.

## Build & Usage

### Build C++14 Engine and Run C++ Tests
```powershell
.\build.ps1
```
Or with CMake directly on Linux/macOS/Windows:
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
./build/pulsespice_tests
```

### Run Python Analytical Verification Suite
```powershell
$env:PYTHONPATH = ".\python"
python .\tests\verify_physics.py
```

### Start Interactive Studio
```powershell
.\run_studio.ps1
# Open http://127.0.0.1:8765
```

### CLI Usage
```powershell
.\build\pulsespice.exe run .\examples\04_bjt_ce_amplifier.cir --format json
.\build\pulsespice.exe mc .\examples\07_sallen_key_butterworth.cir --runs 200 --seed 42
.\build\pulsespice.exe bench --nodes 32,64,128,256,512,800
```

### Python SDK Example
```python
from pulsespice import Circuit, Engine

ckt = (
    Circuit("RC Low-Pass")
    .V("in", "in", 0, ac=1.0, waveform="PULSE(0 5 0 1n 1n 5m 10m)")
    .R("1", "in", "out", "1k", tol="2%")
    .C("1", "out", 0, "100n", tol="5%")
    .ac(sweep="dec", pts=40, fstart=10, fstop="1meg")
    .tran(tstep="5u", tstop="1m")
)

eng = Engine()
res = eng.run(ckt)
print("Cutoff (-3 dB):", res["ac"]["metrics"]["out"]["cutoff_3db_hz"], "Hz")

mc = eng.monte_carlo(ckt, runs=200, mode="ac", node="out")
print(f"Monte Carlo fc: {mc['metrics'][0]['mean']:.1f} +/- {mc['metrics'][0]['stddev']:.1f} Hz")
```

## Directory Structure

```text
pulsespice/
├── core/
│   ├── include/pulsespice/   # Headers (MNA, Sparse/Dense LU, parser, devices, FFT, MC)
│   └── src/                  # C++14 implementation
├── python/pulsespice/        # Circuit builder, Engine wrapper, metrics, Studio server
├── web/                      # Canvas Oscilloscope, Bode, FFT, Monte Carlo & Benchmark UI
├── examples/                 # 10 SPICE3 benchmark circuits
├── tests/                    # C++ unit tests and Python analytical verification suite
├── docs/ARCHITECTURE.md      # Numerical methods & device equations
├── CMakeLists.txt
├── build.ps1
└── run_studio.ps1
```

## License

MIT — see [LICENSE](LICENSE).
