"""
PulseSPICE Analytical Electrical-Electronics Physics Verification Suite.
Verifies the C++14 MNA/NR/LTE/FFT/Monte Carlo engine against closed-form EE theory.
"""

from __future__ import annotations
import math
import sys
import unittest
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

from pulsespice import Circuit, Engine, metrics  # noqa: E402


class TestPulseSpicePhysics(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.engine = Engine()
        cls.examples = REPO_ROOT / "examples"

    def test_01_power_conservation_kcl_kvl(self) -> None:
        """Total power delivered by sources equals total resistor dissipation (Tellegen's Theorem)."""
        ckt = (
            Circuit("Wheatstone Bridge Power Balance")
            .V("s", "in", 0, dc=10.0)
            .R("1", "in", "a", "1k")
            .R("2", "a", 0, "2.2k")
            .R("3", "in", "b", "3.3k")
            .R("4", "b", 0, "1.5k")
            .R("bridge", "a", "b", "4.7k")
            .op()
        )
        res = self.engine.run(ckt)
        op = res["op"]
        self.assertTrue(op["converged"])
        p_sum = sum(d["power_w"] for d in op["devices"])
        self.assertAlmostEqual(p_sum, 0.0, delta=1e-9, msg="Tellegen power conservation violated")
        self.assertLess(op["stats"]["max_kcl_residual"], 1e-12)

    def test_02_rc_lowpass_exact_step_and_bode(self) -> None:
        """RC low-pass matches exact V(t) = V0*(1 - exp(-t/RC)) and H(jw) = 1/(1+jwRC)."""
        R, C, V0 = 1000.0, 100e-9, 5.0
        tau = R * C
        fc_exact = 1.0 / (2.0 * math.pi * tau)

        res = self.engine.run(self.examples / "01_rc_step_and_bode.cir")
        # AC check
        ac = res["ac"]
        f = np.array(ac["frequencies"])
        mag = np.array(ac["node_traces"]["out"]["mag_linear"])
        exact_mag = 1.0 / np.sqrt(1.0 + (2.0 * math.pi * f * tau) ** 2)
        self.assertLess(float(np.max(np.abs(mag - exact_mag))), 1e-6)
        fc_meas = ac["metrics"]["out"]["cutoff_3db_hz"]
        self.assertAlmostEqual(fc_meas, fc_exact, delta=fc_exact * 0.005)

        # Transient step check (pulse starts at td=20u)
        t = np.array(res["tran"]["time"])
        v = np.array(res["tran"]["node_voltages"]["out"])
        mask = (t > 22e-6) & (t < 600e-6)
        exact_v = V0 * (1.0 - np.exp(-(t[mask] - 20e-6) / tau))
        max_err = float(np.max(np.abs(v[mask] - exact_v)))
        self.assertLess(max_err, 0.015)

    def test_03_rlc_second_order_resonance_and_overshoot(self) -> None:
        """Underdamped RLC matches analytical f0 = 1/(2*pi*sqrt(LC)), Q, and overshoot."""
        R, L, C = 31.6, 1e-3, 100e-9
        f0 = 1.0 / (2.0 * math.pi * math.sqrt(L * C))
        Q = (1.0 / R) * math.sqrt(L / C)
        zeta = 1.0 / (2.0 * Q)
        exact_overshoot_pct = 100.0 * math.exp(-math.pi * zeta / math.sqrt(1.0 - zeta ** 2))

        res = self.engine.run(self.examples / "02_rlc_underdamped.cir")
        ac_m = res["ac"]["metrics"]["out"]
        # Resonant peak of H(jw) for series RLC cap voltage is Q / sqrt(1 - 1/(4Q^2))
        exact_peak_db = 20.0 * math.log10(Q / math.sqrt(1.0 - 1.0 / (4.0 * Q * Q)))
        self.assertAlmostEqual(ac_m["peak_db"], exact_peak_db, delta=0.15)
        self.assertAlmostEqual(ac_m["peak_freq_hz"], f0 * math.sqrt(1.0 - 2 * zeta * zeta), delta=f0 * 0.03)

        os_meas = res["tran"]["metrics"]["out"]["overshoot_pct"]
        self.assertAlmostEqual(os_meas, exact_overshoot_pct, delta=1.5)

    def test_04_fullwave_bridge_rectifier_ripple(self) -> None:
        """Full-wave 4-diode bridge rectifies 12V AC to ~10.3V DC with realistic diode drop & ripple."""
        res = self.engine.run(self.examples / "03_fullwave_bridge_rectifier.cir")
        tm = res["tran"]["metrics"]["vout"]
        self.assertGreater(tm["max_v"], 10.4)
        self.assertLess(tm["max_v"], 11.4)  # 12V minus 2x forward diode drops
        self.assertGreater(tm["steady_mean_v"], 9.5)
        self.assertGreater(tm["steady_ripple_vpp"], 0.3)
        self.assertLess(tm["steady_ripple_vpp"], 2.0)

    def test_05_bjt_ce_amplifier_qpoint_and_ac_gain(self) -> None:
        """2N2222 Common-Emitter stage biases cleanly in Forward-Active region with >40 dB AC gain."""
        res = self.engine.run(self.examples / "04_bjt_ce_amplifier.cir")
        q_dev = next(d for d in res["op"]["devices"] if d["name"].lower() == "q1")
        self.assertEqual(q_dev["region"], "Forward-Active")
        self.assertGreater(q_dev["voltage"], 2.0)  # Vce healthy active margin
        self.assertGreater(res["ac"]["metrics"]["out"]["peak_db"], 40.0)
        # Small-signal linearity check when reducing input amplitude to 1 mV
        small_sig = self.engine.run(self.examples / "04_bjt_ce_amplifier.cir", params={"vin_amp": 1e-3})
        self.assertLess(small_sig["tran"]["spectra"]["out"]["thd_pct"], 2.5)

    def test_06_cmos_inverter_vtc_and_switching(self) -> None:
        """Matched CMOS inverter switches cleanly around Vdd/2 = 2.5V with rail-to-rail output."""
        res = self.engine.run(self.examples / "05_mosfet_cmos_inverter.cir")
        dc = res["dc"]
        vin = np.array(dc["sweep_values"])
        vout = np.array(dc["node_voltages"]["out"])
        self.assertGreater(vout[0], 4.99)
        self.assertLess(vout[-1], 0.01)
        # Find switching threshold where Vout crosses 2.5V
        idx = int(np.argmin(np.abs(vout - 2.5)))
        self.assertAlmostEqual(float(vin[idx]), 2.5, delta=0.15)

    def test_07_buck_smps_regulation(self) -> None:
        """100 kHz Buck DC-DC converter regulates 12V*0.45 -> ~5.0V steady state with exact inductor ripple."""
        res = self.engine.run(self.examples / "06_buck_smps_converter.cir")
        t = res["tran"]["time"]
        vout = res["tran"]["node_voltages"]["out"]
        il = res["tran"]["branch_currents"]["I(L1)"]
        v_steady = metrics.mean_value(t, vout, tail_frac=0.15)
        v_rip = metrics.ripple_vpp(t, vout, tail_frac=0.10)
        i_rip = metrics.ripple_vpp(t, il, tail_frac=0.10)
        # Ideal D*Vin = 5.4V; with MOSFET Ron, inductor DCR, and Schottky drop -> ~5.0-5.25V
        self.assertGreater(v_steady, 4.8)
        self.assertLess(v_steady, 5.35)
        self.assertLess(v_rip, 0.15)
        # Analytical triangular inductor ripple: dI = (Vin - Vout) * D / (Fsw * L) ~= 0.31 A
        dI_exact = (12.0 - v_steady) * 0.45 / (100e3 * 100e-6)
        self.assertAlmostEqual(i_rip, dI_exact, delta=0.08)
        # Verify adaptive LTE actually exercised step adaptation
        self.assertGreater(res["tran"]["stats"]["accepted_steps"], 500)

    def test_08_sallen_key_butterworth_exact_rolloff(self) -> None:
        """2nd-Order Sallen-Key Butterworth has exact fc=10kHz, -40 dB/dec slope, and ~4.3% overshoot."""
        res = self.engine.run(self.examples / "07_sallen_key_butterworth.cir")
        ac = res["ac"]
        fc = ac["metrics"]["out"]["cutoff_3db_hz"]
        self.assertAlmostEqual(fc, 10000.0, delta=60.0)

        # Check -40 dB/dec stopband roll-off (30 kHz to 100 kHz, below finite-GBW op-amp feedthrough zero)
        f = np.array(ac["frequencies"])
        db = np.array(ac["node_traces"]["out"]["mag_db"])
        db_30k = float(np.interp(30e3, f, db))
        db_100k = float(np.interp(100e3, f, db))
        slope_per_dec = (db_100k - db_30k) / math.log10(100e3 / 30e3)
        self.assertAlmostEqual(slope_per_dec, -40.0, delta=1.2)

        os_pct = res["tran"]["metrics"]["out"]["overshoot_pct"]
        self.assertAlmostEqual(os_pct, 4.32, delta=0.6)

    def test_09_wien_bridge_autonomous_oscillator(self) -> None:
        """Zero-input Wien-Bridge oscillator self-starts and locks near 1.0 kHz with low THD."""
        res = self.engine.run(self.examples / "08_wien_bridge_oscillator.cir")
        sp = res["tran"]["spectra"]["out"]
        self.assertTrue(sp["valid"])
        self.assertAlmostEqual(sp["fundamental_hz"], 1000.0, delta=20.0)
        self.assertGreater(sp["fundamental_vpeak"], 0.35)
        self.assertLess(sp["thd_pct"], 8.0)

    def test_10_coupled_transformer_turns_ratio(self) -> None:
        """Coupled transformer L1=10mH, L2=40mH, k=0.995 achieves ~1:2 voltage step-up."""
        res = self.engine.run(self.examples / "09_coupled_transformer.cir")
        ac = res["ac"]
        f = np.array(ac["frequencies"])
        sec_lin = np.array(ac["node_traces"]["sec"]["mag_linear"])
        pri_lin = np.array(ac["node_traces"]["pri"]["mag_linear"])
        idx_1k = int(np.argmin(np.abs(f - 1000.0)))
        ratio = float(sec_lin[idx_1k] / pri_lin[idx_1k])
        # Expected unloaded ratio = k * sqrt(L2/L1) = 0.995 * 2 = 1.99 (slightly loaded by 1k)
        self.assertAlmostEqual(ratio, 1.98, delta=0.04)

    def test_11_bjt_diff_pair_symmetry_and_gain(self) -> None:
        """Balanced BJT differential pair splits tail current 50/50 and amplifies cleanly."""
        res = self.engine.run(self.examples / "10_bjt_diff_pair.cir")
        op = res["op"]
        self.assertAlmostEqual(op["node_voltages"]["vout_p"], op["node_voltages"]["vout_n"], delta=1e-4)
        self.assertGreater(res["ac"]["metrics"]["vout_p"]["peak_db"], 35.0)
        self.assertLess(res["tran"]["spectra"]["vout_p"]["thd_pct"], 1.5)

    def test_12_parallel_monte_carlo_and_sparse_benchmark(self) -> None:
        """Multi-threaded Monte Carlo converges cleanly and Sparse LU outperforms Dense LU at N=600."""
        mc = self.engine.monte_carlo(self.examples / "07_sallen_key_butterworth.cir", runs=80, seed=42)
        self.assertTrue(mc["ok"])
        self.assertEqual(mc["runs_succeeded"], 80)
        fc_metric = mc["metrics"][0]
        self.assertAlmostEqual(fc_metric["mean"], 10000.0, delta=300.0)
        self.assertGreater(fc_metric["stddev"], 50.0)

        bench = self.engine.benchmark(nodes=(64, 256, 600))
        self.assertTrue(bench["ok"])
        p600 = bench["points"][-1]
        self.assertLess(p600["max_diff"], 1e-11)
        self.assertLess(p600["sparse_factor_nnz"], 0.05 * (p600["mna_dim"] ** 2))
        self.assertGreater(p600["speedup"], 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
