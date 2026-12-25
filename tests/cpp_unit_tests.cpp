#include "pulsespice/fft.hpp"
#include "pulsespice/linalg.hpp"
#include "pulsespice/montecarlo.hpp"
#include "pulsespice/parser.hpp"
#include "pulsespice/solver.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>

using namespace pulsespice;

namespace {

int g_pass = 0;
int g_fail = 0;

void expectNear(const std::string& name, double got, double expected, double tol) {
    double err = std::fabs(got - expected);
    if (std::isfinite(got) && err <= tol) {
        ++g_pass;
        std::cout << "  [PASS] " << name << " (got=" << std::setprecision(7) << got
                  << ", expected=" << expected << ", err=" << err << ")\n";
    } else {
        ++g_fail;
        std::cout << "  [FAIL] " << name << " (got=" << got
                  << ", expected=" << expected << ", err=" << err << ", tol=" << tol << ")\n";
    }
}

void expectTrue(const std::string& name, bool cond) {
    if (cond) {
        ++g_pass;
        std::cout << "  [PASS] " << name << "\n";
    } else {
        ++g_fail;
        std::cout << "  [FAIL] " << name << "\n";
    }
}

void testSparseMatchesDense() {
    std::cout << "\n1) Sparse LU vs Dense LU Accuracy & Scaling:\n";
    auto pts = runSparseVsDenseBenchmark({32, 128, 256});
    for (const auto& p : pts) {
        expectNear("Sparse==Dense N=" + std::to_string(p.nodes), p.max_diff, 0.0, 1e-10);
    }
}

void testRcAnalytical() {
    std::cout << "\n2) RC Low-Pass Exact Analytical Transient & AC Bode:\n";
    const std::string net = R"(
* RC Low-Pass Exact Analytical Test
V1 in 0 PULSE(0 5 0 1n 1n 10m 20m) AC 1 0
R1 in out 1k
C1 out 0 1u
.ac dec 40 10 100k
.tran 20u 5m
.end
)";
    auto pr = parseNetlist(net);
    expectTrue("RC netlist parsed", pr.ok);
    auto res = runCircuitAnalyses(pr.circuit);
    expectTrue("RC AC converged", res.has_ac && res.ac.converged);
    expectTrue("RC TRAN converged", res.has_tran && res.tran.converged);

    // Check exact AC response at every point: H(jw) = 1 / (1 + j*w*R*C)
    double rc = 1e3 * 1e-6; // 1 ms
    double max_mag_err = 0.0, max_ph_err = 0.0;
    const auto& tr = res.ac.node_traces["out"];
    for (size_t i = 0; i < res.ac.frequencies.size(); ++i) {
        double w = kTwoPi * res.ac.frequencies[i];
        double exact_mag = 1.0 / std::sqrt(1.0 + w * w * rc * rc);
        double exact_ph = -std::atan(w * rc) * 180.0 / kPi;
        max_mag_err = std::max(max_mag_err, std::fabs(tr.mag_linear[i] - exact_mag));
        max_ph_err = std::max(max_ph_err, std::fabs(tr.phase_deg[i] - exact_ph));
    }
    expectNear("RC AC max magnitude error", max_mag_err, 0.0, 1e-7);
    expectNear("RC AC max phase error (deg)", max_ph_err, 0.0, 1e-5);

    // Check exact transient step response V(t) = 5*(1 - exp(-t/RC))
    double max_tran_err = 0.0;
    const auto& vout = res.tran.node_voltages["out"];
    for (size_t i = 0; i < res.tran.time.size(); ++i) {
        double t = res.tran.time[i];
        if (t < 2e-6) continue;
        double exact_v = 5.0 * (1.0 - std::exp(-t / rc));
        max_tran_err = std::max(max_tran_err, std::fabs(vout[i] - exact_v));
    }
    expectNear("RC TRAN max step error (V)", max_tran_err, 0.0, 5e-3);
}

void testShockleyDiodeExact() {
    std::cout << "\n3) Nonlinear Shockley Diode Exact Transcendental Check:\n";
    // 5V -> 1k -> Diode(IS=1e-14, N=1.0) -> GND
    // Exact check: V_d + R * IS * (exp(V_d / Vt) - 1) == 5.0
    const std::string net = R"(
* Diode Exact Check
V1 in 0 5
R1 in d 1k
D1 d 0 DMOD
.model DMOD D(IS=1e-14 N=1.0 RS=0)
.op
.end
)";
    auto pr = parseNetlist(net);
    expectTrue("Diode netlist parsed", pr.ok);
    auto op = solveOperatingPoint(pr.circuit);
    expectTrue("Diode OP converged", op.converged);
    double vd = op.node_voltages["d"];
    double id_calc = 1e-14 * (std::exp(vd / kThermalVoltage) - 1.0);
    double kvl_err = std::fabs(vd + 1000.0 * id_calc - 5.0);
    expectNear("Shockley KVL residual (V)", kvl_err, 0.0, 1e-8);
    expectTrue("Diode forward drop in realistic 0.65-0.75V range", vd > 0.65 && vd < 0.75);
}

void testMosfetLevel1Analytical() {
    std::cout << "\n4) MOSFET Level-1 Saturation Analytical Verification:\n";
    // Vdd=5V, Rd=500, Vgs=3V, Vto=1V, KP=2e-4, W=10u, L=1u -> beta=2e-3
    // Saturation: Id = 0.5 * beta * (Vgs-Vto)^2 = 4 mA -> Vd = 5 - 2 = 3V > Vov=2V
    const std::string net = R"(
* MOSFET Saturation Exact Test
Vdd vdd 0 5
Vg g 0 3
Rd vdd d 500
M1 d g 0 0 NMOS1 W=10u L=1u
.model NMOS1 NMOS(VTO=1.0 KP=2e-4 LAMBDA=0.0)
.op
.end
)";
    auto pr = parseNetlist(net);
    expectTrue("MOSFET netlist parsed", pr.ok);
    auto op = solveOperatingPoint(pr.circuit);
    expectTrue("MOSFET OP converged", op.converged);
    expectNear("MOSFET Drain Voltage V(d) exact 3.0V", op.node_voltages["d"], 3.0, 1e-6);
    expectNear("MOSFET Drain Current exact 4.0mA", -op.branch_currents["I(Vdd)"], 4e-3, 1e-8);
}

void testCoupledTransformerRatio() {
    std::cout << "\n5) Coupled Inductor / Ideal Transformer Voltage Ratio:\n";
    // L1=10mH, L2=40mH, k=0.999 -> turns ratio n = sqrt(L2/L1) = 2.0, Vsec / Vpri ~= 2*k = 1.998
    const std::string net = R"(
* Transformer AC Ratio Test
V1 in 0 AC 1 0
Rser in pri 1m
L1 pri 0 10m
L2 sec 0 40m
K1 L1 L2 0.999
Rload sec 0 100k
.ac lin 5 1k 5k
.end
)";
    auto pr = parseNetlist(net);
    expectTrue("Transformer netlist parsed", pr.ok);
    auto ac = solveAcAnalysis(pr.circuit);
    expectTrue("Transformer AC converged", ac.converged);
    double ratio = ac.node_traces["sec"].mag_linear.back() / ac.node_traces["pri"].mag_linear.back();
    expectNear("Transformer Vsec/Vpri ~= 2*k", ratio, 1.998, 5e-3);
}

void testSubcktAndMonteCarlo() {
    std::cout << "\n6) Hierarchical .subckt Sallen-Key + Multi-Threaded Monte Carlo:\n";
    const std::string net = R"(
* Sallen-Key Butterworth 10kHz
.subckt OPAMP inp inm out
Rin inp inm 10meg
Egain n1 0 inp inm 100k
Ro n1 out 50
.ends

Vin in 0 AC 1 0
R1 in n1 10k tol=2%
R2 n1 n2 10k tol=2%
C1 n1 out 2.2508n tol=5%
C2 n2 0 1.1254n tol=5%
X1 n2 out out OPAMP
.ac dec 40 100 1meg
.mc runs=60 seed=123
.end
)";
    auto pr = parseNetlist(net);
    expectTrue("Sallen-Key .subckt parsed", pr.ok);
    auto mc = runMonteCarlo(pr.circuit, "out", "ac");
    expectTrue("Monte Carlo succeeded all 60 runs", mc.ok && mc.runs_succeeded == 60);
    expectTrue("Monte Carlo produced metrics", !mc.metrics.empty());
    if (!mc.metrics.empty()) {
        // fc = 1 / (2*pi*10k*sqrt(2.2508n*1.1254n)) = 10000 Hz
        expectNear("Sallen-Key nominal -3dB cutoff ~= 10 kHz", mc.metrics[0].nominal, 10000.0, 200.0);
        expectTrue("Monte Carlo spread stddev > 50 Hz", mc.metrics[0].stddev > 50.0);
    }
}

} // namespace

int main() {
    std::cout << "=== PulseSPICE C++14 Core Verification Suite ===\n";
    testSparseMatchesDense();
    testRcAnalytical();
    testShockleyDiodeExact();
    testMosfetLevel1Analytical();
    testCoupledTransformerRatio();
    testSubcktAndMonteCarlo();

    std::cout << "\nSummary: " << g_pass << " passed, " << g_fail << " failed.\n";
    return (g_fail == 0) ? 0 : 1;
}
