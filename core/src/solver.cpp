#include "pulsespice/solver.hpp"
#include "pulsespice/devices.hpp"
#include "pulsespice/expr.hpp"
#include "pulsespice/fft.hpp"
#include "pulsespice/linalg.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <limits>
#include <set>

namespace pulsespice {

namespace {

// Node voltage helper: node 0 is ground (0.0), node k >= 1 is x[k - 1]
inline double nodeV(const std::vector<double>& x, int node) {
    return (node > 0 && node - 1 < static_cast<int>(x.size())) ? x[node - 1] : 0.0;
}

inline int mnaNode(int node) { return node - 1; }
inline int mnaBranch(const Circuit& ckt, int branch_idx) { return ckt.num_voltage_nodes + branch_idx; }

// Companion model state for a dynamic 2-terminal capacitive branch (linear C or nonlinear Cj)
struct CapHistory {
    double v_prev = 0.0;
    double i_prev = 0.0;
    double v_prev2 = 0.0;
    bool has_prev2 = false;
};

// Companion model state for an inductive branch (with mutual coupling support)
struct IndHistory {
    double i_prev = 0.0;
    double v_prev = 0.0;
    double i_prev2 = 0.0;
    bool has_prev2 = false;
};

// Tracks per-component nonlinear junction voltages & dynamic capacitance states during NR/Transient
struct EvalContext {
    bool is_transient = false;
    double time = 0.0;
    double dt = 0.0;
    double dt_prev = 0.0;
    double source_scale = 1.0;
    double gmin = 1e-12;
    double vt = kThermalVoltage;
    bool apply_limit = true;
    IntegrationMethod method = IntegrationMethod::TRAPEZOIDAL;
    int step_index = 0;

    // Optional DC sweep source override
    int override_src_idx = -1;
    double override_src_val = 0.0;

    // Last limited junction voltages per component (for pnjlim/fetlim)
    std::vector<double> dev_v1;
    std::vector<double> dev_v2;

    // History states for capacitors & device junction caps
    std::vector<CapHistory> cap_hist;      // indexed by component index (linear C)
    std::vector<CapHistory> jcap1_hist;    // diode C / BJT Cbe / MOSFET Cgs
    std::vector<CapHistory> jcap2_hist;    // BJT Cbc / MOSFET Cgd
    std::vector<IndHistory> ind_hist;      // indexed by component index (L)

    // Precomputed mutual inductance pairs: for each inductor component idx, list of (other_L_idx, M_ij)
    std::vector<std::vector<std::pair<int, double>>> mutuals;

    void init(const Circuit& ckt) {
        size_t nc = ckt.components.size();
        dev_v1.assign(nc, 0.0);
        dev_v2.assign(nc, 0.0);
        cap_hist.assign(nc, CapHistory());
        jcap1_hist.assign(nc, CapHistory());
        jcap2_hist.assign(nc, CapHistory());
        ind_hist.assign(nc, IndHistory());
        mutuals.assign(nc, {});

        vt = kBoltzmann * (ckt.options.temp_c + 273.15) / kElemCharge;

        for (const auto& c : ckt.components) {
            if (c.type == ComponentType::MUTUAL_K && c.ref_idx1 >= 0 && c.ref_idx2 >= 0) {
                double L1 = ckt.components[c.ref_idx1].value;
                double L2 = ckt.components[c.ref_idx2].value;
                double M = c.value * std::sqrt(std::max(0.0, L1 * L2));
                mutuals[c.ref_idx1].push_back(std::make_pair(c.ref_idx2, M));
                mutuals[c.ref_idx2].push_back(std::make_pair(c.ref_idx1, M));
            }
        }
    }
};

// Companion stamp for a capacitance C between nodes (np, nm)
void stampCapCompanion(RealMnaSystem& sys, int np, int nm, double C,
                       const CapHistory& h, IntegrationMethod method,
                       double dt, double dt_prev, int step_index) {
    if (C <= 0.0 || dt <= 0.0) return;

    double geq = 0.0;
    double ieq = 0.0; // current source from nm to np (added to RHS[np], subtracted from RHS[nm])

    if (method == IntegrationMethod::BACKWARD_EULER || step_index == 0) {
        // i_{n+1} = (C/dt) * v_{n+1} - (C/dt) * v_n
        geq = C / dt;
        ieq = geq * h.v_prev;
    } else if (method == IntegrationMethod::TRAPEZOIDAL) {
        // i_{n+1} = (2C/dt)*v_{n+1} - (2C/dt)*v_n - i_n
        geq = 2.0 * C / dt;
        ieq = geq * h.v_prev + h.i_prev;
    } else {
        // Variable-step Gear-2 (BDF2)
        if (!h.has_prev2 || dt_prev <= 0.0) {
            geq = C / dt;
            ieq = geq * h.v_prev;
        } else {
            double r = dt / dt_prev;
            double a0 = (1.0 + 2.0 * r) / (1.0 + r);
            double a1 = -(1.0 + r);
            double a2 = (r * r) / (1.0 + r);
            // (a0*v_{n+1} + a1*v_n + a2*v_{n-1}) * (C/dt) = i_{n+1}
            geq = a0 * C / dt;
            ieq = -(a1 * h.v_prev + a2 * h.v_prev2) * (C / dt);
        }
    }

    int rn = mnaNode(np);
    int rm = mnaNode(nm);
    if (rn >= 0) sys.add(rn, rn, geq);
    if (rm >= 0) sys.add(rm, rm, geq);
    if (rn >= 0 && rm >= 0) {
        sys.add(rn, rm, -geq);
        sys.add(rm, rn, -geq);
    }
    if (rn >= 0) sys.addRhs(rn, ieq);
    if (rm >= 0) sys.addRhs(rm, -ieq);
}

// Compute actual capacitor current at solved voltage v_new
double computeCapCurrent(double C, double v_new, const CapHistory& h,
                         IntegrationMethod method, double dt, double dt_prev, int step_index) {
    if (C <= 0.0 || dt <= 0.0) return 0.0;
    if (method == IntegrationMethod::BACKWARD_EULER || step_index == 0) {
        return (C / dt) * (v_new - h.v_prev);
    } else if (method == IntegrationMethod::TRAPEZOIDAL) {
        return (2.0 * C / dt) * (v_new - h.v_prev) - h.i_prev;
    } else {
        if (!h.has_prev2 || dt_prev <= 0.0) return (C / dt) * (v_new - h.v_prev);
        double r = dt / dt_prev;
        double a0 = (1.0 + 2.0 * r) / (1.0 + r);
        double a1 = -(1.0 + r);
        double a2 = (r * r) / (1.0 + r);
        return (C / dt) * (a0 * v_new + a1 * h.v_prev + a2 * h.v_prev2);
    }
}

void stampConductance(RealMnaSystem& sys, int np, int nm, double g) {
    int rn = mnaNode(np);
    int rm = mnaNode(nm);
    if (rn >= 0) sys.add(rn, rn, g);
    if (rm >= 0) sys.add(rm, rm, g);
    if (rn >= 0 && rm >= 0) {
        sys.add(rn, rm, -g);
        sys.add(rm, rn, -g);
    }
}

void stampCurrentSource(RealMnaSystem& sys, int np, int nm, double val) {
    // Current flows from np to nm -> leaves np (-val on RHS[np]), enters nm (+val on RHS[nm])
    int rn = mnaNode(np);
    int rm = mnaNode(nm);
    if (rn >= 0) sys.addRhs(rn, -val);
    if (rm >= 0) sys.addRhs(rm, val);
}

void stampVccs(RealMnaSystem& sys, int np, int nm, int ncp, int ncm, double gm) {
    // Current gm*(V(ncp)-V(ncm)) flows from np to nm
    int rn = mnaNode(np), rm = mnaNode(nm);
    int rcp = mnaNode(ncp), rcm = mnaNode(ncm);
    if (rn >= 0 && rcp >= 0) sys.add(rn, rcp, gm);
    if (rn >= 0 && rcm >= 0) sys.add(rn, rcm, -gm);
    if (rm >= 0 && rcp >= 0) sys.add(rm, rcp, -gm);
    if (rm >= 0 && rcm >= 0) sys.add(rm, rcm, gm);
}

bool shouldUseSparse(const Circuit& ckt) {
    if (ckt.options.force_sparse) return true;
    if (ckt.options.force_dense) return false;
    return ckt.mna_size() >= 128;
}

bool hasNonlinearDevices(const Circuit& ckt) {
    for (const auto& c : ckt.components) {
        if (c.type == ComponentType::DIODE ||
            c.type == ComponentType::BJT ||
            c.type == ComponentType::MOSFET ||
            c.type == ComponentType::VSWITCH) {
            return true;
        }
    }
    return false;
}

// Stamps the entire circuit MNA Jacobian & RHS at current iterate x_cur
void assembleMna(const Circuit& ckt,
                 const std::vector<double>& x_cur,
                 EvalContext& ctx,
                 RealMnaSystem& sys) {
    sys.clear();

    // Small diagonal gmin to ground on every voltage node prevents floating subcircuit singularities
    for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
        sys.add(mnaNode(n), mnaNode(n), ctx.gmin);
    }

    for (size_t idx = 0; idx < ckt.components.size(); ++idx) {
        const Component& c = ckt.components[idx];

        switch (c.type) {
            case ComponentType::RESISTOR: {
                double g = 1.0 / c.value;
                stampConductance(sys, c.nodes[0], c.nodes[1], g);
                break;
            }
            case ComponentType::CAPACITOR: {
                if (ctx.is_transient) {
                    stampCapCompanion(sys, c.nodes[0], c.nodes[1], c.value,
                                      ctx.cap_hist[idx], ctx.method, ctx.dt, ctx.dt_prev, ctx.step_index);
                } else {
                    // Open circuit in DC (tiny gmin conductance to prevent floating cap nodes)
                    stampConductance(sys, c.nodes[0], c.nodes[1], ctx.gmin);
                }
                break;
            }
            case ComponentType::INDUCTOR: {
                int np = c.nodes[0], nm = c.nodes[1];
                int rn = mnaNode(np), rm = mnaNode(nm);
                int rb = mnaBranch(ckt, c.branch_idx);
                if (rn >= 0) { sys.add(rn, rb, 1.0); sys.add(rb, rn, 1.0); }
                if (rm >= 0) { sys.add(rm, rb, -1.0); sys.add(rb, rm, -1.0); }

                if (!ctx.is_transient) {
                    // Short circuit in DC (tiny 1e-9 series resistance avoids V-source/L parallel singularity)
                    sys.add(rb, rb, -1e-9);
                } else {
                    // Companion model for L * di/dt + sum_j M_ij * di_j/dt = v_n+ - v_n-
                    double coeff = 0.0;
                    double rhs_ind = 0.0;
                    const auto& h = ctx.ind_hist[idx];

                    if (ctx.method == IntegrationMethod::BACKWARD_EULER || ctx.step_index == 0) {
                        coeff = 1.0 / ctx.dt;
                        // v_{n+1} - (L/dt)*i_{n+1} - sum (M/dt)*i_j_{n+1} = -(L/dt)*i_n - sum (M/dt)*i_j_n
                        sys.add(rb, rb, -c.value * coeff);
                        rhs_ind = -c.value * coeff * h.i_prev;
                        for (const auto& mp : ctx.mutuals[idx]) {
                            int j = mp.first;
                            double M = mp.second;
                            int rbj = mnaBranch(ckt, ckt.components[j].branch_idx);
                            sys.add(rb, rbj, -M * coeff);
                            rhs_ind -= M * coeff * ctx.ind_hist[j].i_prev;
                        }
                    } else if (ctx.method == IntegrationMethod::TRAPEZOIDAL) {
                        coeff = 2.0 / ctx.dt;
                        // v_{n+1} - (2L/dt)*i_{n+1} - sum (2M/dt)*i_j_{n+1} = -v_n - (2L/dt)*i_n - sum (2M/dt)*i_j_n
                        sys.add(rb, rb, -c.value * coeff);
                        rhs_ind = -h.v_prev - c.value * coeff * h.i_prev;
                        for (const auto& mp : ctx.mutuals[idx]) {
                            int j = mp.first;
                            double M = mp.second;
                            int rbj = mnaBranch(ckt, ckt.components[j].branch_idx);
                            sys.add(rb, rbj, -M * coeff);
                            rhs_ind -= M * coeff * ctx.ind_hist[j].i_prev;
                        }
                    } else {
                        // Variable-step Gear-2 (BDF2)
                        if (!h.has_prev2 || ctx.dt_prev <= 0.0) {
                            coeff = 1.0 / ctx.dt;
                            sys.add(rb, rb, -c.value * coeff);
                            rhs_ind = -c.value * coeff * h.i_prev;
                            for (const auto& mp : ctx.mutuals[idx]) {
                                int j = mp.first;
                                double M = mp.second;
                                int rbj = mnaBranch(ckt, ckt.components[j].branch_idx);
                                sys.add(rb, rbj, -M * coeff);
                                rhs_ind -= M * coeff * ctx.ind_hist[j].i_prev;
                            }
                        } else {
                            double r = ctx.dt / ctx.dt_prev;
                            double a0 = (1.0 + 2.0 * r) / (1.0 + r);
                            double a1 = -(1.0 + r);
                            double a2 = (r * r) / (1.0 + r);
                            double inv_dt = 1.0 / ctx.dt;
                            sys.add(rb, rb, -c.value * a0 * inv_dt);
                            rhs_ind = c.value * inv_dt * (a1 * h.i_prev + a2 * h.i_prev2);
                            for (const auto& mp : ctx.mutuals[idx]) {
                                int j = mp.first;
                                double M = mp.second;
                                int rbj = mnaBranch(ckt, ckt.components[j].branch_idx);
                                sys.add(rb, rbj, -M * a0 * inv_dt);
                                rhs_ind += M * inv_dt * (a1 * ctx.ind_hist[j].i_prev + a2 * ctx.ind_hist[j].i_prev2);
                            }
                        }
                    }
                    sys.addRhs(rb, rhs_ind);
                }
                break;
            }
            case ComponentType::MUTUAL_K:
                // Handled inside INDUCTOR stamping
                break;
            case ComponentType::VSOURCE: {
                int np = c.nodes[0], nm = c.nodes[1];
                int rn = mnaNode(np), rm = mnaNode(nm);
                int rb = mnaBranch(ckt, c.branch_idx);
                if (rn >= 0) { sys.add(rn, rb, 1.0); sys.add(rb, rn, 1.0); }
                if (rm >= 0) { sys.add(rm, rb, -1.0); sys.add(rb, rm, -1.0); }
                double val = c.value;
                if (static_cast<int>(idx) == ctx.override_src_idx) {
                    val = ctx.override_src_val;
                } else if (ctx.is_transient && c.waveform.type != WaveformType::NONE) {
                    val = c.waveform.eval(ctx.time, c.value);
                }
                sys.addRhs(rb, val * ctx.source_scale);
                break;
            }
            case ComponentType::ISOURCE: {
                double val = c.value;
                if (static_cast<int>(idx) == ctx.override_src_idx) {
                    val = ctx.override_src_val;
                } else if (ctx.is_transient && c.waveform.type != WaveformType::NONE) {
                    val = c.waveform.eval(ctx.time, c.value);
                }
                stampCurrentSource(sys, c.nodes[0], c.nodes[1], val * ctx.source_scale);
                break;
            }
            case ComponentType::VCVS: {
                int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                int rcp = mnaNode(c.nodes[2]), rcm = mnaNode(c.nodes[3]);
                int rb = mnaBranch(ckt, c.branch_idx);
                if (rn >= 0) { sys.add(rn, rb, 1.0); sys.add(rb, rn, 1.0); }
                if (rm >= 0) { sys.add(rm, rb, -1.0); sys.add(rb, rm, -1.0); }
                if (rcp >= 0) sys.add(rb, rcp, -c.value);
                if (rcm >= 0) sys.add(rb, rcm, c.value);
                break;
            }
            case ComponentType::VCCS: {
                stampVccs(sys, c.nodes[0], c.nodes[1], c.nodes[2], c.nodes[3], c.value);
                break;
            }
            case ComponentType::CCCS: {
                if (c.ref_idx1 >= 0) {
                    int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                    int rref = mnaBranch(ckt, ckt.components[c.ref_idx1].branch_idx);
                    if (rn >= 0) sys.add(rn, rref, c.value);
                    if (rm >= 0) sys.add(rm, rref, -c.value);
                }
                break;
            }
            case ComponentType::CCVS: {
                int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                int rb = mnaBranch(ckt, c.branch_idx);
                if (rn >= 0) { sys.add(rn, rb, 1.0); sys.add(rb, rn, 1.0); }
                if (rm >= 0) { sys.add(rm, rb, -1.0); sys.add(rb, rm, -1.0); }
                if (c.ref_idx1 >= 0) {
                    int rref = mnaBranch(ckt, ckt.components[c.ref_idx1].branch_idx);
                    sys.add(rb, rref, -c.value);
                }
                break;
            }
            case ComponentType::DIODE: {
                const DeviceModel& m = lookupModel(ckt, c.model_name, "D");
                double vd = nodeV(x_cur, c.nodes[0]) - nodeV(x_cur, c.nodes[1]);
                DiodeEval ev = evaluateDiode(c, m, vd, ctx.dev_v1[idx], ctx.apply_limit, ctx.vt, ctx.gmin);
                ctx.dev_v1[idx] = ev.vd_limited;

                stampConductance(sys, c.nodes[0], c.nodes[1], ev.gd);
                stampCurrentSource(sys, c.nodes[0], c.nodes[1], ev.ieq);

                if (ctx.is_transient && ev.cap > 0.0) {
                    stampCapCompanion(sys, c.nodes[0], c.nodes[1], ev.cap,
                                      ctx.jcap1_hist[idx], ctx.method, ctx.dt, ctx.dt_prev, ctx.step_index);
                }
                break;
            }
            case ComponentType::BJT: {
                const DeviceModel& m = lookupModel(ckt, c.model_name, "NPN");
                int nc = c.nodes[0], nb = c.nodes[1], ne = c.nodes[2];
                double vbe = nodeV(x_cur, nb) - nodeV(x_cur, ne);
                double vbc = nodeV(x_cur, nb) - nodeV(x_cur, nc);
                BjtEval ev = evaluateBjt(c, m, vbe, vbc, ctx.dev_v1[idx], ctx.dev_v2[idx],
                                         ctx.apply_limit, ctx.vt, ctx.gmin);
                ctx.dev_v1[idx] = ev.vbe_limited;
                ctx.dev_v2[idx] = ev.vbc_limited;

                // Linearized terminal currents entering C and B (E = -(C+B)):
                // Ic(v) = Ic0 + dic_dvbe*(vbe - vbe0) + dic_dvbc*(vbc - vbc0)
                // Ib(v) = Ib0 + dib_dvbe*(vbe - vbe0) + dib_dvbc*(vbc - vbc0)
                double ic_eq = ev.ic - ev.dic_dvbe * ev.vbe_limited - ev.dic_dvbc * ev.vbc_limited;
                double ib_eq = ev.ib - ev.dib_dvbe * ev.vbe_limited - ev.dib_dvbc * ev.vbc_limited;

                // Stamp Collector-Emitter current Ic from C to E
                stampVccs(sys, nc, ne, nb, ne, ev.dic_dvbe);
                stampVccs(sys, nc, ne, nb, nc, ev.dic_dvbc);
                stampCurrentSource(sys, nc, ne, ic_eq);

                // Stamp Base-Emitter current Ib from B to E
                stampVccs(sys, nb, ne, nb, ne, ev.dib_dvbe);
                stampVccs(sys, nb, ne, nb, nc, ev.dib_dvbc);
                stampCurrentSource(sys, nb, ne, ib_eq);

                if (ctx.is_transient) {
                    if (ev.cbe > 0.0) {
                        stampCapCompanion(sys, nb, ne, ev.cbe,
                                          ctx.jcap1_hist[idx], ctx.method, ctx.dt, ctx.dt_prev, ctx.step_index);
                    }
                    if (ev.cbc > 0.0) {
                        stampCapCompanion(sys, nb, nc, ev.cbc,
                                          ctx.jcap2_hist[idx], ctx.method, ctx.dt, ctx.dt_prev, ctx.step_index);
                    }
                }
                break;
            }
            case ComponentType::MOSFET: {
                const DeviceModel& m = lookupModel(ckt, c.model_name, "NMOS");
                int nd = c.nodes[0], ng = c.nodes[1], ns = c.nodes[2];
                double vgs = nodeV(x_cur, ng) - nodeV(x_cur, ns);
                double vds = nodeV(x_cur, nd) - nodeV(x_cur, ns);
                MosfetEval ev = evaluateMosfet(c, m, vgs, vds, ctx.dev_v1[idx], ctx.dev_v2[idx],
                                               ctx.apply_limit, ctx.gmin);
                ctx.dev_v1[idx] = ev.vgs_limited;
                ctx.dev_v2[idx] = ev.vds_limited;

                // Stamp Id from D to S: Id = gm*vgs + gds*vds + ieq
                stampVccs(sys, nd, ns, ng, ns, ev.gm);
                stampConductance(sys, nd, ns, ev.gds);
                stampCurrentSource(sys, nd, ns, ev.ieq);

                if (ctx.is_transient) {
                    if (ev.cgs > 0.0) {
                        stampCapCompanion(sys, ng, ns, ev.cgs,
                                          ctx.jcap1_hist[idx], ctx.method, ctx.dt, ctx.dt_prev, ctx.step_index);
                    }
                    if (ev.cgd > 0.0) {
                        stampCapCompanion(sys, ng, nd, ev.cgd,
                                          ctx.jcap2_hist[idx], ctx.method, ctx.dt, ctx.dt_prev, ctx.step_index);
                    }
                }
                break;
            }
            case ComponentType::VSWITCH: {
                const DeviceModel& m = lookupModel(ckt, c.model_name, "SW");
                int np = c.nodes[0], nm = c.nodes[1], ncp = c.nodes[2], ncm = c.nodes[3];
                double vsw = nodeV(x_cur, np) - nodeV(x_cur, nm);
                double vctrl = nodeV(x_cur, ncp) - nodeV(x_cur, ncm);
                SwitchEval ev = evaluateSwitch(c, m, vsw, vctrl);

                stampConductance(sys, np, nm, ev.gsw);
                stampVccs(sys, np, nm, ncp, ncm, ev.gm_ctrl);
                stampCurrentSource(sys, np, nm, ev.ieq);
                break;
            }
        }
    }
}

// Single Newton-Raphson solve at fixed time/options
bool solveNewtonRaphson(const Circuit& ckt,
                        EvalContext& ctx,
                        std::vector<double>& x,
                        SolverStats& stats,
                        int max_iter = -1) {
    const int dim = ckt.mna_size();
    if (static_cast<int>(x.size()) != dim) x.assign(dim, 0.0);

    bool nonlinear = hasNonlinearDevices(ckt);
    bool use_sparse = shouldUseSparse(ckt);
    RealMnaSystem sys(dim, use_sparse);

    int limit_iters = (max_iter > 0) ? max_iter : ckt.options.max_nr_iter;
    if (!nonlinear) limit_iters = 1;

    // Seed dev_v1/v2 from current guess x
    for (size_t i = 0; i < ckt.components.size(); ++i) {
        const auto& c = ckt.components[i];
        if (c.type == ComponentType::DIODE) {
            ctx.dev_v1[i] = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
        } else if (c.type == ComponentType::BJT) {
            ctx.dev_v1[i] = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[2]);
            ctx.dev_v2[i] = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[0]);
        } else if (c.type == ComponentType::MOSFET) {
            ctx.dev_v1[i] = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[2]);
            ctx.dev_v2[i] = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[2]);
        }
    }

    std::vector<double> x_next(dim, 0.0);
    LinearSolveInfo linfo;

    for (int iter = 0; iter < limit_iters; ++iter) {
        ctx.apply_limit = nonlinear && (iter > 0 || !ctx.is_transient);
        assembleMna(ckt, x, ctx, sys);

        if (!sys.solve(x_next, &linfo)) {
            return false;
        }
        ++stats.total_lu_solves;
        ++stats.total_nr_iters;
        stats.mna_size = dim;
        stats.used_sparse = linfo.used_sparse;
        if (linfo.input_nnz > 0) stats.matrix_nnz = linfo.input_nnz;
        if (linfo.factor_nnz > 0) stats.factor_nnz = linfo.factor_nnz;
        if (linfo.residual_inf > stats.max_kcl_residual) stats.max_kcl_residual = linfo.residual_inf;

        // Check for NaN/Inf
        for (double v : x_next) {
            if (!std::isfinite(v)) return false;
        }

        if (!nonlinear) {
            x = x_next;
            return true;
        }

        // Check convergence across all node voltages & branch currents
        // For DC OP/Sweep, tighten tolerance to achieve 10+ digit semiconductor KVL/KCL accuracy
        double rtol = ctx.is_transient ? ckt.options.reltol : std::min(ckt.options.reltol, 1e-7);
        double vtol = ctx.is_transient ? ckt.options.vntol : std::min(ckt.options.vntol, 1e-9);
        double atol = ctx.is_transient ? ckt.options.abstol : std::min(ckt.options.abstol, 1e-12);
        bool converged = true;
        for (int i = 0; i < dim; ++i) {
            double diff = std::fabs(x_next[i] - x[i]);
            double tol = (i < ckt.num_voltage_nodes)
                             ? (rtol * std::max(std::fabs(x_next[i]), std::fabs(x[i])) + vtol)
                             : (rtol * std::max(std::fabs(x_next[i]), std::fabs(x[i])) + atol);
            if (diff > tol) {
                converged = false;
                break;
            }
        }

        // Also check that device junction voltages were not artificially clamped on the last step
        if (converged) {
            for (size_t i = 0; i < ckt.components.size(); ++i) {
                const auto& c = ckt.components[i];
                if (c.type == ComponentType::DIODE) {
                    double vd_actual = nodeV(x_next, c.nodes[0]) - nodeV(x_next, c.nodes[1]);
                    if (std::fabs(vd_actual - ctx.dev_v1[i]) >
                        ckt.options.reltol * std::fabs(vd_actual) + ckt.options.vntol) {
                        converged = false;
                        break;
                    }
                } else if (c.type == ComponentType::BJT) {
                    double vbe = nodeV(x_next, c.nodes[1]) - nodeV(x_next, c.nodes[2]);
                    double vbc = nodeV(x_next, c.nodes[1]) - nodeV(x_next, c.nodes[0]);
                    if (std::fabs(vbe - ctx.dev_v1[i]) > ckt.options.reltol * std::fabs(vbe) + ckt.options.vntol ||
                        std::fabs(vbc - ctx.dev_v2[i]) > ckt.options.reltol * std::fabs(vbc) + ckt.options.vntol) {
                        converged = false;
                        break;
                    }
                }
            }
        }

        // Gentle damping only if stalling late in iterations
        if (iter > 40 && !converged) {
            for (int i = 0; i < dim; ++i) x[i] = 0.5 * (x[i] + x_next[i]);
        } else {
            x = x_next;
        }

        if (converged) return true;
    }

    return false;
}

// Robust DC solver with 3-tier SPICE convergence ladder:
// 1. Direct NR -> 2. Gmin Stepping -> 3. Source Stepping
bool solveDcRobust(const Circuit& ckt,
                   EvalContext& ctx,
                   std::vector<double>& x,
                   SolverStats& stats) {
    ctx.is_transient = false;
    ctx.source_scale = 1.0;
    ctx.gmin = ckt.options.gmin;

    // Tier 1: Direct Newton-Raphson
    if (solveNewtonRaphson(ckt, ctx, x, stats)) {
        stats.convergence_path = "direct_nr";
        return true;
    }

    // Tier 2: Gmin Stepping (1e-3 -> target gmin)
    std::vector<double> x_gm(ckt.mna_size(), 0.0);
    bool gmin_ok = true;
    for (double g = 1e-3; g >= ckt.options.gmin * 0.99; g *= 0.1) {
        ctx.gmin = std::max(g, ckt.options.gmin);
        if (!solveNewtonRaphson(ckt, ctx, x_gm, stats, 60)) {
            gmin_ok = false;
            break;
        }
        if (ctx.gmin <= ckt.options.gmin) break;
    }
    ctx.gmin = ckt.options.gmin;
    if (gmin_ok && solveNewtonRaphson(ckt, ctx, x_gm, stats)) {
        x = x_gm;
        stats.convergence_path = "gmin_stepping";
        return true;
    }

    // Tier 3: Source Stepping (ramp sources from 0% to 100%)
    std::vector<double> x_ss(ckt.mna_size(), 0.0);
    double scale = 0.0;
    double step = 0.1;
    bool ss_ok = true;
    for (int guard = 0; guard < 120 && scale < 1.0 - 1e-12; ++guard) {
        double next_scale = std::min(1.0, scale + step);
        ctx.source_scale = next_scale;
        std::vector<double> x_try = x_ss;
        if (solveNewtonRaphson(ckt, ctx, x_try, stats, 50)) {
            x_ss = x_try;
            scale = next_scale;
            step = std::min(0.25, step * 1.4);
        } else {
            step *= 0.5;
            if (step < 1e-5) {
                ss_ok = false;
                break;
            }
        }
    }
    ctx.source_scale = 1.0;
    if (ss_ok && solveNewtonRaphson(ckt, ctx, x_ss, stats)) {
        x = x_ss;
        stats.convergence_path = "source_stepping";
        return true;
    }

    return false;
}

void finalizeStats(SolverStats& stats, double elapsed_ms) {
    stats.solve_time_ms = elapsed_ms;
    if (stats.matrix_nnz > 0 && stats.factor_nnz >= stats.matrix_nnz) {
        stats.fill_in_pct = 100.0 * (stats.factor_nnz - stats.matrix_nnz) / static_cast<double>(stats.matrix_nnz);
    }
}

void populateDeviceOpDiagnostics(const Circuit& ckt,
                                 const std::vector<double>& x,
                                 const EvalContext& ctx,
                                 OpResult& res) {
    res.device_op.clear();
    double total_diss = 0.0;

    for (size_t i = 0; i < ckt.components.size(); ++i) {
        const Component& c = ckt.components[i];
        DevicePower dp;
        dp.name = c.name;

        switch (c.type) {
            case ComponentType::RESISTOR: {
                double v = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
                double cur = v / c.value;
                dp.type = "Resistor";
                dp.voltage = v;
                dp.current = cur;
                dp.power_w = v * cur;
                dp.region = "Linear";
                total_diss += std::max(0.0, dp.power_w);
                res.device_op.push_back(dp);
                break;
            }
            case ComponentType::VSOURCE: {
                double v = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
                double cur = x[mnaBranch(ckt, c.branch_idx)];
                dp.type = "VSource";
                dp.voltage = v;
                dp.current = cur;
                dp.power_w = v * cur; // negative = delivering power
                dp.region = (dp.power_w <= 0.0) ? "Delivering" : "Absorbing";
                res.device_op.push_back(dp);
                break;
            }
            case ComponentType::DIODE: {
                const auto& m = lookupModel(ckt, c.model_name, "D");
                double vd = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
                auto ev = evaluateDiode(c, m, vd, vd, false, ctx.vt, ckt.options.gmin);
                dp.type = "Diode";
                dp.voltage = vd;
                dp.current = ev.id;
                dp.power_w = vd * ev.id;
                dp.region = ev.region;
                total_diss += std::max(0.0, dp.power_w);
                res.device_op.push_back(dp);
                break;
            }
            case ComponentType::BJT: {
                const auto& m = lookupModel(ckt, c.model_name, "NPN");
                double vbe = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[2]);
                double vbc = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[0]);
                double vce = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[2]);
                auto ev = evaluateBjt(c, m, vbe, vbc, vbe, vbc, false, ctx.vt, ckt.options.gmin);
                dp.type = "BJT (" + toUpper(m.kind) + ")";
                dp.voltage = vce;
                dp.current = ev.ic;
                dp.power_w = vce * ev.ic + vbe * ev.ib;
                dp.region = ev.region;
                total_diss += std::max(0.0, dp.power_w);
                res.device_op.push_back(dp);
                break;
            }
            case ComponentType::MOSFET: {
                const auto& m = lookupModel(ckt, c.model_name, "NMOS");
                double vgs = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[2]);
                double vds = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[2]);
                auto ev = evaluateMosfet(c, m, vgs, vds, vgs, vds, false, ckt.options.gmin);
                dp.type = "MOSFET (" + toUpper(m.kind) + ")";
                dp.voltage = vds;
                dp.current = ev.id;
                dp.power_w = vds * ev.id;
                dp.region = ev.region;
                total_diss += std::max(0.0, dp.power_w);
                res.device_op.push_back(dp);
                break;
            }
            case ComponentType::VSWITCH: {
                const auto& m = lookupModel(ckt, c.model_name, "SW");
                double vsw = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
                double vctrl = nodeV(x, c.nodes[2]) - nodeV(x, c.nodes[3]);
                auto ev = evaluateSwitch(c, m, vsw, vctrl);
                dp.type = "Switch";
                dp.voltage = vsw;
                dp.current = ev.isw;
                dp.power_w = vsw * ev.isw;
                dp.region = ev.region;
                total_diss += std::max(0.0, dp.power_w);
                res.device_op.push_back(dp);
                break;
            }
            default:
                break;
        }
    }
    res.total_power_w = total_diss;
}

} // namespace

// ---------------- DC Operating Point ----------------

OpResult solveOperatingPoint(const Circuit& ckt, std::vector<double>* raw_solution_out) {
    OpResult res;
    auto t0 = std::chrono::high_resolution_clock::now();

    EvalContext ctx;
    ctx.init(ckt);

    std::vector<double> x(ckt.mna_size(), 0.0);
    // Apply .ic as initial guess if provided
    for (const auto& kv : ckt.initial_conditions) {
        auto it = ckt.node_map.find(toLower(kv.first));
        if (it != ckt.node_map.end() && it->second > 0) {
            x[it->second - 1] = kv.second;
        }
    }

    if (!solveDcRobust(ckt, ctx, x, res.stats)) {
        res.converged = false;
        res.error = "DC operating point failed to converge (direct NR, Gmin stepping, and source stepping exhausted).";
        return res;
    }

    res.converged = true;
    for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
        res.node_voltages[ckt.node_names[n]] = x[n - 1];
    }
    for (const auto& c : ckt.components) {
        if (c.branch_idx >= 0) {
            res.branch_currents["I(" + c.name + ")"] = x[mnaBranch(ckt, c.branch_idx)];
        }
    }

    populateDeviceOpDiagnostics(ckt, x, ctx, res);
    if (raw_solution_out) *raw_solution_out = x;

    auto t1 = std::chrono::high_resolution_clock::now();
    finalizeStats(res.stats, std::chrono::duration<double, std::milli>(t1 - t0).count());
    return res;
}

// ---------------- DC Sweep ----------------

DcResult solveDcSweep(const Circuit& ckt) {
    DcResult res;
    auto t0 = std::chrono::high_resolution_clock::now();

    int src_idx = ckt.findComponentByName(ckt.dc.source_name);
    if (src_idx < 0 ||
        (ckt.components[src_idx].type != ComponentType::VSOURCE &&
         ckt.components[src_idx].type != ComponentType::ISOURCE)) {
        res.converged = false;
        res.error = "DC sweep source '" + ckt.dc.source_name + "' not found.";
        return res;
    }

    double step = ckt.dc.step;
    if (step == 0.0) step = (ckt.dc.stop >= ckt.dc.start) ? 0.1 : -0.1;
    if ((ckt.dc.stop > ckt.dc.start && step < 0.0) || (ckt.dc.stop < ckt.dc.start && step > 0.0)) {
        step = -step;
    }

    res.sweep_source = ckt.components[src_idx].name;

    EvalContext ctx;
    ctx.init(ckt);
    ctx.override_src_idx = src_idx;

    std::vector<double> x(ckt.mna_size(), 0.0);
    int max_pts = 10000;
    double val = ckt.dc.start;

    for (int k = 0; k < max_pts; ++k) {
        if ((step > 0.0 && val > ckt.dc.stop + 1e-12 * std::fabs(step)) ||
            (step < 0.0 && val < ckt.dc.stop - 1e-12 * std::fabs(step))) {
            break;
        }
        ctx.override_src_val = val;
        if (!solveDcRobust(ckt, ctx, x, res.stats)) {
            res.converged = false;
            res.error = "DC sweep failed to converge at " + res.sweep_source + " = " + std::to_string(val);
            return res;
        }

        res.sweep_values.push_back(val);
        for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
            res.node_voltages[ckt.node_names[n]].push_back(x[n - 1]);
        }
        for (const auto& c : ckt.components) {
            if (c.branch_idx >= 0) {
                res.branch_currents["I(" + c.name + ")"].push_back(x[mnaBranch(ckt, c.branch_idx)]);
            }
        }
        val += step;
    }

    res.converged = true;
    auto t1 = std::chrono::high_resolution_clock::now();
    finalizeStats(res.stats, std::chrono::duration<double, std::milli>(t1 - t0).count());
    return res;
}

// ---------------- AC Small-Signal Analysis ----------------

AcResult solveAcAnalysis(const Circuit& ckt) {
    AcResult res;
    auto t0 = std::chrono::high_resolution_clock::now();

    // 1. Compute DC Operating Point for small-signal linearization
    std::vector<double> x_dc;
    OpResult op = solveOperatingPoint(ckt, &x_dc);
    if (!op.converged) {
        res.converged = false;
        res.error = "AC failed because DC operating point did not converge: " + op.error;
        return res;
    }
    res.stats.total_nr_iters = op.stats.total_nr_iters;

    // 2. Pre-extract small-signal linearized parameters for nonlinear devices at Q-point
    double vt = kBoltzmann * (ckt.options.temp_c + 273.15) / kElemCharge;
    std::vector<DiodeEval> d_lin(ckt.components.size());
    std::vector<BjtEval> q_lin(ckt.components.size());
    std::vector<MosfetEval> m_lin(ckt.components.size());
    std::vector<SwitchEval> s_lin(ckt.components.size());

    // Precompute mutuals
    std::vector<std::vector<std::pair<int, double>>> mutuals(ckt.components.size());
    for (const auto& c : ckt.components) {
        if (c.type == ComponentType::MUTUAL_K && c.ref_idx1 >= 0 && c.ref_idx2 >= 0) {
            double M = c.value * std::sqrt(std::max(0.0, ckt.components[c.ref_idx1].value *
                                                         ckt.components[c.ref_idx2].value));
            mutuals[c.ref_idx1].push_back(std::make_pair(c.ref_idx2, M));
            mutuals[c.ref_idx2].push_back(std::make_pair(c.ref_idx1, M));
        }
    }

    for (size_t i = 0; i < ckt.components.size(); ++i) {
        const auto& c = ckt.components[i];
        if (c.type == ComponentType::DIODE) {
            double vd = nodeV(x_dc, c.nodes[0]) - nodeV(x_dc, c.nodes[1]);
            d_lin[i] = evaluateDiode(c, lookupModel(ckt, c.model_name, "D"), vd, vd, false, vt, ckt.options.gmin);
        } else if (c.type == ComponentType::BJT) {
            double vbe = nodeV(x_dc, c.nodes[1]) - nodeV(x_dc, c.nodes[2]);
            double vbc = nodeV(x_dc, c.nodes[1]) - nodeV(x_dc, c.nodes[0]);
            q_lin[i] = evaluateBjt(c, lookupModel(ckt, c.model_name, "NPN"), vbe, vbc, vbe, vbc, false, vt, ckt.options.gmin);
        } else if (c.type == ComponentType::MOSFET) {
            double vgs = nodeV(x_dc, c.nodes[1]) - nodeV(x_dc, c.nodes[2]);
            double vds = nodeV(x_dc, c.nodes[0]) - nodeV(x_dc, c.nodes[2]);
            m_lin[i] = evaluateMosfet(c, lookupModel(ckt, c.model_name, "NMOS"), vgs, vds, vgs, vds, false, ckt.options.gmin);
        } else if (c.type == ComponentType::VSWITCH) {
            double vsw = nodeV(x_dc, c.nodes[0]) - nodeV(x_dc, c.nodes[1]);
            double vctrl = nodeV(x_dc, c.nodes[2]) - nodeV(x_dc, c.nodes[3]);
            s_lin[i] = evaluateSwitch(c, lookupModel(ckt, c.model_name, "SW"), vsw, vctrl);
        }
    }

    // 3. Build frequency grid
    double fstart = std::max(1e-6, ckt.ac.fstart);
    double fstop = std::max(fstart * 1.001, ckt.ac.fstop);
    int pts = std::max(2, ckt.ac.points);
    if (ckt.ac.sweep_type == "lin") {
        for (int k = 0; k < pts; ++k) {
            res.frequencies.push_back(fstart + (fstop - fstart) * k / static_cast<double>(pts - 1));
        }
    } else {
        double base = (ckt.ac.sweep_type == "oct") ? 2.0 : 10.0;
        double span = std::log(fstop / fstart) / std::log(base);
        int total_pts = std::max(2, static_cast<int>(std::ceil(span * pts)) + 1);
        total_pts = std::min(total_pts, 5000);
        for (int k = 0; k < total_pts; ++k) {
            double f = fstart * std::pow(fstop / fstart, k / static_cast<double>(total_pts - 1));
            res.frequencies.push_back(f);
        }
    }

    // 4. Solve complex MNA at each frequency point
    using cdouble = std::complex<double>;
    const int dim = ckt.mna_size();
    bool use_sparse = shouldUseSparse(ckt);
    ComplexMnaSystem csys(dim, use_sparse);

    auto stampY = [&](int np, int nm, cdouble y) {
        int rn = mnaNode(np), rm = mnaNode(nm);
        if (rn >= 0) csys.add(rn, rn, y);
        if (rm >= 0) csys.add(rm, rm, y);
        if (rn >= 0 && rm >= 0) {
            csys.add(rn, rm, -y);
            csys.add(rm, rn, -y);
        }
    };

    auto stampVccsC = [&](int np, int nm, int ncp, int ncm, cdouble gm) {
        int rn = mnaNode(np), rm = mnaNode(nm);
        int rcp = mnaNode(ncp), rcm = mnaNode(ncm);
        if (rn >= 0 && rcp >= 0) csys.add(rn, rcp, gm);
        if (rn >= 0 && rcm >= 0) csys.add(rn, rcm, -gm);
        if (rm >= 0 && rcp >= 0) csys.add(rm, rcp, -gm);
        if (rm >= 0 && rcm >= 0) csys.add(rm, rcm, gm);
    };

    // Store raw phases for unwrapping
    std::map<std::string, std::vector<double>> raw_node_phase;
    std::map<std::string, std::vector<double>> raw_branch_phase;

    std::vector<cdouble> sol;
    LinearSolveInfo linfo;

    for (double f : res.frequencies) {
        double omega = kTwoPi * f;
        csys.clear();

        for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
            csys.add(mnaNode(n), mnaNode(n), cdouble(ckt.options.gmin, 0.0));
        }

        for (size_t i = 0; i < ckt.components.size(); ++i) {
            const auto& c = ckt.components[i];
            switch (c.type) {
                case ComponentType::RESISTOR:
                    stampY(c.nodes[0], c.nodes[1], cdouble(1.0 / c.value, 0.0));
                    break;
                case ComponentType::CAPACITOR:
                    stampY(c.nodes[0], c.nodes[1], cdouble(0.0, omega * c.value));
                    break;
                case ComponentType::INDUCTOR: {
                    int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                    int rb = mnaBranch(ckt, c.branch_idx);
                    if (rn >= 0) { csys.add(rn, rb, 1.0); csys.add(rb, rn, 1.0); }
                    if (rm >= 0) { csys.add(rm, rb, -1.0); csys.add(rb, rm, -1.0); }
                    csys.add(rb, rb, cdouble(-1e-9, -omega * c.value));
                    for (const auto& mp : mutuals[i]) {
                        int rbj = mnaBranch(ckt, ckt.components[mp.first].branch_idx);
                        csys.add(rb, rbj, cdouble(0.0, -omega * mp.second));
                    }
                    break;
                }
                case ComponentType::VSOURCE: {
                    int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                    int rb = mnaBranch(ckt, c.branch_idx);
                    if (rn >= 0) { csys.add(rn, rb, 1.0); csys.add(rb, rn, 1.0); }
                    if (rm >= 0) { csys.add(rm, rb, -1.0); csys.add(rb, rm, -1.0); }
                    if (c.has_ac) {
                        double rad = c.ac_phase_deg * kPi / 180.0;
                        csys.addRhs(rb, std::polar(c.ac_mag, rad));
                    }
                    break;
                }
                case ComponentType::ISOURCE: {
                    if (c.has_ac) {
                        double rad = c.ac_phase_deg * kPi / 180.0;
                        cdouble iv = std::polar(c.ac_mag, rad);
                        int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                        if (rn >= 0) csys.addRhs(rn, -iv);
                        if (rm >= 0) csys.addRhs(rm, iv);
                    }
                    break;
                }
                case ComponentType::VCVS: {
                    int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                    int rcp = mnaNode(c.nodes[2]), rcm = mnaNode(c.nodes[3]);
                    int rb = mnaBranch(ckt, c.branch_idx);
                    if (rn >= 0) { csys.add(rn, rb, 1.0); csys.add(rb, rn, 1.0); }
                    if (rm >= 0) { csys.add(rm, rb, -1.0); csys.add(rb, rm, -1.0); }
                    if (rcp >= 0) csys.add(rb, rcp, -c.value);
                    if (rcm >= 0) csys.add(rb, rcm, c.value);
                    break;
                }
                case ComponentType::VCCS:
                    stampVccsC(c.nodes[0], c.nodes[1], c.nodes[2], c.nodes[3], cdouble(c.value, 0.0));
                    break;
                case ComponentType::CCCS: {
                    if (c.ref_idx1 >= 0) {
                        int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                        int rref = mnaBranch(ckt, ckt.components[c.ref_idx1].branch_idx);
                        if (rn >= 0) csys.add(rn, rref, c.value);
                        if (rm >= 0) csys.add(rm, rref, -c.value);
                    }
                    break;
                }
                case ComponentType::CCVS: {
                    int rn = mnaNode(c.nodes[0]), rm = mnaNode(c.nodes[1]);
                    int rb = mnaBranch(ckt, c.branch_idx);
                    if (rn >= 0) { csys.add(rn, rb, 1.0); csys.add(rb, rn, 1.0); }
                    if (rm >= 0) { csys.add(rm, rb, -1.0); csys.add(rb, rm, -1.0); }
                    if (c.ref_idx1 >= 0) {
                        int rref = mnaBranch(ckt, ckt.components[c.ref_idx1].branch_idx);
                        csys.add(rb, rref, -c.value);
                    }
                    break;
                }
                case ComponentType::DIODE: {
                    const auto& ev = d_lin[i];
                    stampY(c.nodes[0], c.nodes[1], cdouble(ev.gd, omega * ev.cap));
                    break;
                }
                case ComponentType::BJT: {
                    const auto& ev = q_lin[i];
                    int nc = c.nodes[0], nb = c.nodes[1], ne = c.nodes[2];
                    stampVccsC(nc, ne, nb, ne, ev.dic_dvbe);
                    stampVccsC(nc, ne, nb, nc, ev.dic_dvbc);
                    stampVccsC(nb, ne, nb, ne, ev.dib_dvbe);
                    stampVccsC(nb, ne, nb, nc, ev.dib_dvbc);
                    if (ev.cbe > 0.0) stampY(nb, ne, cdouble(0.0, omega * ev.cbe));
                    if (ev.cbc > 0.0) stampY(nb, nc, cdouble(0.0, omega * ev.cbc));
                    break;
                }
                case ComponentType::MOSFET: {
                    const auto& ev = m_lin[i];
                    int nd = c.nodes[0], ng = c.nodes[1], ns = c.nodes[2];
                    stampVccsC(nd, ns, ng, ns, ev.gm);
                    stampY(nd, ns, cdouble(ev.gds, 0.0));
                    if (ev.cgs > 0.0) stampY(ng, ns, cdouble(0.0, omega * ev.cgs));
                    if (ev.cgd > 0.0) stampY(ng, nd, cdouble(0.0, omega * ev.cgd));
                    break;
                }
                case ComponentType::VSWITCH: {
                    const auto& ev = s_lin[i];
                    stampY(c.nodes[0], c.nodes[1], cdouble(ev.gsw, 0.0));
                    stampVccsC(c.nodes[0], c.nodes[1], c.nodes[2], c.nodes[3], ev.gm_ctrl);
                    break;
                }
                default:
                    break;
            }
        }

        if (!csys.solve(sol, &linfo)) {
            res.converged = false;
            res.error = "Complex AC MNA matrix singular at f = " + std::to_string(f) + " Hz";
            return res;
        }
        ++res.stats.total_lu_solves;
        res.stats.mna_size = dim;
        res.stats.used_sparse = linfo.used_sparse;
        if (linfo.input_nnz > 0) res.stats.matrix_nnz = linfo.input_nnz;
        if (linfo.factor_nnz > 0) res.stats.factor_nnz = linfo.factor_nnz;

        for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
            cdouble v = sol[n - 1];
            double mag = std::abs(v);
            double db = 20.0 * std::log10(std::max(mag, 1e-15));
            double ph = std::arg(v) * 180.0 / kPi;
            auto& tr = res.node_traces[ckt.node_names[n]];
            tr.mag_linear.push_back(mag);
            tr.mag_db.push_back(db);
            raw_node_phase[ckt.node_names[n]].push_back(ph);
        }
        for (const auto& c : ckt.components) {
            if (c.branch_idx >= 0) {
                cdouble iv = sol[mnaBranch(ckt, c.branch_idx)];
                double mag = std::abs(iv);
                double db = 20.0 * std::log10(std::max(mag, 1e-15));
                double ph = std::arg(iv) * 180.0 / kPi;
                std::string key = "I(" + c.name + ")";
                auto& tr = res.branch_traces[key];
                tr.mag_linear.push_back(mag);
                tr.mag_db.push_back(db);
                raw_branch_phase[key].push_back(ph);
            }
        }
    }

    // Unwrap phase and compute exact group delay tau_g = -d(phi_rad)/d(omega)
    auto finalizePhaseAndDelay = [&](std::map<std::string, AcTrace>& traces,
                                     const std::map<std::string, std::vector<double>>& raw_ph) {
        for (auto& kv : traces) {
            const auto& rp = raw_ph.at(kv.first);
            size_t N = rp.size();
            auto& ph = kv.second.phase_deg;
            auto& gd = kv.second.group_delay_s;
            ph.resize(N, 0.0);
            gd.resize(N, 0.0);
            if (N == 0) continue;
            ph[0] = rp[0];
            double offset = 0.0;
            for (size_t k = 1; k < N; ++k) {
                double diff = rp[k] - rp[k - 1];
                if (diff > 180.0) offset -= 360.0;
                else if (diff < -180.0) offset += 360.0;
                ph[k] = rp[k] + offset;
            }
            for (size_t k = 0; k < N; ++k) {
                size_t i0 = (k == 0) ? 0 : k - 1;
                size_t i1 = (k + 1 < N) ? k + 1 : k;
                double df = res.frequencies[i1] - res.frequencies[i0];
                if (df > 0.0) {
                    gd[k] = -(ph[i1] - ph[i0]) / (360.0 * df);
                }
            }
        }
    };

    finalizePhaseAndDelay(res.node_traces, raw_node_phase);
    finalizePhaseAndDelay(res.branch_traces, raw_branch_phase);

    res.converged = true;
    auto t1 = std::chrono::high_resolution_clock::now();
    finalizeStats(res.stats, std::chrono::duration<double, std::milli>(t1 - t0).count());
    return res;
}

// ---------------- Adaptive Transient Analysis ----------------

TranResult solveTransient(const Circuit& ckt) {
    TranResult res;
    auto t0 = std::chrono::high_resolution_clock::now();

    double tstop = ckt.tran.tstop;
    double tstep = ckt.tran.tstep;
    if (tstop <= 0.0 || tstep <= 0.0) {
        res.converged = false;
        res.error = "Invalid .tran timing parameters (tstep and tstop must be positive).";
        return res;
    }

    double tmax = (ckt.tran.tmax > 0.0) ? ckt.tran.tmax : tstep;
    double tmin = std::max(1e-14, tstop * 1e-9);
    double tstart_rec = std::max(0.0, ckt.tran.tstart);

    EvalContext ctx;
    ctx.init(ckt);
    ctx.method = ckt.tran.method;

    // 1. Initial State at t = 0
    std::vector<double> x(ckt.mna_size(), 0.0);
    if (!ckt.tran.uic) {
        // Compute DC operating point at t=0
        if (!solveDcRobust(ckt, ctx, x, res.stats)) {
            // Fallback to zero initial state if DC OP fails on oscillator/unstable circuit
            std::fill(x.begin(), x.end(), 0.0);
        }
    }

    // Apply explicit .ic node voltages & component IC= values
    for (const auto& kv : ckt.initial_conditions) {
        auto it = ckt.node_map.find(toLower(kv.first));
        if (it != ckt.node_map.end() && it->second > 0) {
            x[it->second - 1] = kv.second;
        }
    }

    // Seed capacitor and inductor histories at t = 0
    for (size_t i = 0; i < ckt.components.size(); ++i) {
        const auto& c = ckt.components[i];
        if (c.type == ComponentType::CAPACITOR) {
            double v0 = c.has_ic ? c.ic : (nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]));
            ctx.cap_hist[i].v_prev = v0;
            ctx.cap_hist[i].i_prev = 0.0;
        } else if (c.type == ComponentType::INDUCTOR) {
            double i0 = c.has_ic ? c.ic : x[mnaBranch(ckt, c.branch_idx)];
            if (c.has_ic) x[mnaBranch(ckt, c.branch_idx)] = i0;
            ctx.ind_hist[i].i_prev = i0;
            ctx.ind_hist[i].v_prev = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
        } else if (c.type == ComponentType::DIODE) {
            ctx.jcap1_hist[i].v_prev = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[1]);
            ctx.jcap1_hist[i].i_prev = 0.0;
        } else if (c.type == ComponentType::BJT) {
            ctx.jcap1_hist[i].v_prev = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[2]);
            ctx.jcap2_hist[i].v_prev = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[0]);
        } else if (c.type == ComponentType::MOSFET) {
            ctx.jcap1_hist[i].v_prev = nodeV(x, c.nodes[1]) - nodeV(x, c.nodes[2]);
            ctx.jcap2_hist[i].v_prev = nodeV(x, c.nodes[0]) - nodeV(x, c.nodes[2]);
        }
    }

    // Collect switching/waveform breakpoints (PULSE, PWL, EXP edges)
    std::vector<double> breakpoints;
    for (const auto& c : ckt.components) {
        if (c.type == ComponentType::VSOURCE || c.type == ComponentType::ISOURCE) {
            c.waveform.collectBreakpoints(0.0, tstop, breakpoints);
        }
    }
    breakpoints.push_back(tstop);
    std::sort(breakpoints.begin(), breakpoints.end());
    breakpoints.erase(
        std::unique(breakpoints.begin(), breakpoints.end(),
                    [&](double a, double b) { return std::fabs(a - b) <= tmin * 2.0; }),
        breakpoints.end());

    auto recordPoint = [&](double t_val, double dt_val, const std::vector<double>& sol) {
        if (t_val + 1e-15 < tstart_rec) return;
        res.time.push_back(t_val);
        res.timesteps.push_back(dt_val);
        for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
            res.node_voltages[ckt.node_names[n]].push_back(sol[n - 1]);
        }
        for (const auto& c : ckt.components) {
            if (c.branch_idx >= 0) {
                res.branch_currents["I(" + c.name + ")"].push_back(sol[mnaBranch(ckt, c.branch_idx)]);
            }
        }
    };

    recordPoint(0.0, 0.0, x);

    // 2. Time-stepping loop with Adaptive LTE Control
    double t = 0.0;
    double dt = ckt.tran.adaptive ? std::min(tmax, std::max(tmin, tstep * 0.25)) : tstep;
    double dt_prev = dt;
    size_t bp_idx = 0;

    std::vector<double> x_prev = x;
    std::vector<double> x_prev2 = x;
    bool has_prev2 = false;

    ctx.is_transient = true;
    ctx.source_scale = 1.0;
    ctx.gmin = ckt.options.gmin;

    int step_count = 0;
    int total_attempts = 0;
    const int max_attempts = ckt.options.max_tran_steps;

    while (t < tstop - tmin * 0.5 && total_attempts < max_attempts) {
        ++total_attempts;

        // Advance past passed breakpoints
        while (bp_idx < breakpoints.size() && breakpoints[bp_idx] <= t + tmin * 0.5) ++bp_idx;

        double h = dt;
        bool hitting_bp = false;
        if (bp_idx < breakpoints.size()) {
            double to_bp = breakpoints[bp_idx] - t;
            if (h >= to_bp) {
                h = to_bp;
                hitting_bp = true;
            } else if (to_bp < 1.5 * h) {
                // Split cleanly into two equal steps to avoid tiny sliver before breakpoint
                h = 0.5 * to_bp;
            }
        }
        if (t + h > tstop) h = tstop - t;
        if (h <= 0.0) break;

        // Linear extrapolation predictor for faster NR & LTE estimation
        std::vector<double> x_pred = x;
        if (step_count > 0 && dt_prev > 0.0) {
            double ratio = h / dt_prev;
            for (size_t i = 0; i < x.size(); ++i) {
                x_pred[i] = x[i] + ratio * (x[i] - x_prev[i]);
            }
        }

        ctx.time = t + h;
        ctx.dt = h;
        ctx.dt_prev = dt_prev;
        ctx.step_index = step_count;

        // Start NR from x (more robust across sharp switching edges than raw extrapolation)
        std::vector<double> x_try = x;
        bool nr_ok = solveNewtonRaphson(ckt, ctx, x_try, res.stats, 50);

        if (!nr_ok) {
            ++res.stats.rejected_steps;
            dt = h * 0.5;
            if (dt < tmin) {
                res.converged = false;
                res.error = "Transient Newton-Raphson failed to converge at t = " + std::to_string(t) + " s (timestep too small).";
                return res;
            }
            continue;
        }

        // Adaptive Local Truncation Error (LTE) check on dynamic state variables
        double max_lte_ratio = 0.0;
        if (ckt.tran.adaptive && step_count >= 2 && has_prev2 && h > tmin * 4.0) {
            // 2nd-order Milne / divided-difference LTE estimator on node voltages & inductor currents
            double scale_factor = (ctx.method == IntegrationMethod::BACKWARD_EULER) ? 0.5 : (1.0 / 12.0);
            for (int n = 1; n <= ckt.num_voltage_nodes; ++n) {
                double v2 = x_try[n - 1];
                double v1 = x[n - 1];
                double v0 = x_prev[n - 1];
                double d1 = (v2 - v1) / h;
                double d0 = (v1 - v0) / std::max(dt_prev, tmin);
                double lte = scale_factor * h * std::fabs(d1 - d0);
                double tol = 5.0 * (ckt.options.reltol * std::max({std::fabs(v2), std::fabs(v1), 1e-3}) + ckt.options.vntol);
                max_lte_ratio = std::max(max_lte_ratio, lte / tol);
            }
            for (const auto& c : ckt.components) {
                if (c.type == ComponentType::INDUCTOR) {
                    int bi = mnaBranch(ckt, c.branch_idx);
                    double i2 = x_try[bi], i1 = x[bi], i0 = x_prev[bi];
                    double d1 = (i2 - i1) / h;
                    double d0 = (i1 - i0) / std::max(dt_prev, tmin);
                    double lte = scale_factor * h * std::fabs(d1 - d0);
                    double tol = 5.0 * (ckt.options.reltol * std::max({std::fabs(i2), std::fabs(i1), 1e-4}) + ckt.options.abstol * 1e6);
                    max_lte_ratio = std::max(max_lte_ratio, lte / tol);
                }
            }

            if (max_lte_ratio > 1.0 && h > tmin * 2.0) {
                ++res.stats.rejected_steps;
                double shrink = std::max(0.25, std::min(0.7, 0.85 / std::sqrt(max_lte_ratio)));
                dt = std::max(tmin, h * shrink);
                continue;
            }
        }

        // Step accepted; update dynamic companion histories
        for (size_t i = 0; i < ckt.components.size(); ++i) {
            const auto& c = ckt.components[i];
            if (c.type == ComponentType::CAPACITOR) {
                double v_new = nodeV(x_try, c.nodes[0]) - nodeV(x_try, c.nodes[1]);
                double i_new = computeCapCurrent(c.value, v_new, ctx.cap_hist[i], ctx.method, h, dt_prev, step_count);
                ctx.cap_hist[i].v_prev2 = ctx.cap_hist[i].v_prev;
                ctx.cap_hist[i].has_prev2 = true;
                ctx.cap_hist[i].v_prev = v_new;
                ctx.cap_hist[i].i_prev = i_new;
            } else if (c.type == ComponentType::INDUCTOR) {
                double v_new = nodeV(x_try, c.nodes[0]) - nodeV(x_try, c.nodes[1]);
                double i_new = x_try[mnaBranch(ckt, c.branch_idx)];
                ctx.ind_hist[i].i_prev2 = ctx.ind_hist[i].i_prev;
                ctx.ind_hist[i].has_prev2 = true;
                ctx.ind_hist[i].i_prev = i_new;
                ctx.ind_hist[i].v_prev = v_new;
            } else if (c.type == ComponentType::DIODE) {
                const auto& m = lookupModel(ckt, c.model_name, "D");
                double vd = nodeV(x_try, c.nodes[0]) - nodeV(x_try, c.nodes[1]);
                auto ev = evaluateDiode(c, m, vd, vd, false, ctx.vt, ctx.gmin);
                double i_new = computeCapCurrent(ev.cap, vd, ctx.jcap1_hist[i], ctx.method, h, dt_prev, step_count);
                ctx.jcap1_hist[i].v_prev2 = ctx.jcap1_hist[i].v_prev;
                ctx.jcap1_hist[i].has_prev2 = true;
                ctx.jcap1_hist[i].v_prev = vd;
                ctx.jcap1_hist[i].i_prev = i_new;
            } else if (c.type == ComponentType::BJT) {
                const auto& m = lookupModel(ckt, c.model_name, "NPN");
                double vbe = nodeV(x_try, c.nodes[1]) - nodeV(x_try, c.nodes[2]);
                double vbc = nodeV(x_try, c.nodes[1]) - nodeV(x_try, c.nodes[0]);
                auto ev = evaluateBjt(c, m, vbe, vbc, vbe, vbc, false, ctx.vt, ctx.gmin);
                double i1 = computeCapCurrent(ev.cbe, vbe, ctx.jcap1_hist[i], ctx.method, h, dt_prev, step_count);
                double i2 = computeCapCurrent(ev.cbc, vbc, ctx.jcap2_hist[i], ctx.method, h, dt_prev, step_count);
                ctx.jcap1_hist[i].v_prev2 = ctx.jcap1_hist[i].v_prev;
                ctx.jcap1_hist[i].has_prev2 = true;
                ctx.jcap1_hist[i].v_prev = vbe;
                ctx.jcap1_hist[i].i_prev = i1;
                ctx.jcap2_hist[i].v_prev2 = ctx.jcap2_hist[i].v_prev;
                ctx.jcap2_hist[i].has_prev2 = true;
                ctx.jcap2_hist[i].v_prev = vbc;
                ctx.jcap2_hist[i].i_prev = i2;
            } else if (c.type == ComponentType::MOSFET) {
                const auto& m = lookupModel(ckt, c.model_name, "NMOS");
                double vgs = nodeV(x_try, c.nodes[1]) - nodeV(x_try, c.nodes[2]);
                double vds = nodeV(x_try, c.nodes[0]) - nodeV(x_try, c.nodes[2]);
                double vgd = vgs - vds;
                auto ev = evaluateMosfet(c, m, vgs, vds, vgs, vds, false, ctx.gmin);
                double i1 = computeCapCurrent(ev.cgs, vgs, ctx.jcap1_hist[i], ctx.method, h, dt_prev, step_count);
                double i2 = computeCapCurrent(ev.cgd, vgd, ctx.jcap2_hist[i], ctx.method, h, dt_prev, step_count);
                ctx.jcap1_hist[i].v_prev2 = ctx.jcap1_hist[i].v_prev;
                ctx.jcap1_hist[i].has_prev2 = true;
                ctx.jcap1_hist[i].v_prev = vgs;
                ctx.jcap1_hist[i].i_prev = i1;
                ctx.jcap2_hist[i].v_prev2 = ctx.jcap2_hist[i].v_prev;
                ctx.jcap2_hist[i].has_prev2 = true;
                ctx.jcap2_hist[i].v_prev = vgd;
                ctx.jcap2_hist[i].i_prev = i2;
            }
        }

        x_prev2 = x_prev;
        x_prev = x;
        x = x_try;
        has_prev2 = (step_count >= 1);

        t += h;
        dt_prev = h;
        ++step_count;
        ++res.stats.accepted_steps;
        recordPoint(t, h, x);

        // Compute next adaptive timestep
        if (ckt.tran.adaptive) {
            if (hitting_bp) {
                // Start cautiously right after a sharp switching edge
                dt = std::min(tmax, std::max(tmin, std::min(h, tstep * 0.25)));
            } else if (max_lte_ratio > 1e-9) {
                double grow = std::min(1.6, std::max(0.5, 0.9 / std::pow(max_lte_ratio, 0.35)));
                dt = std::min(tmax, std::max(tmin, h * grow));
            } else {
                dt = std::min(tmax, h * 1.4);
            }
        } else {
            dt = tstep;
        }
    }

    // Compute FFT spectra on requested .four node (or all top-level non-internal nodes up to 8)
    if (res.time.size() >= 16) {
        if (ckt.four.enabled && res.node_voltages.count(ckt.four.node_name)) {
            res.spectra[ckt.four.node_name] = computeTransientFFT(
                res.time, res.node_voltages[ckt.four.node_name], ckt.four.node_name, ckt.four.freq);
        }
        int computed = 0;
        for (const auto& kv : res.node_voltages) {
            if (kv.first.find(':') != std::string::npos) continue; // skip subckt internals
            if (res.spectra.count(kv.first)) continue;
            if (computed >= 6) break;
            res.spectra[kv.first] = computeTransientFFT(res.time, kv.second, kv.first, 0.0);
            ++computed;
        }
    }

    res.converged = true;
    auto t1 = std::chrono::high_resolution_clock::now();
    finalizeStats(res.stats, std::chrono::duration<double, std::milli>(t1 - t0).count());
    return res;
}

// ---------------- Full Multi-Analysis Driver ----------------

FullSimulationResult runCircuitAnalyses(const Circuit& ckt) {
    FullSimulationResult out;
    out.title = ckt.title;

    bool any_enabled = ckt.op.enabled || ckt.dc.enabled || ckt.ac.enabled || ckt.tran.enabled;

    // Always run DC Operating Point if requested OR if no specific analysis was declared
    if (ckt.op.enabled || !any_enabled || ckt.ac.enabled || ckt.tran.enabled) {
        out.op = solveOperatingPoint(ckt);
        out.has_op = true;
        if (!out.op.converged && (ckt.op.enabled || !any_enabled)) {
            out.ok = false;
            out.error = out.op.error;
        }
    }

    if (ckt.dc.enabled) {
        out.dc = solveDcSweep(ckt);
        out.has_dc = true;
        if (!out.dc.converged) {
            out.ok = false;
            out.error = out.dc.error;
        }
    }

    if (ckt.ac.enabled) {
        out.ac = solveAcAnalysis(ckt);
        out.has_ac = true;
        if (!out.ac.converged) {
            out.ok = false;
            out.error = out.ac.error;
        }
    }

    if (ckt.tran.enabled) {
        out.tran = solveTransient(ckt);
        out.has_tran = true;
        if (!out.tran.converged) {
            out.ok = false;
            out.error = out.tran.error;
        }
    }

    return out;
}

} // namespace pulsespice
