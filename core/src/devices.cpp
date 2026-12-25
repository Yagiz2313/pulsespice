#include "pulsespice/devices.hpp"
#include "pulsespice/expr.hpp"

#include <algorithm>
#include <cmath>

namespace pulsespice {

namespace {

inline double safeExp(double x) {
    if (x > 40.0) {
        double e40 = std::exp(40.0);
        return e40 * (1.0 + (x - 40.0)); // C1 linear extension above exp(40)
    }
    if (x < -80.0) return 0.0;
    return std::exp(x);
}

inline double safeExpDeriv(double x) {
    if (x > 40.0) return std::exp(40.0);
    if (x < -80.0) return 0.0;
    return std::exp(x);
}

double junctionCap(double v, double cjo, double vj, double m) {
    if (cjo <= 0.0) return 0.0;
    double fc = 0.5;
    double fcvj = fc * vj;
    if (v < fcvj) {
        double arg = std::max(1e-3, 1.0 - v / vj);
        return cjo / std::pow(arg, m);
    }
    double f2 = std::pow(1.0 - fc, 1.0 + m);
    double f3 = 1.0 - fc * (1.0 + m);
    return (cjo / f2) * (f3 + m * v / vj);
}

} // namespace

double pnjlim(double vnew, double vold, double vt, double vcrit, bool& limited) {
    if (vnew > vcrit && std::fabs(vnew - vold) > 2.0 * vt) {
        limited = true;
        if (vold > 0.0) {
            double arg = 1.0 + (vnew - vold) / vt;
            if (arg > 0.0) {
                vnew = vold + vt * std::log(arg);
            } else {
                vnew = vcrit;
            }
        } else {
            vnew = vt * std::log(std::max(1e-30, vnew / vt));
        }
    }
    return vnew;
}

double fetlim(double vnew, double vold, double vto) {
    double vtsthi = std::fabs(2.0 * (vold - vto)) + 2.0;
    double vtstlo = vtsthi * 0.5 + 2.0;
    double vtox = vto + 3.5;
    double delv = vnew - vold;

    if (vold >= vto) {
        if (vold >= vtox) {
            if (delv <= 0.0) {
                if (vnew >= vtox) {
                    if (-delv > vtstlo) vnew = vold - vtstlo;
                } else {
                    vnew = std::max(vnew, vto + 2.0);
                }
            } else if (delv >= vtsthi) {
                vnew = vold + vtsthi;
            }
        } else {
            if (delv <= 0.0) vnew = std::max(vnew, vto - 0.5);
            else vnew = std::min(vnew, vto + 4.0);
        }
    } else {
        if (delv <= 0.0) {
            if (-delv > vtsthi) vnew = vold - vtsthi;
        } else {
            double vtemp = vto + 0.5;
            if (vnew <= vtemp) {
                if (delv > vtstlo) vnew = vold + vtstlo;
            } else {
                vnew = vtemp;
            }
        }
    }
    return vnew;
}

const DeviceModel& lookupModel(const Circuit& ckt, const std::string& name, const std::string& fallback_kind) {
    auto it = ckt.models.find(name);
    if (it != ckt.models.end()) return it->second;

    static const DeviceModel kDefD = {"default_d", "D", {
        {"is", 1e-14}, {"n", 1.0}, {"rs", 0.0}, {"bv", 1e9}, {"ibv", 1e-3},
        {"cjo", 0.0}, {"vj", 0.7}, {"m", 0.5}, {"tt", 0.0}}};
    static const DeviceModel kDefNpn = {"default_npn", "NPN", {
        {"is", 1e-14}, {"bf", 100.0}, {"br", 1.0}, {"nf", 1.0}, {"nr", 1.0},
        {"vaf", 1e9}, {"cje", 0.0}, {"cjc", 0.0}, {"vje", 0.75}, {"vjc", 0.75}}};
    static const DeviceModel kDefNmos = {"default_nmos", "NMOS", {
        {"vto", 1.0}, {"kp", 2e-4}, {"lambda", 0.0}, {"cgs", 0.0}, {"cgd", 0.0}}};
    static const DeviceModel kDefSw = {"default_sw", "SW", {
        {"ron", 0.05}, {"roff", 1e7}, {"vt", 2.5}, {"vh", 0.2}}};

    if (fallback_kind == "NPN" || fallback_kind == "PNP") return kDefNpn;
    if (fallback_kind == "NMOS" || fallback_kind == "PMOS") return kDefNmos;
    if (fallback_kind == "SW") return kDefSw;
    return kDefD;
}

DiodeEval evaluateDiode(const Component& c, const DeviceModel& m, double vd_raw,
                        double vd_prev, bool apply_limit, double vt, double gmin) {
    DiodeEval out;
    double area = std::max(1e-6, c.area);
    double is = m.get("is", 1e-14) * area;
    double n = std::max(0.1, m.get("n", 1.0));
    double rs = m.get("rs", 0.0) / area;
    double bv = m.get("bv", 1e9);
    double ibv = m.get("ibv", 1e-3);
    double cjo = m.get("cjo", 0.0) * area;
    double vj = std::max(0.1, m.get("vj", 0.7));
    double mj = m.get("m", 0.5);
    double tt = m.get("tt", 0.0);

    double nvt = n * vt;
    double vcrit = nvt * std::log(std::max(1.0, nvt / (std::sqrt(2.0) * is)));

    double vd = vd_raw;
    bool limited = false;
    if (apply_limit) {
        // Limit forward surge, and also reverse breakdown surge if BV is finite
        if (bv < 1e6 && vd < -bv) {
            double v_rev = -(vd + bv);
            double v_rev_old = -(vd_prev + bv);
            v_rev = pnjlim(v_rev, v_rev_old, nvt, vcrit, limited);
            vd = -(v_rev + bv);
        } else {
            vd = pnjlim(vd, vd_prev, nvt, vcrit, limited);
        }
    }
    out.vd_limited = vd;

    auto evalIntrinsic = [&](double vjunc, double& id_j, double& gd_j) {
        double arg = vjunc / nvt;
        double e = safeExp(arg);
        double de = safeExpDeriv(arg);
        id_j = is * (e - 1.0) + gmin * vjunc;
        gd_j = (is / nvt) * de + gmin;

        if (bv < 1e6 && vjunc < -bv + 10.0 * nvt) {
            double barg = -(vjunc + bv) / nvt;
            double eb = safeExp(barg);
            double deb = safeExpDeriv(barg);
            id_j -= ibv * eb;
            gd_j += (ibv / nvt) * deb;
        }
    };

    double vjunc = vd;
    double id_j = 0.0, gd_j = 0.0;
    if (rs > 1e-12) {
        // Solve exact internal junction voltage: f(vj) = vj + rs * id_j(vj) - vd = 0
        // Safeguarded 1-D Newton-Raphson (monotone increasing f(vj) has a unique root)
        double lo = std::min(vd, 0.0) - 1.0;
        double hi = std::max(vd, 0.0) + 1.0;
        if (vd > 0.0) {
            vjunc = std::min(vd, nvt * std::log(std::max(1.0, (vd / rs) / is + 1.0)));
            lo = 0.0;
            hi = vd;
        } else {
            vjunc = vd;
            lo = vd;
            hi = 0.0;
        }
        for (int it = 0; it < 20; ++it) {
            evalIntrinsic(vjunc, id_j, gd_j);
            double f = vjunc + rs * id_j - vd;
            if (std::fabs(f) < 1e-13 * (1.0 + std::fabs(vd))) break;
            if (f > 0.0) hi = std::min(hi, vjunc);
            else lo = std::max(lo, vjunc);
            double df = 1.0 + rs * gd_j;
            double next = vjunc - f / df;
            if (next <= lo || next >= hi) next = 0.5 * (lo + hi);
            vjunc = next;
        }
        evalIntrinsic(vjunc, id_j, gd_j);
        out.id = id_j;
        out.gd = gd_j / (1.0 + rs * gd_j);
    } else {
        evalIntrinsic(vd, id_j, gd_j);
        out.id = id_j;
        out.gd = gd_j;
    }

    out.ieq = out.id - out.gd * vd;
    out.cap = junctionCap(vjunc, cjo, vj, mj) + tt * gd_j;

    if (bv < 1e6 && vd <= -bv) out.region = "Breakdown";
    else if (vd > 0.35) out.region = "Forward";
    else out.region = "Reverse/Off";

    return out;
}

BjtEval evaluateBjt(const Component& c, const DeviceModel& m,
                    double vbe_raw, double vbc_raw,
                    double vbe_prev, double vbc_prev,
                    bool apply_limit, double vt, double gmin) {
    BjtEval out;
    double sign = (toUpper(m.kind) == "PNP") ? -1.0 : 1.0;
    double area = std::max(1e-6, c.area);

    double is = m.get("is", 1e-14) * area;
    double bf = std::max(1.0, m.get("bf", 100.0));
    double br = std::max(0.1, m.get("br", 1.0));
    double nf = std::max(0.1, m.get("nf", 1.0));
    double nr = std::max(0.1, m.get("nr", 1.0));
    double vaf = m.get("vaf", 1e9);
    double cje = m.get("cje", 0.0) * area;
    double cjc = m.get("cjc", 0.0) * area;
    double vje = std::max(0.1, m.get("vje", 0.75));
    double vjc = std::max(0.1, m.get("vjc", 0.75));
    double tf = m.get("tf", 0.0);
    double tr = m.get("tr", 0.0);

    // Work in polarity-normalized internal coordinates (vbe_i > 0 means forward-biased BE)
    double vbe_i = sign * vbe_raw;
    double vbc_i = sign * vbc_raw;
    double vbe_old = sign * vbe_prev;
    double vbc_old = sign * vbc_prev;

    double nfvt = nf * vt;
    double nrvt = nr * vt;
    double vcrit_f = nfvt * std::log(std::max(1.0, nfvt / (std::sqrt(2.0) * is)));
    double vcrit_r = nrvt * std::log(std::max(1.0, nrvt / (std::sqrt(2.0) * is)));

    bool lim = false;
    if (apply_limit) {
        vbe_i = pnjlim(vbe_i, vbe_old, nfvt, vcrit_f, lim);
        vbc_i = pnjlim(vbc_i, vbc_old, nrvt, vcrit_r, lim);
    }

    out.vbe_limited = sign * vbe_i;
    out.vbc_limited = sign * vbc_i;

    double ef = safeExp(vbe_i / nfvt);
    double def = safeExpDeriv(vbe_i / nfvt);
    double er = safeExp(vbc_i / nrvt);
    double der = safeExpDeriv(vbc_i / nrvt);

    double i_f = is * (ef - 1.0);
    double g_f = (is / nfvt) * def;
    double i_r = is * (er - 1.0);
    double g_r = (is / nrvt) * der;

    // Early effect modulation: q1 = 1 / (1 - vbc_i / vaf) = 1 + vce / vaf (standard Gummel-Poon base width)
    double inv_vaf = (vaf > 1.0 && vaf < 1e8) ? (1.0 / vaf) : 0.0;
    double qb_denom = 1.0 - vbc_i * inv_vaf;
    double qb = 1.0;
    double dqb_dvbc = 0.0;
    if (inv_vaf > 0.0) {
        if (qb_denom < 0.1) {
            qb = 10.0;
            dqb_dvbc = 0.0;
        } else {
            qb = 1.0 / qb_denom;
            dqb_dvbc = inv_vaf * qb * qb;
        }
    }

    double ic_i = (i_f - i_r) * qb - i_r / br + gmin * (vbe_i - vbc_i);
    double ib_i = i_f / bf + i_r / br + gmin * (vbe_i + vbc_i);

    double dic_dvbe_i = g_f * qb + gmin;
    double dic_dvbc_i = -g_r * qb + (i_f - i_r) * dqb_dvbc - g_r / br - gmin;
    double dib_dvbe_i = g_f / bf + gmin;
    double dib_dvbc_i = g_r / br + gmin;

    // Map back to external terminal polarity (sign * sign = +1 for derivatives)
    out.ic = sign * ic_i;
    out.ib = sign * ib_i;
    out.ie = -(out.ic + out.ib);

    out.dic_dvbe = dic_dvbe_i;
    out.dic_dvbc = dic_dvbc_i;
    out.dib_dvbe = dib_dvbe_i;
    out.dib_dvbc = dib_dvbc_i;

    out.cbe = junctionCap(vbe_i, cje, vje, 0.333) + tf * g_f;
    out.cbc = junctionCap(vbc_i, cjc, vjc, 0.333) + tr * g_r;

    if (vbe_i > 0.4 && vbc_i < 0.3) out.region = "Forward-Active";
    else if (vbe_i > 0.4 && vbc_i >= 0.3) out.region = "Saturation";
    else if (vbe_i <= 0.4 && vbc_i > 0.4) out.region = "Reverse-Active";
    else out.region = "Cutoff";

    return out;
}

MosfetEval evaluateMosfet(const Component& c, const DeviceModel& m,
                          double vgs_raw, double vds_raw,
                          double vgs_prev, double vds_prev,
                          bool apply_limit, double gmin) {
    MosfetEval out;
    bool is_pmos = (toUpper(m.kind) == "PMOS");
    double sign = is_pmos ? -1.0 : 1.0;

    double vto_raw = m.get("vto", is_pmos ? -1.0 : 1.0);
    double vto = sign * vto_raw; // positive threshold magnitude in normalized coords
    double kp = m.get("kp", is_pmos ? 1e-4 : 2e-4);
    double lambda = m.get("lambda", 0.0);
    double beta = kp * (c.w / std::max(1e-9, c.l));
    double cgs = m.get("cgs", 0.0);
    double cgd = m.get("cgd", 0.0);

    // Polarity-normalized coordinates (NMOS: vgs_n = vgs, vds_n = vds; PMOS: vgs_n = -vgs, vds_n = -vds)
    double vgs_n = sign * vgs_raw;
    double vds_n = sign * vds_raw;
    double vgs_old = sign * vgs_prev;
    double vds_old = sign * vds_prev;

    if (apply_limit) {
        vgs_n = fetlim(vgs_n, vgs_old, vto);
        double d_vds = vds_n - vds_old;
        if (std::fabs(d_vds) > 5.0) {
            vds_n = vds_old + (d_vds > 0.0 ? 5.0 : -5.0);
        }
    }

    out.vgs_limited = sign * vgs_n;
    out.vds_limited = sign * vds_n;
    out.cgs = cgs;
    out.cgd = cgd;

    // Handle source-drain swap seamlessly when vds_n < 0
    bool rev = (vds_n < 0.0);
    out.reversed = rev;
    double vgs_eff = rev ? (vgs_n - vds_n) : vgs_n;
    double vds_eff = rev ? -vds_n : vds_n;

    double id_eff = 0.0;
    double gm_eff = 0.0;
    double gds_eff = gmin;

    double vov = vgs_eff - vto;
    if (vov <= 0.0) {
        // Cutoff (with tiny subthreshold leakage gmin for numerical stability)
        id_eff = gmin * vds_eff;
        gm_eff = 0.0;
        gds_eff = gmin;
        out.region = "Cutoff";
    } else if (vds_eff < vov) {
        // Linear / Triode region
        double base = vov * vds_eff - 0.5 * vds_eff * vds_eff;
        double mod = 1.0 + lambda * vds_eff;
        id_eff = beta * base * mod + gmin * vds_eff;
        gm_eff = beta * vds_eff * mod;
        gds_eff = beta * ((vov - vds_eff) * mod + base * lambda) + gmin;
        out.region = "Triode";
    } else {
        // Saturation region
        double base = 0.5 * vov * vov;
        double mod = 1.0 + lambda * vds_eff;
        id_eff = beta * base * mod + gmin * vds_eff;
        gm_eff = beta * vov * mod;
        gds_eff = beta * base * lambda + gmin;
        out.region = "Saturation";
    }

    // Transform back from reversed & polarity-normalized coordinates:
    // If rev: id_n = -id_eff, vgs_eff = vgs_n - vds_n, vds_eff = -vds_n
    // d(id_n)/d(vgs_n) = -gm_eff
    // d(id_n)/d(vds_n) = - (gm_eff * (-1) + gds_eff * (-1)) = gm_eff + gds_eff
    double id_n, gm_n, gds_n;
    if (!rev) {
        id_n = id_eff;
        gm_n = gm_eff;
        gds_n = gds_eff;
    } else {
        id_n = -id_eff;
        gm_n = -gm_eff;
        gds_n = gm_eff + gds_eff;
    }

    // External coordinates: id = sign * id_n, derivatives have sign*sign = +1
    out.id = sign * id_n;
    out.gm = gm_n;
    out.gds = gds_n;
    out.ieq = out.id - out.gm * out.vgs_limited - out.gds * out.vds_limited;

    return out;
}

SwitchEval evaluateSwitch(const Component& c, const DeviceModel& m,
                          double vsw, double vctrl) {
    (void)c;
    SwitchEval out;
    double ron = std::max(1e-6, m.get("ron", 0.05));
    double roff = std::max(ron * 10.0, m.get("roff", 1e7));
    double vt = m.get("vt", 2.5);
    double vh = std::max(1e-3, std::fabs(m.get("vh", 0.1)));

    // Smooth log-conductance interpolation via tanh (C^infinity smooth -> rock-solid Newton convergence)
    double log_gon = std::log(1.0 / ron);
    double log_goff = std::log(1.0 / roff);
    double lm = 0.5 * (log_gon + log_goff);
    double ld = 0.5 * (log_gon - log_goff);

    double u = (vctrl - vt) / vh;
    double th = std::tanh(u);
    double sech2 = 1.0 - th * th;

    double gsw = std::exp(lm + ld * th);
    double dg_dvctrl = gsw * (ld / vh) * sech2;

    out.gsw = gsw;
    out.isw = gsw * vsw;
    out.gm_ctrl = dg_dvctrl * vsw;
    out.ieq = out.isw - out.gsw * vsw - out.gm_ctrl * vctrl;
    out.region = (vctrl >= vt) ? "ON" : "OFF";
    return out;
}

} // namespace pulsespice
