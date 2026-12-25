#pragma once

#include "pulsespice/types.hpp"
#include <string>

namespace pulsespice {

// SPICE3 junction voltage limiting (prevents exponential overflow in Newton-Raphson)
double pnjlim(double vnew, double vold, double vt, double vcrit, bool& limited);

// SPICE3 MOSFET gate/drain voltage limiting
double fetlim(double vnew, double vold, double vto);

struct DiodeEval {
    double id = 0.0;      // current from anode (+) to cathode (-)
    double gd = 0.0;      // d(id)/d(vd)
    double ieq = 0.0;     // Norton equivalent current = id - gd * vd
    double cap = 0.0;     // total small-signal / dynamic capacitance (Cj + Cd)
    double vd_limited = 0.0;
    std::string region;
};

struct BjtEval {
    // Terminal currents entering device (NPN & PNP unified in external coordinates)
    double ic = 0.0;
    double ib = 0.0;
    double ie = 0.0;
    // Partial derivatives w.r.t. external (vbe = vb-ve, vbc = vb-vc)
    double dic_dvbe = 0.0;
    double dic_dvbc = 0.0;
    double dib_dvbe = 0.0;
    double dib_dvbc = 0.0;
    // Dynamic capacitances
    double cbe = 0.0;
    double cbc = 0.0;
    double vbe_limited = 0.0;
    double vbc_limited = 0.0;
    std::string region;
};

struct MosfetEval {
    // Current from Drain to Source (positive into drain for NMOS, negative into drain for PMOS)
    double id = 0.0;
    double gm = 0.0;      // d(id)/d(vgs)
    double gds = 0.0;     // d(id)/d(vds)
    double ieq = 0.0;     // id - gm*vgs - gds*vds
    double cgs = 0.0;
    double cgd = 0.0;
    double vgs_limited = 0.0;
    double vds_limited = 0.0;
    bool reversed = false;
    std::string region;
};

struct SwitchEval {
    double isw = 0.0;     // current from n+ to n-
    double gsw = 0.0;     // d(isw)/d(vsw)
    double gm_ctrl = 0.0; // d(isw)/d(vctrl)
    double ieq = 0.0;     // isw - gsw*vsw - gm_ctrl*vctrl
    std::string region;
};

const DeviceModel& lookupModel(const Circuit& ckt, const std::string& name, const std::string& fallback_kind);

DiodeEval evaluateDiode(const Component& c, const DeviceModel& m, double vd_raw,
                        double vd_prev, bool apply_limit, double vt, double gmin);

BjtEval evaluateBjt(const Component& c, const DeviceModel& m,
                    double vbe_raw, double vbc_raw,
                    double vbe_prev, double vbc_prev,
                    bool apply_limit, double vt, double gmin);

MosfetEval evaluateMosfet(const Component& c, const DeviceModel& m,
                          double vgs_raw, double vds_raw,
                          double vgs_prev, double vds_prev,
                          bool apply_limit, double gmin);

SwitchEval evaluateSwitch(const Component& c, const DeviceModel& m,
                          double vsw, double vctrl);

} // namespace pulsespice
