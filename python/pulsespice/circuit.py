"""Fluent programmatic SPICE netlist builder."""

from __future__ import annotations
from typing import Dict, List, Optional, Union

ValueType = Union[int, float, str]


def _fmt_val(v: ValueType) -> str:
    if isinstance(v, str):
        return v
    return f"{v:.12g}"


class Circuit:
    """Builds standard SPICE3 netlists programmatically in Python."""

    def __init__(self, title: str = "PulseSPICE Circuit"):
        self.title = title
        self._lines: List[str] = []

    def raw(self, line: str) -> "Circuit":
        self._lines.append(line)
        return self

    def param(self, **kwargs: ValueType) -> "Circuit":
        pairs = " ".join(f"{k}={_fmt_val(v)}" for k, v in kwargs.items())
        self._lines.append(f".param {pairs}")
        return self

    def model(self, name: str, kind: str, **params: ValueType) -> "Circuit":
        pstr = " ".join(f"{k.upper()}={_fmt_val(v)}" for k, v in params.items())
        self._lines.append(f".model {name} {kind.upper()}({pstr})")
        return self

    def R(self, name: str, n1: ValueType, n2: ValueType, value: ValueType,
          tol: Optional[ValueType] = None) -> "Circuit":
        extra = f" tol={_fmt_val(tol)}" if tol is not None else ""
        self._lines.append(f"R{name} {n1} {n2} {_fmt_val(value)}{extra}")
        return self

    def C(self, name: str, n1: ValueType, n2: ValueType, value: ValueType,
          ic: Optional[float] = None, esr: Optional[float] = None,
          tol: Optional[ValueType] = None) -> "Circuit":
        parts = [f"C{name}", str(n1), str(n2), _fmt_val(value)]
        if ic is not None:
            parts.append(f"ic={_fmt_val(ic)}")
        if esr is not None:
            parts.append(f"esr={_fmt_val(esr)}")
        if tol is not None:
            parts.append(f"tol={_fmt_val(tol)}")
        self._lines.append(" ".join(parts))
        return self

    def L(self, name: str, n1: ValueType, n2: ValueType, value: ValueType,
          ic: Optional[float] = None, dcr: Optional[float] = None,
          tol: Optional[ValueType] = None) -> "Circuit":
        parts = [f"L{name}", str(n1), str(n2), _fmt_val(value)]
        if ic is not None:
            parts.append(f"ic={_fmt_val(ic)}")
        if dcr is not None:
            parts.append(f"dcr={_fmt_val(dcr)}")
        if tol is not None:
            parts.append(f"tol={_fmt_val(tol)}")
        self._lines.append(" ".join(parts))
        return self

    def K(self, name: str, l1: str, l2: str, coupling: float) -> "Circuit":
        self._lines.append(f"K{name} {l1} {l2} {_fmt_val(coupling)}")
        return self

    def V(self, name: str, n1: ValueType, n2: ValueType,
          dc: Optional[ValueType] = None,
          ac: Optional[ValueType] = None,
          ac_phase: float = 0.0,
          waveform: Optional[str] = None) -> "Circuit":
        parts = [f"V{name}", str(n1), str(n2)]
        if dc is not None:
            parts.extend(["DC", _fmt_val(dc)])
        if ac is not None:
            parts.extend(["AC", _fmt_val(ac), _fmt_val(ac_phase)])
        if waveform:
            parts.append(waveform)
        if len(parts) == 3:
            parts.append("0")
        self._lines.append(" ".join(parts))
        return self

    def I(self, name: str, n1: ValueType, n2: ValueType,
          dc: Optional[ValueType] = None,
          ac: Optional[ValueType] = None,
          waveform: Optional[str] = None) -> "Circuit":
        parts = [f"I{name}", str(n1), str(n2)]
        if dc is not None:
            parts.extend(["DC", _fmt_val(dc)])
        if ac is not None:
            parts.extend(["AC", _fmt_val(ac)])
        if waveform:
            parts.append(waveform)
        self._lines.append(" ".join(parts))
        return self

    def D(self, name: str, anode: ValueType, cathode: ValueType,
          model: str = "default_d", area: float = 1.0) -> "Circuit":
        extra = f" area={_fmt_val(area)}" if area != 1.0 else ""
        self._lines.append(f"D{name} {anode} {cathode} {model}{extra}")
        return self

    def Q(self, name: str, nc: ValueType, nb: ValueType, ne: ValueType,
          model: str, area: float = 1.0) -> "Circuit":
        extra = f" area={_fmt_val(area)}" if area != 1.0 else ""
        self._lines.append(f"Q{name} {nc} {nb} {ne} {model}{extra}")
        return self

    def M(self, name: str, nd: ValueType, ng: ValueType, ns: ValueType,
          nb: ValueType, model: str, w: ValueType = "10u", l: ValueType = "1u") -> "Circuit":
        self._lines.append(f"M{name} {nd} {ng} {ns} {nb} {model} W={_fmt_val(w)} L={_fmt_val(l)}")
        return self

    def S(self, name: str, np: ValueType, nm: ValueType, ncp: ValueType, ncm: ValueType,
          model: str = "default_sw") -> "Circuit":
        self._lines.append(f"S{name} {np} {nm} {ncp} {ncm} {model}")
        return self

    def op(self) -> "Circuit":
        self._lines.append(".op")
        return self

    def dc(self, source: str, start: ValueType, stop: ValueType, step: ValueType) -> "Circuit":
        self._lines.append(f".dc {source} {_fmt_val(start)} {_fmt_val(stop)} {_fmt_val(step)}")
        return self

    def ac(self, sweep: str = "dec", pts: int = 35,
           fstart: ValueType = 10, fstop: ValueType = "1meg") -> "Circuit":
        self._lines.append(f".ac {sweep} {pts} {_fmt_val(fstart)} {_fmt_val(fstop)}")
        return self

    def tran(self, tstep: ValueType, tstop: ValueType, tstart: ValueType = 0,
             uic: bool = False, method: str = "trap", adaptive: bool = True) -> "Circuit":
        flags = ["uic"] if uic else []
        flags.append(f"method={method}")
        flags.append(f"adaptive={1 if adaptive else 0}")
        self._lines.append(f".tran {_fmt_val(tstep)} {_fmt_val(tstop)} {_fmt_val(tstart)} {' '.join(flags)}")
        return self

    def four(self, freq: ValueType, node: str) -> "Circuit":
        self._lines.append(f".four {_fmt_val(freq)} {node}")
        return self

    def mc(self, runs: int = 100, seed: int = 42,
           rtol: Optional[float] = None, ctol: Optional[float] = None,
           dist: str = "gaussian") -> "Circuit":
        parts = [f".mc runs={runs} seed={seed} dist={dist}"]
        if rtol is not None:
            parts.append(f"rtol={rtol}")
        if ctol is not None:
            parts.append(f"ctol={ctol}")
        self._lines.append(" ".join(parts))
        return self

    def to_netlist(self) -> str:
        body = "\n".join(self._lines)
        return f"* {self.title}\n{body}\n.end\n"

    def __str__(self) -> str:
        return self.to_netlist()
