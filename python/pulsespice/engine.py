"""Python wrapper around the native C++14 PulseSPICE simulation engine."""

from __future__ import annotations
import json
import os
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

from .circuit import Circuit
from . import metrics


class SimulationError(RuntimeError):
    """Raised when netlist parsing or SPICE numerical convergence fails."""


def _find_binary() -> Path:
    env_bin = os.environ.get("PULSESPICE_BIN")
    if env_bin and Path(env_bin).is_file():
        return Path(env_bin)

    here = Path(__file__).resolve()
    repo_root = here.parents[2]
    candidates = [
        repo_root / "build" / "pulsespice.exe",
        repo_root / "build" / "pulsespice",
        repo_root / "build" / "Release" / "pulsespice.exe",
        Path.cwd() / "build" / "pulsespice.exe",
        Path.cwd() / "build" / "pulsespice",
    ]
    for c in candidates:
        if c.is_file():
            return c
    raise FileNotFoundError(
        "Could not locate compiled 'pulsespice' executable. "
        "Build the C++ core first via CMake or set PULSESPICE_BIN."
    )


class Engine:
    """High-level interface to the C++14 PulseSPICE numerical solver."""

    def __init__(self, binary_path: Optional[Union[str, Path]] = None):
        self.binary = Path(binary_path) if binary_path else _find_binary()

    def _invoke(self, args: List[str], stdin_text: Optional[str] = None,
                timeout: float = 60.0) -> str:
        cmd = [str(self.binary)] + args
        proc = subprocess.run(
            cmd,
            input=stdin_text,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
        )
        if not proc.stdout.strip():
            raise SimulationError(
                f"PulseSPICE exited with code {proc.returncode}: {proc.stderr.strip()}"
            )
        return proc.stdout

    @staticmethod
    def _to_text(netlist_or_circuit: Union[str, Path, Circuit]) -> str:
        if isinstance(netlist_or_circuit, Circuit):
            return netlist_or_circuit.to_netlist()
        if isinstance(netlist_or_circuit, Path):
            return netlist_or_circuit.read_text(encoding="utf-8")
        return str(netlist_or_circuit)

    def run(self,
            source: Union[str, Path, Circuit],
            params: Optional[Dict[str, Union[float, str]]] = None,
            method: Optional[str] = None,
            adaptive: Optional[bool] = None,
            solver: str = "auto",
            compute_metrics: bool = True) -> Dict[str, Any]:
        """Runs all analyses declared in the netlist (.op, .dc, .ac, .tran, .four)."""
        args = ["run", "-", "--format", "json", "--solver", solver]
        if method:
            args.extend(["--method", method])
        if adaptive is not None:
            args.extend(["--adaptive", "1" if adaptive else "0"])
        if params:
            for k, v in params.items():
                args.extend(["--param", f"{k}={v}"])

        raw = self._invoke(args, stdin_text=self._to_text(source))
        data = json.loads(raw)
        if not data.get("ok", False):
            raise SimulationError(data.get("error", "Simulation failed"))

        if compute_metrics:
            self._attach_metrics(data)
        return data

    def monte_carlo(self,
                    source: Union[str, Path, Circuit],
                    runs: int = 100,
                    seed: int = 42,
                    threads: int = 0,
                    node: str = "",
                    mode: str = "",
                    rtol: Optional[float] = None,
                    ctol: Optional[float] = None,
                    ltol: Optional[float] = None,
                    dist: str = "gaussian",
                    params: Optional[Dict[str, Union[float, str]]] = None) -> Dict[str, Any]:
        """Runs multi-threaded C++ Monte Carlo tolerance analysis."""
        args = ["mc", "-", "--runs", str(runs), "--seed", str(seed), "--dist", dist]
        if threads > 0:
            args.extend(["--threads", str(threads)])
        if node:
            args.extend(["--node", node])
        if mode:
            args.extend(["--mode", mode])
        if rtol is not None:
            args.extend(["--rtol", str(rtol)])
        if ctol is not None:
            args.extend(["--ctol", str(ctol)])
        if ltol is not None:
            args.extend(["--ltol", str(ltol)])
        if params:
            for k, v in params.items():
                args.extend(["--param", f"{k}={v}"])

        raw = self._invoke(args, stdin_text=self._to_text(source), timeout=120.0)
        data = json.loads(raw)
        if not data.get("ok", False):
            raise SimulationError(data.get("error", "Monte Carlo failed"))
        return data

    def benchmark(self, nodes: Sequence[int] = (32, 64, 128, 256, 512, 800)) -> Dict[str, Any]:
        """Runs live C++ Sparse LU vs Dense LU scaling benchmark."""
        n_arg = ",".join(str(int(n)) for n in nodes)
        raw = self._invoke(["bench", "--nodes", n_arg], timeout=120.0)
        return json.loads(raw)

    def export_csv(self, source: Union[str, Path, Circuit],
                   params: Optional[Dict[str, Union[float, str]]] = None) -> str:
        args = ["run", "-", "--format", "csv"]
        if params:
            for k, v in params.items():
                args.extend(["--param", f"{k}={v}"])
        return self._invoke(args, stdin_text=self._to_text(source))

    @staticmethod
    def _attach_metrics(data: Dict[str, Any]) -> None:
        if data.get("tran") and data["tran"].get("converged"):
            t = data["tran"]["time"]
            tran_m = {}
            for node, vals in data["tran"]["node_voltages"].items():
                if ":" in node:
                    continue
                tran_m[node] = metrics.summarize_transient(t, vals)
            data["tran"]["metrics"] = tran_m

        if data.get("ac") and data["ac"].get("converged"):
            f = data["ac"]["frequencies"]
            ac_m = {}
            for node, tr in data["ac"]["node_traces"].items():
                if ":" in node:
                    continue
                ac_m[node] = metrics.summarize_ac(f, tr["mag_db"], tr["phase_deg"])
            data["ac"]["metrics"] = ac_m
