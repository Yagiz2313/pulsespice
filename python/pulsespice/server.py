"""PulseSPICE Interactive Studio HTTP + REST API Server (Zero External Deps)."""

from __future__ import annotations
import argparse
import json
import mimetypes
import traceback
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List
from urllib.parse import urlparse

from .engine import Engine, SimulationError

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "web"
EXAMPLES_DIR = REPO_ROOT / "examples"

PRESET_META: Dict[str, Dict[str, str]] = {
    "01_rc_step_and_bode.cir": {
        "category": "Linear & Filters",
        "tag": "Analytical",
        "desc": "1st-Order RC low-pass step response & exact Bode roll-off (-20 dB/dec) with tolerance sweep.",
    },
    "02_rlc_underdamped.cir": {
        "category": "Linear & Filters",
        "tag": "Resonance",
        "desc": "2nd-Order series RLC resonator (f0=15.9 kHz, Q=3.16): underdamped overshoot & Bode peak.",
    },
    "03_fullwave_bridge_rectifier.cir": {
        "category": "Power Electronics",
        "tag": "Nonlinear Diodes",
        "desc": "4x 1N4148 Shockley diode bridge rectifier + bulk capacitor ripple & harmonic spectrum.",
    },
    "04_bjt_ce_amplifier.cir": {
        "category": "Semiconductors",
        "tag": "BJT Ebers-Moll",
        "desc": "2N2222 Common-Emitter amplifier with DC Q-point bias, AC small-signal gain & THD.",
    },
    "05_mosfet_cmos_inverter.cir": {
        "category": "Semiconductors",
        "tag": "CMOS Level-1",
        "desc": "Complementary NMOS+PMOS logic inverter: DC Voltage Transfer Characteristic & switching transient.",
    },
    "06_buck_smps_converter.cir": {
        "category": "Power Electronics",
        "tag": "SMPS 100kHz",
        "desc": "12V->5V Buck DC-DC converter with PWM switch, Schottky diode, LC filter & adaptive LTE control.",
    },
    "07_sallen_key_butterworth.cir": {
        "category": "Active Filters",
        "tag": "Monte Carlo",
        "desc": "10 kHz Sallen-Key 2nd-order Butterworth filter using hierarchical .subckt Op-Amp & 150-run MC.",
    },
    "08_wien_bridge_oscillator.cir": {
        "category": "Oscillators & RF",
        "tag": "Autonomous",
        "desc": "Self-starting 1 kHz Wien-Bridge oscillator with nonlinear diode AGC & FFT purity analysis.",
    },
    "09_coupled_transformer.cir": {
        "category": "Magnetics",
        "tag": "Mutual K",
        "desc": "Coupled-inductor isolation transformer (1:2 step-up, k=0.995) AC & transient analysis.",
    },
    "10_bjt_diff_pair.cir": {
        "category": "Analog IC",
        "tag": "Diff Pair",
        "desc": "Long-tailed BJT differential pair amplifier with balanced DC bias & differential AC gain.",
    },
}


def load_presets() -> List[Dict[str, Any]]:
    presets = []
    if not EXAMPLES_DIR.is_dir():
        return presets
    for path in sorted(EXAMPLES_DIR.glob("*.cir")):
        text = path.read_text(encoding="utf-8")
        first_line = text.splitlines()[0].lstrip("* ").strip() if text.splitlines() else path.stem
        meta = PRESET_META.get(path.name, {
            "category": "Examples",
            "tag": "SPICE",
            "desc": first_line,
        })
        presets.append({
            "id": path.name,
            "title": first_line,
            "category": meta["category"],
            "tag": meta["tag"],
            "description": meta["desc"],
            "netlist": text,
        })
    return presets


class StudioHandler(BaseHTTPRequestHandler):
    engine: Engine = None  # type: ignore

    def log_message(self, fmt: str, *args: Any) -> None:
        # Clean concise console log
        print(f"[PulseSPICE] {self.command} {self.path} -> {args[1] if len(args) > 1 else ''}")

    def _send_json(self, payload: Any, status: int = 200) -> None:
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _read_json(self) -> Dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        raw = self.rfile.read(length) if length > 0 else b"{}"
        return json.loads(raw.decode("utf-8"))

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path

        if path == "/api/health":
            self._send_json({"ok": True, "engine": str(self.engine.binary)})
            return

        if path == "/api/presets":
            self._send_json({"ok": True, "presets": load_presets()})
            return

        # Serve static Studio UI files from web/
        rel = "index.html" if path in ("/", "") else path.lstrip("/")
        file_path = (WEB_DIR / rel).resolve()
        if not str(file_path).startswith(str(WEB_DIR.resolve())) or not file_path.is_file():
            self.send_error(HTTPStatus.NOT_FOUND, "Not Found")
            return

        mime, _ = mimetypes.guess_type(str(file_path))
        content = file_path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", f"{mime or 'application/octet-stream'}; charset=utf-8")
        self.send_header("Content-Length", str(len(content)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(content)

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path
        try:
            body = self._read_json()

            if path == "/api/simulate":
                netlist = body.get("netlist", "")
                params = body.get("params") or {}
                method = body.get("method")
                adaptive = body.get("adaptive")
                solver = body.get("solver", "auto")
                res = self.engine.run(
                    netlist,
                    params=params,
                    method=method,
                    adaptive=adaptive,
                    solver=solver,
                    compute_metrics=True,
                )
                self._send_json(res)
                return

            if path == "/api/montecarlo":
                netlist = body.get("netlist", "")
                res = self.engine.monte_carlo(
                    netlist,
                    runs=int(body.get("runs", 100)),
                    seed=int(body.get("seed", 42)),
                    threads=int(body.get("threads", 0)),
                    node=str(body.get("node", "")),
                    mode=str(body.get("mode", "")),
                    rtol=body.get("rtol"),
                    ctol=body.get("ctol"),
                    ltol=body.get("ltol"),
                    dist=str(body.get("dist", "gaussian")),
                    params=body.get("params") or {},
                )
                self._send_json(res)
                return

            if path == "/api/benchmark":
                nodes = body.get("nodes", [32, 64, 128, 256, 512, 800])
                res = self.engine.benchmark(nodes=nodes)
                self._send_json(res)
                return

            if path == "/api/export/csv":
                netlist = body.get("netlist", "")
                params = body.get("params") or {}
                csv_text = self.engine.export_csv(netlist, params=params)
                raw = csv_text.encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "text/csv; charset=utf-8")
                self.send_header("Content-Disposition", 'attachment; filename="pulsespice_export.csv"')
                self.send_header("Content-Length", str(len(raw)))
                self.end_headers()
                self.wfile.write(raw)
                return

            self._send_json({"ok": False, "error": f"Unknown endpoint: {path}"}, status=404)

        except SimulationError as exc:
            self._send_json({"ok": False, "error": str(exc)}, status=400)
        except Exception as exc:
            traceback.print_exc()
            self._send_json({"ok": False, "error": str(exc)}, status=500)


def run_server(host: str = "127.0.0.1", port: int = 8765) -> None:
    StudioHandler.engine = Engine()
    server = ThreadingHTTPServer((host, port), StudioHandler)
    print(f"PulseSPICE Studio running at http://{host}:{port}")
    print(f"Native C++14 Engine: {StudioHandler.engine.binary}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down PulseSPICE Studio...")
        server.server_close()


def main() -> None:
    parser = argparse.ArgumentParser(description="PulseSPICE Interactive Studio Server")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    run_server(host=args.host, port=args.port)


if __name__ == "__main__":
    main()
