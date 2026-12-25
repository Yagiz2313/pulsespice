/* PulseSPICE High-DPI Canvas Instruments & SVG Topology Visualizer */

const TRACE_COLORS = [
  "#38bdf8", "#34d399", "#fbbf24", "#f472b6", "#a78bfa",
  "#fb923c", "#2dd4bf", "#f87171", "#60a5fa", "#a3e635"
];

function fmtEng(val, unit = "", digits = 3) {
  if (val === null || val === undefined || !isFinite(val)) return "—";
  const a = Math.abs(val);
  if (a === 0) return `0${unit ? " " + unit : ""}`;
  const prefixes = [
    [1e9, "G"], [1e6, "M"], [1e3, "k"], [1, ""],
    [1e-3, "m"], [1e-6, "µ"], [1e-9, "n"], [1e-12, "p"], [1e-15, "f"]
  ];
  for (const [scale, p] of prefixes) {
    if (a >= scale) {
      return `${(val / scale).toPrecision(digits)} ${p}${unit}`.trim();
    }
  }
  return `${val.toExponential(2)} ${unit}`.trim();
}

function setupCanvas(canvas) {
  const rect = canvas.getBoundingClientRect();
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(200, Math.floor(rect.width));
  const h = Math.max(140, Math.floor(rect.height));
  if (canvas.width !== Math.floor(w * dpr) || canvas.height !== Math.floor(h * dpr)) {
    canvas.width = Math.floor(w * dpr);
    canvas.height = Math.floor(h * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

function drawGridAndAxes(ctx, pad, w, h, xMin, xMax, yMin, yMax, opts = {}) {
  const pw = w - pad.l - pad.r;
  const ph = h - pad.t - pad.b;
  const xLog = !!opts.xLog;
  const xUnit = opts.xUnit || "";
  const yUnit = opts.yUnit || "";

  ctx.fillStyle = "#070b12";
  ctx.fillRect(0, 0, w, h);

  // Subtle glow frame
  ctx.strokeStyle = "#1c283d";
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, pw, ph);

  ctx.font = "11px 'JetBrains Mono', Consolas, monospace";

  // Horizontal grid
  const ny = opts.ny || 6;
  for (let i = 0; i <= ny; i++) {
    const frac = i / ny;
    const y = pad.t + frac * ph;
    const val = yMax - frac * (yMax - yMin);
    ctx.strokeStyle = (Math.abs(val) < 1e-9 * (yMax - yMin + 1)) ? "#2c3f5f" : "#141d2e";
    ctx.beginPath();
    ctx.moveTo(pad.l, y);
    ctx.lineTo(pad.l + pw, y);
    ctx.stroke();

    ctx.fillStyle = "#8ea0bc";
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    const lbl = opts.yRaw ? `${val.toFixed(1)}${yUnit}` : fmtEng(val, yUnit, 3);
    ctx.fillText(lbl, pad.l - 7, y);
  }

  // Vertical grid
  if (xLog && xMin > 0 && xMax > xMin) {
    const dMin = Math.floor(Math.log10(xMin));
    const dMax = Math.ceil(Math.log10(xMax));
    const logMin = Math.log10(xMin);
    const logSpan = Math.log10(xMax) - logMin;
    for (let d = dMin; d <= dMax; d++) {
      for (let sub = 1; sub <= 9; sub++) {
        const f = sub * Math.pow(10, d);
        if (f < xMin * 0.999 || f > xMax * 1.001) continue;
        const x = pad.l + ((Math.log10(f) - logMin) / logSpan) * pw;
        ctx.strokeStyle = (sub === 1) ? "#23324d" : "#111927";
        ctx.beginPath();
        ctx.moveTo(x, pad.t);
        ctx.lineTo(x, pad.t + ph);
        ctx.stroke();
        if (sub === 1) {
          ctx.fillStyle = "#8ea0bc";
          ctx.textAlign = "center";
          ctx.textBaseline = "top";
          ctx.fillText(fmtEng(f, xUnit, 2), x, pad.t + ph + 6);
        }
      }
    }
  } else {
    const nx = opts.nx || 8;
    for (let i = 0; i <= nx; i++) {
      const frac = i / nx;
      const x = pad.l + frac * pw;
      const val = xMin + frac * (xMax - xMin);
      ctx.strokeStyle = "#141d2e";
      ctx.beginPath();
      ctx.moveTo(x, pad.t);
      ctx.lineTo(x, pad.t + ph);
      ctx.stroke();

      ctx.fillStyle = "#8ea0bc";
      ctx.textAlign = "center";
      ctx.textBaseline = "top";
      ctx.fillText(fmtEng(val, xUnit, 3), x, pad.t + ph + 6);
    }
  }

  if (opts.title) {
    ctx.fillStyle = "#cbd5e1";
    ctx.font = "600 11.5px Inter, system-ui, sans-serif";
    ctx.textAlign = "left";
    ctx.textBaseline = "top";
    ctx.fillText(opts.title, pad.l + 8, pad.t + 6);
  }
  return { pw, ph };
}

function sampleAtX(xs, ys, xTarget) {
  if (!xs || !xs.length) return 0;
  if (xTarget <= xs[0]) return ys[0];
  if (xTarget >= xs[xs.length - 1]) return ys[ys.length - 1];
  let lo = 0, hi = xs.length - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (xs[mid] <= xTarget) lo = mid;
    else hi = mid;
  }
  const den = xs[hi] - xs[lo];
  const a = den > 0 ? (xTarget - xs[lo]) / den : 0;
  return ys[lo] + a * (ys[hi] - ys[lo]);
}

/* ==================== 1. INTERACTIVE OSCILLOSCOPE ==================== */
class OscilloscopePlot {
  constructor(canvas, onCursorUpdate) {
    this.canvas = canvas;
    this.onCursorUpdate = onCursorUpdate;
    this.pad = { l: 68, r: 22, t: 22, b: 30 };
    this.data = null;
    this.channels = []; // { key, label, values, color, visible }
    this.showDt = false;
    this.showCursors = true;
    this.viewX = [0, 1];
    this.cursorA = 0.25;
    this.cursorB = 0.65;
    this.dragMode = null;
    this.dragStartX = 0;
    this.dragStartView = [0, 1];
    this._bindEvents();
  }

  setData(tran, channels, resetView = true) {
    this.data = tran;
    this.channels = channels;
    if (tran && tran.time && tran.time.length >= 2) {
      const t0 = tran.time[0];
      const t1 = tran.time[tran.time.length - 1];
      if (resetView) {
        this.viewX = [t0, t1];
        this.cursorA = t0 + 0.2 * (t1 - t0);
        this.cursorB = t0 + 0.6 * (t1 - t0);
      }
    }
    this.draw();
  }

  resetZoom() {
    if (!this.data || !this.data.time.length) return;
    const t0 = this.data.time[0];
    const t1 = this.data.time[this.data.time.length - 1];
    this.viewX = [t0, t1];
    this.draw();
  }

  _xToTime(px) {
    const rect = this.canvas.getBoundingClientRect();
    const pw = rect.width - this.pad.l - this.pad.r;
    const frac = Math.max(0, Math.min(1, (px - this.pad.l) / Math.max(1, pw)));
    return this.viewX[0] + frac * (this.viewX[1] - this.viewX[0]);
  }

  _timeToX(t, pw) {
    return this.pad.l + ((t - this.viewX[0]) / Math.max(1e-18, this.viewX[1] - this.viewX[0])) * pw;
  }

  _bindEvents() {
    this.canvas.addEventListener("mousedown", (e) => {
      if (!this.data || !this.data.time.length) return;
      const rect = this.canvas.getBoundingClientRect();
      const px = e.clientX - rect.left;
      const pw = rect.width - this.pad.l - this.pad.r;
      if (this.showCursors) {
        const xa = this._timeToX(this.cursorA, pw);
        const xb = this._timeToX(this.cursorB, pw);
        if (Math.abs(px - xa) < 12) { this.dragMode = "A"; return; }
        if (Math.abs(px - xb) < 12) { this.dragMode = "B"; return; }
      }
      this.dragMode = "pan";
      this.dragStartX = px;
      this.dragStartView = [...this.viewX];
    });

    window.addEventListener("mousemove", (e) => {
      if (!this.dragMode || !this.data) return;
      const rect = this.canvas.getBoundingClientRect();
      const px = e.clientX - rect.left;
      if (this.dragMode === "A") {
        this.cursorA = this._xToTime(px);
        this.draw();
      } else if (this.dragMode === "B") {
        this.cursorB = this._xToTime(px);
        this.draw();
      } else if (this.dragMode === "pan") {
        const pw = Math.max(1, rect.width - this.pad.l - this.pad.r);
        const dt = -((px - this.dragStartX) / pw) * (this.dragStartView[1] - this.dragStartView[0]);
        const tMin = this.data.time[0], tMax = this.data.time[this.data.time.length - 1];
        const span = this.dragStartView[1] - this.dragStartView[0];
        let n0 = this.dragStartView[0] + dt;
        n0 = Math.max(tMin, Math.min(tMax - span, n0));
        this.viewX = [n0, n0 + span];
        this.draw();
      }
    });

    window.addEventListener("mouseup", () => { this.dragMode = null; });

    this.canvas.addEventListener("wheel", (e) => {
      if (!this.data || !this.data.time.length) return;
      e.preventDefault();
      const rect = this.canvas.getBoundingClientRect();
      const px = e.clientX - rect.left;
      const tMouse = this._xToTime(px);
      const factor = e.deltaY < 0 ? 0.78 : 1.28;
      const tMin = this.data.time[0], tMax = this.data.time[this.data.time.length - 1];
      let n0 = tMouse - (tMouse - this.viewX[0]) * factor;
      let n1 = tMouse + (this.viewX[1] - tMouse) * factor;
      n0 = Math.max(tMin, n0);
      n1 = Math.min(tMax, n1);
      if (n1 - n0 > (tMax - tMin) * 1e-4) {
        this.viewX = [n0, n1];
        this.draw();
      }
    }, { passive: false });
  }

  draw() {
    const { ctx, w, h } = setupCanvas(this.canvas);
    if (!this.data || !this.data.time || this.data.time.length < 2) {
      ctx.fillStyle = "#070b12";
      ctx.fillRect(0, 0, w, h);
      ctx.fillStyle = "#64748b";
      ctx.font = "13px Inter, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("No Transient (.tran) waveform for this circuit. Try Bode / DC tabs or add .tran.", w / 2, h / 2);
      return;
    }

    const active = this.channels.filter(c => c.visible);
    const tArr = this.data.time;
    const [x0, x1] = this.viewX;

    let yMin = Infinity, yMax = -Infinity;
    for (const ch of active) {
      for (let i = 0; i < tArr.length; i++) {
        if (tArr[i] < x0 || tArr[i] > x1) continue;
        const v = ch.values[i];
        if (v < yMin) yMin = v;
        if (v > yMax) yMax = v;
      }
    }
    if (!isFinite(yMin) || !isFinite(yMax)) { yMin = -1; yMax = 1; }
    if (Math.abs(yMax - yMin) < 1e-9) { yMin -= 1; yMax += 1; }
    const margin = (yMax - yMin) * 0.1;
    yMin -= margin; yMax += margin;

    const unit = (active.length === 1 && active[0].isCurrent) ? "A" : "V";
    const { pw, ph } = drawGridAndAxes(ctx, this.pad, w, h, x0, x1, yMin, yMax, {
      xUnit: "s", yUnit: unit
    });

    ctx.save();
    ctx.beginPath();
    ctx.rect(this.pad.l, this.pad.t, pw, ph);
    ctx.clip();

    // Optional adaptive LTE timestep overlay (background bars/line)
    if (this.showDt && this.data.timesteps && this.data.timesteps.length === tArr.length) {
      const dts = this.data.timesteps;
      let dtMax = 0;
      for (const d of dts) if (d > dtMax) dtMax = d;
      if (dtMax > 0) {
        ctx.strokeStyle = "rgba(167, 139, 250, 0.45)";
        ctx.fillStyle = "rgba(167, 139, 250, 0.10)";
        ctx.lineWidth = 1.1;
        ctx.beginPath();
        let started = false;
        for (let i = 1; i < tArr.length; i++) {
          if (tArr[i] < x0 || tArr[i] > x1) continue;
          const px = this._timeToX(tArr[i], pw);
          const py = this.pad.t + ph - (dts[i] / dtMax) * (ph * 0.35);
          if (!started) { ctx.moveTo(px, this.pad.t + ph); ctx.lineTo(px, py); started = true; }
          else ctx.lineTo(px, py);
        }
        if (started) {
          ctx.lineTo(this.pad.l + pw, this.pad.t + ph);
          ctx.closePath();
          ctx.fill();
          ctx.stroke();
        }
      }
    }

    // Draw traces
    for (const ch of active) {
      ctx.strokeStyle = ch.color;
      ctx.lineWidth = 1.9;
      ctx.shadowColor = ch.color;
      ctx.shadowBlur = 4;
      ctx.beginPath();
      let started = false;
      const stride = Math.max(1, Math.floor(tArr.length / 4000));
      for (let i = 0; i < tArr.length; i += stride) {
        const ti = tArr[i];
        if (ti < x0 - (x1 - x0) * 0.05 || ti > x1 + (x1 - x0) * 0.05) continue;
        const px = this._timeToX(ti, pw);
        const py = this.pad.t + ((yMax - ch.values[i]) / (yMax - yMin)) * ph;
        if (!started) { ctx.moveTo(px, py); started = true; }
        else ctx.lineTo(px, py);
      }
      ctx.stroke();
      ctx.shadowBlur = 0;
    }

    // Dual interactive cursors A & B
    if (this.showCursors) {
      const drawCursor = (tVal, color, tag) => {
        const cx = this._timeToX(tVal, pw);
        ctx.strokeStyle = color;
        ctx.lineWidth = 1.25;
        ctx.setLineDash([5, 4]);
        ctx.beginPath();
        ctx.moveTo(cx, this.pad.t);
        ctx.lineTo(cx, this.pad.t + ph);
        ctx.stroke();
        ctx.setLineDash([]);

        ctx.fillStyle = color;
        ctx.fillRect(cx - 8, this.pad.t, 16, 15);
        ctx.fillStyle = "#070b12";
        ctx.font = "700 10px 'JetBrains Mono', monospace";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.fillText(tag, cx, this.pad.t + 8);

        if (active.length > 0) {
          const v = sampleAtX(tArr, active[0].values, tVal);
          const cy = this.pad.t + ((yMax - v) / (yMax - yMin)) * ph;
          ctx.beginPath();
          ctx.arc(cx, cy, 4.5, 0, Math.PI * 2);
          ctx.fillStyle = color;
          ctx.fill();
        }
      };
      drawCursor(this.cursorA, "#38bdf8", "A");
      drawCursor(this.cursorB, "#fbbf24", "B");
    }

    ctx.restore();

    if (this.onCursorUpdate && active.length > 0) {
      const primary = active[0];
      const va = sampleAtX(tArr, primary.values, this.cursorA);
      const vb = sampleAtX(tArr, primary.values, this.cursorB);
      this.onCursorUpdate({
        channel: primary.label,
        unit: primary.isCurrent ? "A" : "V",
        tA: this.cursorA, tB: this.cursorB, vA: va, vB: vb
      });
    }
  }
}

/* ==================== 2. BODE & NETWORK ANALYZER ==================== */
function drawBodePlots(magCanvas, phaseCanvas, ac, channels, showGroupDelay) {
  const active = channels.filter(c => c.visible);
  const freqs = ac ? ac.frequencies : [];
  if (!ac || !freqs.length || !active.length) {
    for (const cv of [magCanvas, phaseCanvas]) {
      const { ctx, w, h } = setupCanvas(cv);
      ctx.fillStyle = "#070b12";
      ctx.fillRect(0, 0, w, h);
      ctx.fillStyle = "#64748b";
      ctx.font = "13px Inter, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("No AC (.ac) sweep in this circuit.", w / 2, h / 2);
    }
    return;
  }

  const fMin = freqs[0], fMax = freqs[freqs.length - 1];
  const logMin = Math.log10(fMin), logSpan = Math.log10(fMax) - logMin;
  const pad = { l: 68, r: 22, t: 24, b: 26 };

  // Magnitude Plot
  {
    const { ctx, w, h } = setupCanvas(magCanvas);
    let yMin = Infinity, yMax = -Infinity;
    for (const ch of active) {
      for (const v of ch.trace.mag_db) {
        if (v < yMin) yMin = v;
        if (v > yMax) yMax = v;
      }
    }
    yMin = Math.max(yMin - 5, yMax - 90);
    yMax = yMax + 5;
    const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, fMin, fMax, yMin, yMax, {
      xLog: true, xUnit: "Hz", yUnit: " dB", yRaw: true, ny: 5, title: "Magnitude |H(jω)| (dB)"
    });

    ctx.save();
    ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();
    for (const ch of active) {
      ctx.strokeStyle = ch.color;
      ctx.lineWidth = 2.0;
      ctx.beginPath();
      for (let i = 0; i < freqs.length; i++) {
        const px = pad.l + ((Math.log10(freqs[i]) - logMin) / logSpan) * pw;
        const py = pad.t + ((yMax - ch.trace.mag_db[i]) / (yMax - yMin)) * ph;
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.stroke();

      // Annotate -3 dB cutoff marker if present
      if (ch.metrics && ch.metrics.cutoff_3db_hz) {
        const fc = ch.metrics.cutoff_3db_hz;
        const fx = pad.l + ((Math.log10(fc) - logMin) / logSpan) * pw;
        ctx.strokeStyle = "rgba(251, 191, 36, 0.7)";
        ctx.setLineDash([4, 4]);
        ctx.beginPath(); ctx.moveTo(fx, pad.t); ctx.lineTo(fx, pad.t + ph); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = "#fbbf24";
        ctx.font = "600 10.5px 'JetBrains Mono', monospace";
        ctx.textAlign = "left";
        ctx.fillText(`f-3dB = ${fmtEng(fc, "Hz", 4)}`, Math.min(fx + 5, pad.l + pw - 125), pad.t + 18);
      }
    }
    ctx.restore();
  }

  // Phase or Group Delay Plot
  {
    const { ctx, w, h } = setupCanvas(phaseCanvas);
    let yMin = Infinity, yMax = -Infinity;
    for (const ch of active) {
      const arr = showGroupDelay ? ch.trace.group_delay_s : ch.trace.phase_deg;
      for (const v of arr) {
        if (v < yMin) yMin = v;
        if (v > yMax) yMax = v;
      }
    }
    if (Math.abs(yMax - yMin) < 1e-12) { yMin -= 1; yMax += 1; }
    const m = (yMax - yMin) * 0.1;
    yMin -= m; yMax += m;

    const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, fMin, fMax, yMin, yMax, {
      xLog: true,
      xUnit: "Hz",
      yUnit: showGroupDelay ? "s" : "°",
      yRaw: !showGroupDelay,
      ny: 5,
      title: showGroupDelay ? "Group Delay τg = -dφ/dω" : "Unwrapped Phase ∠H(jω) (deg)"
    });

    ctx.save();
    ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();
    for (const ch of active) {
      const arr = showGroupDelay ? ch.trace.group_delay_s : ch.trace.phase_deg;
      ctx.strokeStyle = ch.color;
      ctx.lineWidth = 2.0;
      ctx.beginPath();
      for (let i = 0; i < freqs.length; i++) {
        const px = pad.l + ((Math.log10(freqs[i]) - logMin) / logSpan) * pw;
        const py = pad.t + ((yMax - arr[i]) / (yMax - yMin)) * ph;
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.stroke();
    }
    ctx.restore();
  }
}

/* ==================== 3. FFT SPECTRUM ANALYZER ==================== */
function drawFftPlot(canvas, fft) {
  const { ctx, w, h } = setupCanvas(canvas);
  if (!fft || !fft.valid || !fft.frequencies.length) {
    ctx.fillStyle = "#070b12";
    ctx.fillRect(0, 0, w, h);
    ctx.fillStyle = "#64748b";
    ctx.font = "13px Inter, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Run a Transient (.tran) simulation to inspect the Radix-2 FFT Spectrum.", w / 2, h / 2);
    return;
  }

  const freqs = fft.frequencies;
  const dbv = fft.mag_dbv;
  // Auto-zoom X up to 12x fundamental (or Nyquist) for crisp harmonic readability
  const fNyq = freqs[freqs.length - 1];
  const fMax = (fft.fundamental_hz > 0) ? Math.min(fNyq, Math.max(fft.fundamental_hz * 12, fNyq * 0.08)) : fNyq;
  const pad = { l: 68, r: 22, t: 26, b: 30 };

  let yMax = -120;
  for (let i = 1; i < dbv.length; i++) {
    if (freqs[i] <= fMax && dbv[i] > yMax) yMax = dbv[i];
  }
  yMax = Math.ceil((yMax + 10) / 10) * 10;
  const yMin = yMax - 110;

  const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, 0, fMax, yMin, yMax, {
    xUnit: "Hz", yUnit: " dBV", yRaw: true, ny: 6, title: `FFT Spectrum — V(${fft.signal_name})`
  });

  ctx.save();
  ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();

  // Filled spectrum curve
  ctx.beginPath();
  ctx.moveTo(pad.l, pad.t + ph);
  for (let i = 0; i < freqs.length && freqs[i] <= fMax; i++) {
    const px = pad.l + (freqs[i] / fMax) * pw;
    const val = Math.max(yMin, Math.min(yMax, dbv[i]));
    const py = pad.t + ((yMax - val) / (yMax - yMin)) * ph;
    ctx.lineTo(px, py);
  }
  ctx.lineTo(pad.l + pw, pad.t + ph);
  ctx.closePath();
  const grad = ctx.createLinearGradient(0, pad.t, 0, pad.t + ph);
  grad.addColorStop(0, "rgba(56, 189, 248, 0.40)");
  grad.addColorStop(1, "rgba(56, 189, 248, 0.02)");
  ctx.fillStyle = grad;
  ctx.fill();

  ctx.strokeStyle = "#38bdf8";
  ctx.lineWidth = 1.7;
  ctx.beginPath();
  for (let i = 0; i < freqs.length && freqs[i] <= fMax; i++) {
    const px = pad.l + (freqs[i] / fMax) * pw;
    const val = Math.max(yMin, Math.min(yMax, dbv[i]));
    const py = pad.t + ((yMax - val) / (yMax - yMin)) * ph;
    if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
  }
  ctx.stroke();

  // Harmonic pins H1..H7
  if (fft.harmonics && fft.fundamental_hz > 0) {
    for (const hm of fft.harmonics.slice(0, 7)) {
      const fh = fft.fundamental_hz * hm.order;
      if (fh > fMax) continue;
      const px = pad.l + (fh / fMax) * pw;
      const py = pad.t + ((yMax - Math.max(yMin, hm.dbv)) / (yMax - yMin)) * ph;
      ctx.fillStyle = hm.order === 1 ? "#34d399" : "#fbbf24";
      ctx.beginPath(); ctx.arc(px, py, 4, 0, Math.PI * 2); ctx.fill();
      ctx.font = "700 10px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      ctx.fillText(`H${hm.order}`, px, Math.max(pad.t + 12, py - 9));
    }
  }
  ctx.restore();
}

/* ==================== 4. DC TRANSFER SWEEP ==================== */
function drawDcPlot(canvas, dc, channels) {
  const { ctx, w, h } = setupCanvas(canvas);
  const active = channels.filter(c => c.visible);
  if (!dc || !dc.sweep_values.length || !active.length) {
    ctx.fillStyle = "#070b12";
    ctx.fillRect(0, 0, w, h);
    ctx.fillStyle = "#64748b";
    ctx.font = "13px Inter, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("No .dc sweep in this netlist (try CMOS Inverter preset).", w / 2, h / 2);
    return;
  }
  const xs = dc.sweep_values;
  let yMin = Infinity, yMax = -Infinity;
  for (const ch of active) {
    for (const v of ch.values) {
      if (v < yMin) yMin = v;
      if (v > yMax) yMax = v;
    }
  }
  const m = Math.max(0.1, (yMax - yMin) * 0.1);
  yMin -= m; yMax += m;
  const pad = { l: 68, r: 22, t: 24, b: 30 };
  const xMin = Math.min(xs[0], xs[xs.length - 1]);
  const xMax = Math.max(xs[0], xs[xs.length - 1]);
  const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, xMin, xMax, yMin, yMax, {
    xUnit: "V", yUnit: active[0].isCurrent ? "A" : "V",
    title: `DC Sweep vs ${dc.sweep_source}`
  });

  for (const ch of active) {
    ctx.strokeStyle = ch.color;
    ctx.lineWidth = 2.1;
    ctx.beginPath();
    for (let i = 0; i < xs.length; i++) {
      const px = pad.l + ((xs[i] - xMin) / Math.max(1e-12, xMax - xMin)) * pw;
      const py = pad.t + ((yMax - ch.values[i]) / (yMax - yMin)) * ph;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }
    ctx.stroke();
  }
}

/* ==================== 5. MONTE CARLO ENVELOPE & HISTOGRAM ==================== */
function drawMcEnvelope(canvas, mc) {
  const { ctx, w, h } = setupCanvas(canvas);
  const env = mc ? mc.envelope : null;
  if (!mc || !env || !env.x || env.x.length < 2) {
    ctx.fillStyle = "#070b12";
    ctx.fillRect(0, 0, w, h);
    ctx.fillStyle = "#64748b";
    ctx.font = "13px Inter, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Click 'Run Parallel C++ Monte Carlo' to generate tolerance envelopes.", w / 2, h / 2);
    return;
  }

  const xLog = (mc.mode === "ac");
  const xs = env.x;
  const xMin = xs[0], xMax = xs[xs.length - 1];
  let yMin = Infinity, yMax = -Infinity;
  for (const v of env.min_band) if (v < yMin) yMin = v;
  for (const v of env.max_band) if (v > yMax) yMax = v;
  if (xLog) yMin = Math.max(yMin - 3, yMax - 75);
  const margin = Math.max(1e-6, (yMax - yMin) * 0.1);
  yMin -= margin; yMax += margin;

  const pad = { l: 68, r: 20, t: 24, b: 28 };
  const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, xMin, xMax, yMin, yMax, {
    xLog,
    xUnit: xLog ? "Hz" : "s",
    yUnit: xLog ? " dB" : "V",
    yRaw: xLog,
    title: `V(${mc.target_node}) — ${mc.runs_succeeded} runs on ${mc.threads_used} CPU threads`
  });

  const logMin = xLog ? Math.log10(xMin) : 0;
  const logSpan = xLog ? (Math.log10(xMax) - logMin) : 1;
  const mapX = (xv) => xLog
    ? pad.l + ((Math.log10(xv) - logMin) / logSpan) * pw
    : pad.l + ((xv - xMin) / Math.max(1e-18, xMax - xMin)) * pw;
  const mapY = (yv) => pad.t + ((yMax - yv) / (yMax - yMin)) * ph;

  ctx.save();
  ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();

  // Min-Max shaded band
  ctx.fillStyle = "rgba(167, 139, 250, 0.14)";
  ctx.beginPath();
  for (let i = 0; i < xs.length; i++) {
    const px = mapX(xs[i]), py = mapY(env.max_band[i]);
    if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
  }
  for (let i = xs.length - 1; i >= 0; i--) ctx.lineTo(mapX(xs[i]), mapY(env.min_band[i]));
  ctx.closePath();
  ctx.fill();

  // +-1sigma shaded band
  ctx.fillStyle = "rgba(56, 189, 248, 0.22)";
  ctx.beginPath();
  for (let i = 0; i < xs.length; i++) {
    const px = mapX(xs[i]), py = mapY(env.plus1sigma[i]);
    if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
  }
  for (let i = xs.length - 1; i >= 0; i--) ctx.lineTo(mapX(xs[i]), mapY(env.minus1sigma[i]));
  ctx.closePath();
  ctx.fill();

  // Individual ghost traces
  ctx.strokeStyle = "rgba(148, 163, 184, 0.22)";
  ctx.lineWidth = 0.8;
  for (const tr of env.ghost_traces) {
    ctx.beginPath();
    for (let i = 0; i < xs.length; i++) {
      const px = mapX(xs[i]), py = mapY(tr[i]);
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }
    ctx.stroke();
  }

  // Bold nominal trace
  ctx.strokeStyle = "#fbbf24";
  ctx.lineWidth = 2.2;
  ctx.beginPath();
  for (let i = 0; i < xs.length; i++) {
    const px = mapX(xs[i]), py = mapY(env.nominal[i]);
    if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
  }
  ctx.stroke();
  ctx.restore();
}

function drawMcHistogram(canvas, metric, specPct) {
  const { ctx, w, h } = setupCanvas(canvas);
  if (!metric || !metric.histogram || !metric.histogram.length) {
    ctx.fillStyle = "#070b12";
    ctx.fillRect(0, 0, w, h);
    return;
  }

  const bins = metric.histogram;
  const xMin = bins[0].lo, xMax = bins[bins.length - 1].hi;
  let yMax = 1;
  for (const b of bins) if (b.count > yMax) yMax = b.count;
  yMax = Math.ceil(yMax * 1.18);

  const pad = { l: 48, r: 20, t: 24, b: 30 };
  const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, xMin, xMax, 0, yMax, {
    xUnit: metric.unit, yUnit: "", yRaw: true, ny: 4, nx: 5,
    title: `${metric.name} (Nominal: ${fmtEng(metric.nominal, metric.unit, 4)})`
  });

  const specLo = metric.nominal * (1 - specPct / 100);
  const specHi = metric.nominal * (1 + specPct / 100);

  for (const b of bins) {
    const mid = 0.5 * (b.lo + b.hi);
    const inSpec = (mid >= Math.min(specLo, specHi) && mid <= Math.max(specLo, specHi));
    const x0 = pad.l + ((b.lo - xMin) / Math.max(1e-18, xMax - xMin)) * pw;
    const x1 = pad.l + ((b.hi - xMin) / Math.max(1e-18, xMax - xMin)) * pw;
    const bh = (b.count / yMax) * ph;
    ctx.fillStyle = inSpec ? "rgba(52, 211, 153, 0.72)" : "rgba(251, 113, 133, 0.72)";
    ctx.fillRect(x0 + 1.5, pad.t + ph - bh, Math.max(2, x1 - x0 - 3), bh);
  }

  // Nominal marker
  const nx = pad.l + ((metric.nominal - xMin) / Math.max(1e-18, xMax - xMin)) * pw;
  ctx.strokeStyle = "#fbbf24";
  ctx.lineWidth = 2;
  ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(nx, pad.t); ctx.lineTo(nx, pad.t + ph); ctx.stroke();
  ctx.setLineDash([]);
}

/* ==================== 6. BENCHMARK SCALING CHART ==================== */
function drawBenchmarkChart(canvas, pts) {
  const { ctx, w, h } = setupCanvas(canvas);
  if (!pts || !pts.length) {
    ctx.fillStyle = "#070b12";
    ctx.fillRect(0, 0, w, h);
    ctx.fillStyle = "#64748b";
    ctx.font = "13px Inter, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Click 'Run Live CPU Benchmark' to chart Sparse LU vs Dense LU.", w / 2, h / 2);
    return;
  }

  const xMin = pts[0].nodes, xMax = pts[pts.length - 1].nodes;
  let yMax = 0.1;
  for (const p of pts) yMax = Math.max(yMax, p.dense_ms, p.sparse_ms);
  yMax *= 1.15;

  const pad = { l: 64, r: 22, t: 28, b: 30 };
  const { pw, ph } = drawGridAndAxes(ctx, pad, w, h, xMin, xMax, 0, yMax, {
    xUnit: " N", yUnit: " ms", yRaw: true, ny: 5, nx: 5,
    title: "Dense LU O(N³) [Amber]  vs  Sparse LU O(N^1.4) [Cyan]"
  });

  const drawSeries = (getter, color) => {
    ctx.strokeStyle = color;
    ctx.lineWidth = 2.4;
    ctx.beginPath();
    pts.forEach((p, i) => {
      const px = pad.l + ((p.nodes - xMin) / Math.max(1, xMax - xMin)) * pw;
      const py = pad.t + ((yMax - getter(p)) / yMax) * ph;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.stroke();
    pts.forEach((p) => {
      const px = pad.l + ((p.nodes - xMin) / Math.max(1, xMax - xMin)) * pw;
      const py = pad.t + ((yMax - getter(p)) / yMax) * ph;
      ctx.fillStyle = color;
      ctx.beginPath(); ctx.arc(px, py, 4, 0, Math.PI * 2); ctx.fill();
    });
  };

  drawSeries(p => p.dense_ms, "#fbbf24");
  drawSeries(p => p.sparse_ms, "#38bdf8");
}

/* ==================== 7. SVG CIRCUIT TOPOLOGY GRAPH ==================== */
function renderTopologyGraph(container, topology, opResult) {
  if (!topology || !topology.nodes) {
    container.innerHTML = `<div class="empty-note" style="padding:12px">Simulate a circuit to visualize its netlist graph.</div>`;
    return;
  }
  // Filter top-level nodes (collapse deep subckt internals into clean overview if >16 nodes)
  let nodes = topology.nodes.filter(n => !n.includes(":"));
  if (nodes.length < 2) nodes = topology.nodes.slice(0, 14);
  if (nodes.length > 14) nodes = nodes.slice(0, 14);

  const W = 345, H = 175;
  const cx = W / 2, cy = H / 2 + 4;
  const rx = 128, ry = 60;

  const pos = {};
  nodes.forEach((n, idx) => {
    if (n === "0") {
      pos[n] = { x: cx, y: H - 22 };
    } else {
      const nonGnd = nodes.filter(x => x !== "0");
      const k = nonGnd.indexOf(n);
      const ang = Math.PI + (Math.PI * (k + 0.5)) / Math.max(1, nonGnd.length);
      pos[n] = { x: cx + rx * Math.cos(ang), y: cy - 8 + ry * Math.sin(ang) * 1.15 };
    }
  });

  const typeColors = {
    R: "#fbbf24", C: "#38bdf8", L: "#a78bfa", V: "#60a5fa", I: "#60a5fa",
    D: "#34d399", Q: "#f472b6", M: "#fb7185", S: "#2dd4bf", E: "#818cf8"
  };

  let edgesSvg = "";
  const seenPairs = {};
  for (const comp of topology.components) {
    if (comp.name.includes(":") || comp.nodes.length < 2) continue;
    const n1 = comp.nodes[0], n2 = comp.nodes[1];
    if (!pos[n1] || !pos[n2] || n1 === n2) continue;
    const pairKey = [n1, n2].sort().join("|");
    const count = seenPairs[pairKey] || 0;
    seenPairs[pairKey] = count + 1;

    const p1 = pos[n1], p2 = pos[n2];
    const mx = (p1.x + p2.x) / 2, my = (p1.y + p2.y) / 2;
    const dx = p2.x - p1.x, dy = p2.y - p1.y;
    const len = Math.hypot(dx, dy) || 1;
    const bend = (count % 2 === 0 ? 1 : -1) * Math.ceil(count / 2) * 18;
    const qx = mx - (dy / len) * bend;
    const qy = my + (dx / len) * bend;
    const col = typeColors[comp.type] || "#94a3b8";

    edgesSvg += `<path d="M ${p1.x.toFixed(1)} ${p1.y.toFixed(1)} Q ${qx.toFixed(1)} ${qy.toFixed(1)} ${p2.x.toFixed(1)} ${p2.y.toFixed(1)}" fill="none" stroke="${col}" stroke-width="1.5" stroke-opacity="0.82"/>`;
    edgesSvg += `<text x="${qx.toFixed(1)}" y="${(qy - 3).toFixed(1)}" fill="${col}" font-size="9" font-family="JetBrains Mono, monospace" text-anchor="middle">${comp.name}</text>`;
  }

  let nodesSvg = "";
  const opV = (opResult && opResult.node_voltages) ? opResult.node_voltages : {};
  for (const n of nodes) {
    const p = pos[n];
    const isGnd = (n === "0");
    const vText = isGnd ? "0V" : (opV[n] !== undefined ? `${opV[n].toFixed(2)}V` : "");
    nodesSvg += `<g>
      <circle cx="${p.x.toFixed(1)}" cy="${p.y.toFixed(1)}" r="${isGnd ? 11 : 10}" fill="${isGnd ? "#1e293b" : "#0f172a"}" stroke="${isGnd ? "#64748b" : "#38bdf8"}" stroke-width="1.6"/>
      <text x="${p.x.toFixed(1)}" y="${(p.y + 3).toFixed(1)}" fill="#e2e8f0" font-size="9" font-weight="700" font-family="JetBrains Mono, monospace" text-anchor="middle">${isGnd ? "GND" : n.slice(0, 5)}</text>
      ${vText && !isGnd ? `<text x="${p.x.toFixed(1)}" y="${(p.y - 13).toFixed(1)}" fill="#34d399" font-size="8.5" font-family="JetBrains Mono, monospace" text-anchor="middle">${vText}</text>` : ""}
    </g>`;
  }

  container.innerHTML = `<svg viewBox="0 0 ${W} ${H}" preserveAspectRatio="xMidYMid meet">${edgesSvg}${nodesSvg}</svg>`;
}
