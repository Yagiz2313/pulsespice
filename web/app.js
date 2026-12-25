/* PulseSPICE Studio Main Controller */

const state = {
  presets: [],
  currentPreset: null,
  lastSim: null,
  lastMc: null,
  lastBench: null,
  paramDefaults: {},
  paramValues: {},
  scopeChannels: [],
  bodeChannels: [],
  dcChannels: [],
  activeFftNode: null,
  activeTab: "scope",
  sliderDebounce: null,
};

const $ = (id) => document.getElementById(id);
let scopePlot = null;

function setStatus(text, kind = "ok") {
  const pill = $("statusPill");
  pill.textContent = text;
  pill.className = "status-pill" + (kind === "busy" ? " busy" : kind === "err" ? " err" : "");
}

function showError(msg) {
  const b = $("errorBanner");
  if (!msg) { b.classList.add("hidden"); b.textContent = ""; return; }
  b.textContent = "Simulation Error: " + msg;
  b.classList.remove("hidden");
}

function switchTab(tabName) {
  state.activeTab = tabName;
  document.querySelectorAll(".tab").forEach(btn => {
    btn.classList.toggle("active", btn.dataset.tab === tabName);
  });
  document.querySelectorAll(".tab-pane").forEach(p => {
    p.classList.toggle("active", p.id === "tab-" + tabName);
  });
  requestAnimationFrame(() => redrawActiveTab());
}

function redrawActiveTab() {
  if (state.activeTab === "scope" && scopePlot) scopePlot.draw();
  else if (state.activeTab === "bode" && state.lastSim && state.lastSim.ac) {
    drawBodePlots($("bodeMagCanvas"), $("bodePhaseCanvas"),
      state.lastSim.ac, state.bodeChannels, $("toggleGroupDelay").checked);
  } else if (state.activeTab === "fft") {
    const sp = state.lastSim?.tran?.spectra?.[state.activeFftNode];
    drawFftPlot($("fftCanvas"), sp);
  } else if (state.activeTab === "dcop" && state.lastSim?.dc) {
    drawDcPlot($("dcCanvas"), state.lastSim.dc, state.dcChannels);
  } else if (state.activeTab === "mc" && state.lastMc) {
    drawMcEnvelope($("mcEnvCanvas"), state.lastMc);
    if (state.lastMc.metrics?.length) {
      drawMcHistogram($("mcHistCanvas"), state.lastMc.metrics[0], parseFloat($("mcSpecPct").value) || 5);
    }
  } else if (state.activeTab === "bench" && state.lastBench) {
    drawBenchmarkChart($("benchCanvas"), state.lastBench.points);
  }
}

/* ==================== PRESETS & LIVE PARAM SLIDERS ==================== */
async function loadPresets() {
  const resp = await fetch("/api/presets");
  const data = await resp.json();
  state.presets = data.presets || [];

  const sel = $("presetSelect");
  sel.innerHTML = "";
  const byCat = {};
  for (const p of state.presets) {
    if (!byCat[p.category]) byCat[p.category] = [];
    byCat[p.category].push(p);
  }
  for (const [cat, items] of Object.entries(byCat)) {
    const grp = document.createElement("optgroup");
    grp.label = cat;
    for (const p of items) {
      const opt = document.createElement("option");
      opt.value = p.id;
      opt.textContent = `${p.title} [${p.tag}]`;
      grp.appendChild(opt);
    }
    sel.appendChild(grp);
  }

  // Default to Buck or Sallen-Key or first preset
  const preferred = state.presets.find(p => p.id.startsWith("07_")) || state.presets[0];
  if (preferred) {
    sel.value = preferred.id;
    selectPreset(preferred.id, true);
  }
}

function selectPreset(id, autoRun = true) {
  const p = state.presets.find(x => x.id === id);
  if (!p) return;
  state.currentPreset = p;
  state.paramValues = {};
  state.paramDefaults = {};
  $("netlistEditor").value = p.netlist;
  $("presetDesc").textContent = p.description;
  if (autoRun) runSimulation(true);
}

function buildParamSliders(topology) {
  const wrap = $("paramSliders");
  const params = topology?.params || [];
  if (!params.length) {
    wrap.innerHTML = `<div class="empty-note">Add <code>.param R1=10k</code> in your netlist for real-time interactive sliders.</div>`;
    return;
  }

  // Only rebuild DOM if parameter names changed
  const existingKeys = Object.keys(state.paramDefaults);
  const newKeys = params.map(p => p.name);
  const same = existingKeys.length === newKeys.length && newKeys.every(k => k in state.paramDefaults);
  if (same && wrap.querySelector(".param-row")) {
    // Just update readouts
    for (const p of params) {
      const span = wrap.querySelector(`[data-pval="${p.name}"]`);
      if (span) span.textContent = fmtEng(state.paramValues[p.name] ?? p.value, "", 4);
    }
    return;
  }

  state.paramDefaults = {};
  state.paramValues = {};
  wrap.innerHTML = "";

  for (const p of params) {
    state.paramDefaults[p.name] = p.value;
    state.paramValues[p.name] = p.value;

    // Logarithmic range [0.2x .. 3.5x] for positive values, or [0.05 .. 0.95] for duty/coupling
    let minV, maxV, isLog = false;
    const nm = p.name.toLowerCase();
    if (nm.includes("duty")) {
      minV = 0.1; maxV = 0.9;
    } else if (nm.includes("coupling") || nm === "k") {
      minV = 0.5; maxV = 0.999;
    } else if (p.value > 0) {
      minV = p.value * 0.2;
      maxV = p.value * 3.5;
      isLog = true;
    } else {
      minV = p.value - 5; maxV = p.value + 5;
    }

    const row = document.createElement("div");
    row.className = "param-row";
    row.innerHTML = `
      <div class="param-row-top">
        <span class="param-name">${p.name}</span>
        <span class="param-val" data-pval="${p.name}">${fmtEng(p.value, "", 4)}</span>
      </div>
      <input type="range" min="0" max="1000" value="${isLog
        ? Math.round((Math.log(p.value / minV) / Math.log(maxV / minV)) * 1000)
        : Math.round(((p.value - minV) / (maxV - minV)) * 1000)}" />
    `;

    const slider = row.querySelector("input");
    const valEl = row.querySelector(".param-val");
    slider.addEventListener("input", () => {
      const frac = parseFloat(slider.value) / 1000;
      const v = isLog ? minV * Math.pow(maxV / minV, frac) : minV + frac * (maxV - minV);
      state.paramValues[p.name] = v;
      valEl.textContent = fmtEng(v, "", 4);
      clearTimeout(state.sliderDebounce);
      state.sliderDebounce = setTimeout(() => runSimulation(false), 75);
    });
    wrap.appendChild(row);
  }
}

/* ==================== SIMULATION DRIVER ==================== */
async function runSimulation(resetView = true) {
  showError("");
  setStatus("Solving in C++14...", "busy");
  $("btnSimulate").disabled = true;

  try {
    const payload = {
      netlist: $("netlistEditor").value,
      params: state.paramValues,
      method: $("methodSelect").value,
      adaptive: $("adaptiveToggle").checked,
      solver: $("solverSelect").value,
    };

    const resp = await fetch("/api/simulate", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const data = await resp.json();
    if (!resp.ok || !data.ok) {
      throw new Error(data.error || "Unknown simulation failure");
    }

    state.lastSim = data;
    buildParamSliders(data.topology);
    updateTopologyAndDots(data);
    populateScope(data, resetView);
    populateBode(data);
    populateFft(data);
    populateDcOp(data);
    populateSolverDiagnostics(data);
    populateMcNodeDropdown(data.topology);

    // Pick best tab automatically on fresh preset load if current tab has no data
    if (resetView) {
      if (state.activeTab === "scope" && !data.tran) {
        if (data.ac) switchTab("bode");
        else if (data.dc) switchTab("dcop");
      } else if (state.activeTab === "bode" && !data.ac && data.tran) {
        switchTab("scope");
      }
    }

    const totalMs = (data.op?.stats?.solve_time_ms || 0) +
                    (data.dc?.stats?.solve_time_ms || 0) +
                    (data.ac?.stats?.solve_time_ms || 0) +
                    (data.tran?.stats?.solve_time_ms || 0);
    const steps = data.tran?.stats?.accepted_steps;
    const solverTag = (data.tran?.stats?.used_sparse || data.ac?.stats?.used_sparse) ? "Sparse LU" : "Dense LU";
    setStatus(`${totalMs.toFixed(1)} ms${steps ? ` · ${steps} steps` : ""} · ${solverTag}`, "ok");
    redrawActiveTab();
  } catch (err) {
    showError(err.message);
    setStatus("Error", "err");
  } finally {
    $("btnSimulate").disabled = false;
  }
}

function updateTopologyAndDots(data) {
  $("dotTran").classList.toggle("ready", !!(data.tran && data.tran.converged));
  $("dotAc").classList.toggle("ready", !!(data.ac && data.ac.converged));
  $("dotFft").classList.toggle("ready", !!(data.tran && Object.keys(data.tran.spectra || {}).length));
  $("dotDc").classList.toggle("ready", !!(data.dc || data.op));

  const t = data.topology;
  $("topoBadge").textContent = `${t.num_nodes}N · ${t.components.length}E · MNA ${t.mna_size}×${t.mna_size}`;
  renderTopologyGraph($("topologyContainer"), t, data.op);
}

function pickDefaultVisibleNodes(nodeKeys) {
  const top = nodeKeys.filter(k => !k.includes(":"));
  const preferred = top.filter(k => ["out", "vout", "vout_p", "sec", "in", "sw", "coll"].includes(k));
  if (preferred.length >= 1) return new Set(preferred.slice(0, 3));
  return new Set(top.slice(0, 3));
}

function buildChannelPills(container, channels, onToggle) {
  container.innerHTML = "";
  channels.forEach((ch) => {
    const pill = document.createElement("button");
    pill.type = "button";
    pill.className = "ch-pill" + (ch.visible ? " on" : "");
    pill.innerHTML = `<span class="ch-swatch" style="background:${ch.color}"></span>${ch.label}`;
    pill.addEventListener("click", () => {
      ch.visible = !ch.visible;
      pill.classList.toggle("on", ch.visible);
      onToggle();
    });
    container.appendChild(pill);
  });
}

function populateScope(data, resetView) {
  const tran = data.tran;
  if (!tran || !tran.converged) {
    state.scopeChannels = [];
    $("scopeChannels").innerHTML = "";
    $("scopeMetrics").innerHTML = "";
    scopePlot.setData(null, [], true);
    return;
  }

  const prevVis = new Map(state.scopeChannels.map(c => [c.key, c.visible]));
  const nodeKeys = Object.keys(tran.node_voltages).filter(k => !k.includes(":"));
  const defaultVis = pickDefaultVisibleNodes(nodeKeys);

  const channels = [];
  let ci = 0;
  for (const k of nodeKeys) {
    channels.push({
      key: "V:" + k,
      node: k,
      label: `V(${k})`,
      values: tran.node_voltages[k],
      color: TRACE_COLORS[ci++ % TRACE_COLORS.length],
      isCurrent: false,
      visible: (!resetView && prevVis.has("V:" + k)) ? prevVis.get("V:" + k) : defaultVis.has(k),
    });
  }
  for (const [k, vals] of Object.entries(tran.branch_currents || {})) {
    if (k.includes(":")) continue;
    channels.push({
      key: "I:" + k,
      node: k,
      label: k,
      values: vals,
      color: TRACE_COLORS[ci++ % TRACE_COLORS.length],
      isCurrent: true,
      visible: (!resetView && prevVis.has("I:" + k)) ? prevVis.get("I:" + k) : false,
    });
  }

  state.scopeChannels = channels;
  buildChannelPills($("scopeChannels"), channels, () => {
    scopePlot.draw();
    renderScopeMetrics();
  });
  scopePlot.setData(tran, channels, resetView);
  renderScopeMetrics();
}

function renderScopeMetrics() {
  const wrap = $("scopeMetrics");
  const tran = state.lastSim?.tran;
  const primary = state.scopeChannels.find(c => c.visible && !c.isCurrent) || state.scopeChannels[0];
  if (!tran || !primary || !tran.metrics || !tran.metrics[primary.node]) {
    wrap.innerHTML = "";
    return;
  }
  const m = tran.metrics[primary.node];
  const cards = [
    ["Channel", primary.label, `Steps: ${tran.stats.accepted_steps} acc / ${tran.stats.rejected_steps} rej`],
    ["Vmin / Vmax", `${fmtEng(m.min_v, "V", 3)} / ${fmtEng(m.max_v, "V", 3)}`, `Vpp: ${fmtEng(m.vpp, "V", 3)}`],
    ["RMS / Mean", fmtEng(m.rms_v, "V", 4), `Mean: ${fmtEng(m.mean_v, "V", 3)}`],
    ["Steady State (30%)", fmtEng(m.steady_mean_v, "V", 4), `Ripple: ${fmtEng(m.steady_ripple_vpp, "V", 3)}`],
    ["Rise Time (10-90%)", m.rise_time_s ? fmtEng(m.rise_time_s, "s", 3) : "—", `Overshoot: ${m.overshoot_pct.toFixed(1)}%`],
  ];
  wrap.innerHTML = cards.map(([l, v, s]) => `
    <div class="metric-card">
      <div class="metric-label">${l}</div>
      <div class="metric-val">${v}</div>
      <div class="metric-sub">${s}</div>
    </div>
  `).join("");
}

function populateBode(data) {
  const ac = data.ac;
  if (!ac || !ac.converged) {
    state.bodeChannels = [];
    $("bodeChannels").innerHTML = "";
    $("bodeMetrics").innerHTML = "";
    return;
  }
  const keys = Object.keys(ac.node_traces).filter(k => !k.includes(":"));
  const preferred = keys.find(k => ["out", "vout", "vout_p", "sec"].includes(k)) || keys[keys.length - 1];
  const channels = keys.map((k, idx) => ({
    key: k,
    label: `V(${k})`,
    trace: ac.node_traces[k],
    metrics: ac.metrics?.[k],
    color: TRACE_COLORS[idx % TRACE_COLORS.length],
    visible: k === preferred,
  }));
  state.bodeChannels = channels;
  buildChannelPills($("bodeChannels"), channels, () => {
    drawBodePlots($("bodeMagCanvas"), $("bodePhaseCanvas"), ac, channels, $("toggleGroupDelay").checked);
    renderBodeMetrics();
  });
  renderBodeMetrics();
}

function renderBodeMetrics() {
  const wrap = $("bodeMetrics");
  const primary = state.bodeChannels.find(c => c.visible);
  if (!primary || !primary.metrics) { wrap.innerHTML = ""; return; }
  const m = primary.metrics;
  const cards = [
    ["Output Node", primary.label, `${state.lastSim.ac.frequencies.length} freq points`],
    ["DC / Low-Freq Gain", `${m.dc_gain_db.toFixed(2)} dB`, `Linear: ${Math.pow(10, m.dc_gain_db / 20).toFixed(2)}×`],
    ["Peak Response", `${m.peak_db.toFixed(2)} dB`, `@ ${fmtEng(m.peak_freq_hz, "Hz", 4)}`],
    ["-3 dB Cutoff", m.cutoff_3db_hz ? fmtEng(m.cutoff_3db_hz, "Hz", 4) : "—", "Log-interpolated"],
    ["Unity Gain / PM", m.unity_gain_hz ? fmtEng(m.unity_gain_hz, "Hz", 3) : "—",
      m.phase_margin_deg !== null ? `PM: ${m.phase_margin_deg.toFixed(1)}°` : "N/A"],
  ];
  wrap.innerHTML = cards.map(([l, v, s]) => `
    <div class="metric-card">
      <div class="metric-label">${l}</div>
      <div class="metric-val">${v}</div>
      <div class="metric-sub">${s}</div>
    </div>
  `).join("");
}

function populateFft(data) {
  const spectra = data.tran?.spectra || {};
  const keys = Object.keys(spectra);
  const bar = $("fftChannels");
  bar.innerHTML = "";
  if (!keys.length) {
    state.activeFftNode = null;
    $("fftMetrics").innerHTML = "";
    return;
  }
  if (!state.activeFftNode || !spectra[state.activeFftNode]) {
    state.activeFftNode = keys.find(k => ["out", "vout", "vout_p", "sec"].includes(k)) || keys[0];
  }
  keys.forEach((k, idx) => {
    const pill = document.createElement("button");
    pill.type = "button";
    pill.className = "ch-pill" + (k === state.activeFftNode ? " on" : "");
    pill.innerHTML = `<span class="ch-swatch" style="background:${TRACE_COLORS[idx % TRACE_COLORS.length]}"></span>V(${k})`;
    pill.addEventListener("click", () => {
      state.activeFftNode = k;
      populateFft(data);
      drawFftPlot($("fftCanvas"), spectra[k]);
    });
    bar.appendChild(pill);
  });

  const sp = spectra[state.activeFftNode];
  $("fftMeta").textContent = `N=${sp.fft_size} · Fs=${fmtEng(sp.sample_rate_hz, "Hz", 3)} · Hann Window`;
  const cards = [
    ["Fundamental f₁", fmtEng(sp.fundamental_hz, "Hz", 4), `Peak: ${fmtEng(sp.fundamental_vpeak, "V", 3)}`],
    ["THD (%)", `${sp.thd_pct.toFixed(3)} %`, `${sp.thd_db.toFixed(2)} dB`],
    ["SNR", `${sp.snr_db.toFixed(2)} dB`, "Signal-to-Noise"],
    ["SINAD", `${sp.sinad_db.toFixed(2)} dB`, `ENOB: ${sp.enob.toFixed(2)} bits`],
  ];
  $("fftMetrics").innerHTML = cards.map(([l, v, s]) => `
    <div class="metric-card">
      <div class="metric-label">${l}</div>
      <div class="metric-val">${v}</div>
      <div class="metric-sub">${s}</div>
    </div>
  `).join("");
}

function populateDcOp(data) {
  const dcCard = $("dcSweepCard");
  if (data.dc && data.dc.converged) {
    dcCard.classList.remove("hidden");
    const keys = Object.keys(data.dc.node_voltages).filter(k => !k.includes(":"));
    state.dcChannels = keys.map((k, idx) => ({
      key: k, label: `V(${k})`, values: data.dc.node_voltages[k],
      color: TRACE_COLORS[idx % TRACE_COLORS.length], isCurrent: false,
      visible: k === "out" || k === "vout" || keys.length <= 2
    }));
    buildChannelPills($("dcChannels"), state.dcChannels, () => {
      drawDcPlot($("dcCanvas"), data.dc, state.dcChannels);
    });
  } else {
    dcCard.classList.add("hidden");
    state.dcChannels = [];
  }

  const op = data.op;
  if (!op || !op.converged) {
    $("opNodeTable").innerHTML = `<div class="empty-note">DC Operating Point unavailable.</div>`;
    $("opDeviceTable").innerHTML = "";
    return;
  }

  let nodeRows = "";
  for (const [n, v] of Object.entries(op.node_voltages)) {
    if (n.includes(":")) continue;
    nodeRows += `<tr><td>V(${n})</td><td>${v.toFixed(6)} V</td></tr>`;
  }
  for (const [b, c] of Object.entries(op.branch_currents)) {
    if (b.includes(":")) continue;
    nodeRows += `<tr><td>${b}</td><td>${fmtEng(c, "A", 4)}</td></tr>`;
  }
  $("opNodeTable").innerHTML = `
    <table class="data-table">
      <thead><tr><th>Signal</th><th>DC Value</th></tr></thead>
      <tbody>${nodeRows}</tbody>
    </table>`;

  let devRows = "";
  for (const d of (op.devices || [])) {
    if (d.name.includes(":")) continue;
    const regCls = d.region.includes("Off") || d.region.includes("Cutoff") ? "off"
      : d.region.includes("Sat") ? "sat" : "";
    devRows += `<tr>
      <td>${d.name}</td>
      <td>${d.type}</td>
      <td>${fmtEng(d.voltage, "V", 3)}</td>
      <td>${fmtEng(d.current, "A", 3)}</td>
      <td>${fmtEng(d.power_w, "W", 3)}</td>
      <td><span class="region-tag ${regCls}">${d.region}</span></td>
    </tr>`;
  }
  $("opDeviceTable").innerHTML = `
    <table class="data-table">
      <thead><tr><th>Device</th><th>Type</th><th>V</th><th>I</th><th>Power</th><th>Region</th></tr></thead>
      <tbody>${devRows}</tbody>
    </table>
    <div style="margin-top:8px;font-family:var(--font-mono);font-size:11.5px;color:#34d399">
      Total Circuit DC Dissipation: <b>${fmtEng(op.total_power_w, "W", 4)}</b> · Path: ${op.stats.convergence_path}
    </div>`;
}

function populateSolverDiagnostics(data) {
  const st = data.tran?.stats || data.ac?.stats || data.dc?.stats || data.op?.stats;
  if (!st) return;
  const cards = [
    ["MNA Matrix", `${st.mna_size} × ${st.mna_size}`, st.used_sparse ? "Sparse LU Active" : "Dense LU Active"],
    ["Sparsity / Fill-in", `${st.matrix_nnz} NNZ`, `Fill-in: ${st.fill_in_pct.toFixed(1)}%`],
    ["LU Factorizations", `${st.total_lu_solves}`, `NR Iters: ${st.total_nr_iters}`],
    ["LTE Timesteps", `${st.accepted_steps} acc`, `${st.rejected_steps} rejected`],
    ["KCL Residual", st.max_kcl_residual ? st.max_kcl_residual.toExponential(2) : "< 1e-14", `Path: ${st.convergence_path}`],
    ["Wall Time", `${st.solve_time_ms.toFixed(2)} ms`, "Native C++14 -O3"],
  ];
  $("solverDiagCards").innerHTML = cards.map(([l, v, s]) => `
    <div class="metric-card">
      <div class="metric-label">${l}</div>
      <div class="metric-val">${v}</div>
      <div class="metric-sub">${s}</div>
    </div>
  `).join("");
}

function populateMcNodeDropdown(topology) {
  const sel = $("mcNode");
  const prev = sel.value;
  sel.innerHTML = `<option value="">Auto Output</option>`;
  for (const n of (topology?.nodes || [])) {
    if (n === "0" || n.includes(":")) continue;
    const opt = document.createElement("option");
    opt.value = n;
    opt.textContent = `V(${n})`;
    sel.appendChild(opt);
  }
  if ([...sel.options].some(o => o.value === prev)) sel.value = prev;
}

/* ==================== MONTE CARLO RUNNER ==================== */
async function runMonteCarloUi() {
  switchTab("mc");
  showError("");
  setStatus("Running Multi-Threaded C++ MC...", "busy");
  $("btnMonteCarlo").disabled = true;
  $("btnRunMcPanel").disabled = true;

  try {
    const resp = await fetch("/api/montecarlo", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        netlist: $("netlistEditor").value,
        params: state.paramValues,
        runs: parseInt($("mcRuns").value, 10) || 100,
        mode: $("mcMode").value,
        node: $("mcNode").value,
        dist: $("mcDist").value,
      }),
    });
    const mc = await resp.json();
    if (!resp.ok || !mc.ok) throw new Error(mc.error || "Monte Carlo failed");

    state.lastMc = mc;
    renderMcResults(mc);
    setStatus(`MC: ${mc.runs_succeeded} runs in ${mc.elapsed_ms.toFixed(0)} ms (${mc.threads_used} threads)`, "ok");
  } catch (err) {
    showError(err.message);
    setStatus("MC Error", "err");
  } finally {
    $("btnMonteCarlo").disabled = false;
    $("btnRunMcPanel").disabled = false;
  }
}

function renderMcResults(mc) {
  const specPct = parseFloat($("mcSpecPct").value) || 5;
  const primary = mc.metrics?.[0];
  let yieldStr = "—";
  if (primary && primary.samples?.length) {
    const lo = Math.min(primary.nominal * (1 - specPct / 100), primary.nominal * (1 + specPct / 100));
    const hi = Math.max(primary.nominal * (1 - specPct / 100), primary.nominal * (1 + specPct / 100));
    const pass = primary.samples.filter(v => v >= lo && v <= hi).length;
    yieldStr = `${((pass / primary.samples.length) * 100).toFixed(1)}% (${pass}/${primary.samples.length})`;
  }

  const cards = [
    ["Parallel Throughput", `${mc.runs_succeeded} runs`, `${mc.elapsed_ms.toFixed(1)} ms · ${mc.threads_used} threads`],
    ["Target Metric", primary ? primary.name : "—", primary ? `Nom: ${fmtEng(primary.nominal, primary.unit, 4)}` : ""],
    ["Mean ± 1σ", primary ? fmtEng(primary.mean, primary.unit, 4) : "—", primary ? `σ = ${fmtEng(primary.stddev, primary.unit, 3)}` : ""],
    ["P5 — P95 Spread", primary ? `${fmtEng(primary.p5, primary.unit, 3)}` : "—", primary ? `to ${fmtEng(primary.p95, primary.unit, 3)}` : ""],
    [`Yield (±${specPct}% Spec)`, yieldStr, "Manufacturing Pass Rate"],
  ];
  $("mcSummaryStrip").innerHTML = cards.map(([l, v, s]) => `
    <div class="metric-card">
      <div class="metric-label">${l}</div>
      <div class="metric-val">${v}</div>
      <div class="metric-sub">${s}</div>
    </div>
  `).join("");

  if (primary) {
    $("mcHistTitle").textContent = `${primary.name} Distribution (Green = within ±${specPct}% spec)`;
  }
  drawMcEnvelope($("mcEnvCanvas"), mc);
  if (primary) drawMcHistogram($("mcHistCanvas"), primary, specPct);
}

/* ==================== LIVE CPU BENCHMARK ==================== */
async function runBenchmarkUi() {
  switchTab("bench");
  setStatus("Benchmarking Sparse vs Dense LU...", "busy");
  $("btnRunBench").disabled = true;

  try {
    const resp = await fetch("/api/benchmark", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ nodes: [32, 64, 128, 256, 400, 600, 800] }),
    });
    const data = await resp.json();
    state.lastBench = data;
    drawBenchmarkChart($("benchCanvas"), data.points);

    const rows = data.points.map(p => `
      <tr>
        <td>${p.nodes}</td>
        <td>${p.nnz}</td>
        <td>${p.sparse_factor_nnz}</td>
        <td>${p.dense_ms.toFixed(3)} ms</td>
        <td>${p.sparse_ms.toFixed(3)} ms</td>
        <td style="color:${p.speedup >= 1 ? "#34d399" : "#fbbf24"};font-weight:700">${p.speedup.toFixed(2)}×</td>
        <td>${p.max_diff.toExponential(1)}</td>
      </tr>
    `).join("");

    $("benchTableWrap").innerHTML = `
      <table class="data-table">
        <thead>
          <tr><th>Nodes (N)</th><th>NNZ</th><th>Factor NNZ</th><th>Dense LU</th><th>Sparse LU</th><th>Speedup</th><th>Max |Δx|</th></tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>`;

    const last = data.points[data.points.length - 1];
    setStatus(`Benchmark done: ${last.speedup.toFixed(2)}× speedup at N=${last.nodes}`, "ok");
  } catch (err) {
    showError(err.message);
    setStatus("Bench Error", "err");
  } finally {
    $("btnRunBench").disabled = false;
  }
}

/* ==================== CSV EXPORT & INIT ==================== */
async function exportCsv() {
  const resp = await fetch("/api/export/csv", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ netlist: $("netlistEditor").value, params: state.paramValues }),
  });
  const blob = await resp.blob();
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = `${(state.currentPreset?.id || "pulsespice").replace(".cir", "")}.csv`;
  a.click();
  URL.revokeObjectURL(url);
}

window.addEventListener("DOMContentLoaded", () => {
  scopePlot = new OscilloscopePlot($("scopeCanvas"), (c) => {
    const dt = c.tB - c.tA;
    const dv = c.vB - c.vA;
    const freq = Math.abs(dt) > 1e-15 ? fmtEng(1 / Math.abs(dt), "Hz", 4) : "∞";
    const slew = Math.abs(dt) > 1e-15 ? fmtEng(dv / dt, `${c.unit}/s`, 3) : "—";
    $("cursorReadout").innerHTML = `
      <span><b>${c.channel}</b></span>
      <span class="cursor-a"><b>A:</b> t=${fmtEng(c.tA, "s", 4)}, ${fmtEng(c.vA, c.unit, 4)}</span>
      <span class="cursor-b"><b>B:</b> t=${fmtEng(c.tB, "s", 4)}, ${fmtEng(c.vB, c.unit, 4)}</span>
      <span class="cursor-d"><b>Δt:</b> ${fmtEng(dt, "s", 4)} (${freq})</span>
      <span class="cursor-d"><b>Δ${c.unit}:</b> ${fmtEng(dv, c.unit, 4)} · <b>d/dt:</b> ${slew}</span>
    `;
  });

  $("presetSelect").addEventListener("change", (e) => selectPreset(e.target.value, true));
  $("methodSelect").addEventListener("change", () => runSimulation(false));
  $("solverSelect").addEventListener("change", () => runSimulation(false));
  $("adaptiveToggle").addEventListener("change", () => runSimulation(false));
  $("btnSimulate").addEventListener("click", () => runSimulation(true));
  $("btnMonteCarlo").addEventListener("click", runMonteCarloUi);
  $("btnRunMcPanel").addEventListener("click", runMonteCarloUi);
  $("btnRunBench").addEventListener("click", runBenchmarkUi);
  $("btnExportCsv").addEventListener("click", exportCsv);

  $("btnResetParams").addEventListener("click", () => {
    state.paramValues = { ...state.paramDefaults };
    state.paramDefaults = {}; // force slider rebuild
    runSimulation(true);
  });

  $("toggleDtOverlay").addEventListener("change", (e) => {
    scopePlot.showDt = e.target.checked;
    scopePlot.draw();
  });
  $("toggleCursors").addEventListener("change", (e) => {
    scopePlot.showCursors = e.target.checked;
    scopePlot.draw();
  });
  $("btnResetZoom").addEventListener("click", () => scopePlot.resetZoom());
  $("toggleGroupDelay").addEventListener("change", () => redrawActiveTab());
  $("mcSpecPct").addEventListener("input", () => { if (state.lastMc) renderMcResults(state.lastMc); });

  $("tabNav").addEventListener("click", (e) => {
    const btn = e.target.closest(".tab");
    if (btn && btn.dataset.tab) switchTab(btn.dataset.tab);
  });

  $("netlistEditor").addEventListener("keydown", (e) => {
    if ((e.ctrlKey || e.metaKey) && e.key === "Enter") {
      e.preventDefault();
      runSimulation(true);
    }
  });

  window.addEventListener("resize", () => redrawActiveTab());
  loadPresets();
});
