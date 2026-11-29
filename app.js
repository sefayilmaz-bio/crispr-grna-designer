/**
 * CRISPRScope — UI Controller, Locus Cleavage Map Canvas & Inspector
 */
(() => {
  const { PRESETS, parseFasta, designGuides } = window.CrisprEngine;

  const state = {
    targetHeader: "",
    targetSeq: "",
    bgHeader: "",
    bgSeq: "",
    guides: [],
    poolSize: 0,
    nuclease: null,
    selectedRank: 1,
    canvasHitboxes: []
  };

  const el = {
    btnLoadSample: document.getElementById("btnLoadSample"),
    presetSelect: document.getElementById("presetSelect"),
    targetInput: document.getElementById("targetInput"),
    bgInput: document.getElementById("bgInput"),
    targetLenBadge: document.getElementById("targetLenBadge"),
    bgLenBadge: document.getElementById("bgLenBadge"),
    nucleaseSelect: document.getElementById("nucleaseSelect"),
    minGcInput: document.getElementById("minGcInput"),
    maxGcInput: document.getElementById("maxGcInput"),
    chkExcludePolyT: document.getElementById("chkExcludePolyT"),
    btnScan: document.getElementById("btnScan"),
    inspRankBadge: document.getElementById("inspRankBadge"),
    inspectorBody: document.getElementById("inspectorBody"),
    kpiTotal: document.getElementById("kpiTotal"),
    kpiStrands: document.getElementById("kpiStrands"),
    kpiBest: document.getElementById("kpiBest"),
    kpiHighQ: document.getElementById("kpiHighQ"),
    kpiPool: document.getElementById("kpiPool"),
    locusCanvas: document.getElementById("locusCanvas"),
    tableCountBadge: document.getElementById("tableCountBadge"),
    grnaTableBody: document.getElementById("grnaTableBody"),
    otCountBadge: document.getElementById("otCountBadge"),
    otTableBody: document.getElementById("otTableBody"),
    btnExportPNG: document.getElementById("btnExportPNG"),
    btnExportCSV: document.getElementById("btnExportCSV"),
    btnExportFASTA: document.getElementById("btnExportFASTA")
  };

  function wrapSeq(s) {
    return (s.match(/.{1,68}/g) || []).join("\n");
  }

  function loadPreset(key) {
    const p = PRESETS[key] || PRESETS.hbb;
    el.targetInput.value = `>${p.targetHeader}\n${wrapSeq(p.targetSeq)}`;
    el.bgInput.value = `>${p.bgHeader}\n${wrapSeq(p.bgSeq)}`;
    runScan();
  }

  function runScan() {
    const tParsed = parseFasta(el.targetInput.value, "Hedef_Lokus");
    const bParsed = parseFasta(el.bgInput.value, "Paralog_Ref");
    state.targetHeader = tParsed.header;
    state.targetSeq = tParsed.sequence;
    state.bgHeader = bParsed.header;
    state.bgSeq = bParsed.sequence;

    el.targetLenBadge.textContent = `${state.targetSeq.length} bp`;
    el.bgLenBadge.textContent = `${state.bgSeq.length} bp`;

    const filters = {
      minGc: Math.max(0, parseFloat(el.minGcInput.value) || 0),
      maxGc: Math.min(100, parseFloat(el.maxGcInput.value) || 100),
      excludePolyT: el.chkExcludePolyT.checked
    };

    const res = designGuides(state.targetSeq, state.bgSeq, el.nucleaseSelect.value, filters);
    state.guides = res.guides;
    state.poolSize = res.poolSize;
    state.nuclease = res.nuclease;
    state.selectedRank = res.guides.length ? 1 : 0;

    renderSummary();
    renderTable();
    renderSelected();
    renderLocusCanvas();
  }

  function scoreClass(val) {
    if (val >= 70) return "sc-high";
    if (val >= 48) return "sc-mid";
    return "sc-low";
  }

  function renderSummary() {
    const gs = state.guides;
    const plus = gs.filter(g => g.strand === "+").length;
    const minus = gs.length - plus;
    const highQ = gs.filter(g => g.composite >= 70).length;

    el.kpiTotal.textContent = String(gs.length);
    el.kpiStrands.textContent = `+${plus} / -${minus} zincir`;
    el.kpiBest.textContent = gs.length ? `${gs[0].composite} / 100` : "—";
    el.kpiHighQ.textContent = String(highQ);
    el.kpiPool.textContent = String(state.poolSize);
    el.tableCountBadge.textContent = `${gs.length} aday`;
  }

  function renderTable() {
    if (!state.guides.length) {
      el.grnaTableBody.innerHTML = `<tr><td colspan="10" style="text-align:center;color:var(--muted);">Seçili PAM ve GC kriterlerine uygun gRNA adayı bulunamadı.</td></tr>`;
      return;
    }

    el.grnaTableBody.innerHTML = state.guides.slice(0, 60).map(g => {
      const sel = g.rank === state.selectedRank ? "selected-row" : "";
      const warnHtml = g.warnings.length
        ? g.warnings.map(w => `<span class="flag-tag">${escapeHtml(w)}</span>`).join("")
        : `<span style="color:#6ee7b7;">Temiz</span>`;
      return `
        <tr class="${sel}" data-rank="${g.rank}">
          <td>#${g.rank}</td>
          <td><strong>${g.spacer}</strong></td>
          <td style="color:#22d3ee;">${g.pam}</td>
          <td>${g.strand}</td>
          <td>${g.cutPos} bp</td>
          <td>${g.gc.toFixed(0)}%</td>
          <td><span class="pill-score ${scoreClass(g.onTarget)}">${g.onTarget}</span></td>
          <td><span class="pill-score ${scoreClass(g.specificity)}">${g.specificity}</span></td>
          <td><span class="pill-score ${scoreClass(g.composite)}">${g.composite}</span></td>
          <td>${warnHtml}</td>
        </tr>
      `;
    }).join("");

    el.grnaTableBody.querySelectorAll("tr[data-rank]").forEach(row => {
      row.addEventListener("click", () => {
        state.selectedRank = parseInt(row.dataset.rank, 10);
        renderTable();
        renderSelected();
        renderLocusCanvas();
      });
    });
  }

  function renderSelected() {
    const g = state.guides.find(x => x.rank === state.selectedRank);
    if (!g) {
      el.inspRankBadge.textContent = "—";
      el.inspectorBody.innerHTML = `<div style="color:var(--muted);">Detay incelemek için bir gRNA adayı seçin.</div>`;
      el.otCountBadge.textContent = "0 eşleşme";
      el.otTableBody.innerHTML = `<tr><td colspan="7" style="text-align:center;color:var(--muted);">—</td></tr>`;
      return;
    }

    el.inspRankBadge.textContent = `#${g.rank} · ${g.strand} zincir`;

    // Visual schematic highlighting seed region, cleavage arrow, and PAM
    let schematic;
    if (g.pamSide === "3prime") {
      const distal = g.spacer.slice(0, -8);
      const seedPre = g.spacer.slice(-8, -3);
      const seedPost = g.spacer.slice(-3);
      schematic = `5'-${distal}<span class="seed-hl">${seedPre}<span class="cut-arrow">▼</span>${seedPost}</span><span class="pam-hl">${g.pam}</span>-3'`;
    } else {
      const seed = g.spacer.slice(0, 8);
      const restPre = g.spacer.slice(8, 18);
      const restPost = g.spacer.slice(18);
      schematic = `5'-<span class="pam-hl">${g.pam}</span><span class="seed-hl">${seed}</span>${restPre}<span class="cut-arrow">▼</span>${restPost}-3'`;
    }

    el.inspectorBody.innerHTML = `
      <div>
        <div style="font-size:0.73rem;color:var(--muted);margin-bottom:5px;">Protospacer + <span style="color:#34d399;">Seed (8 nt)</span> + <span style="color:#fb7185;">▼ Kesim (${g.cutPos} bp)</span> + <span style="color:#22d3ee;">PAM</span></div>
        <div class="guide-schematic">${schematic}</div>
      </div>

      <div class="score-bars">
        <div class="score-tile"><span>On-Target (Doench)</span><strong style="color:#818cf8;">${g.onTarget} / 100</strong></div>
        <div class="score-tile"><span>Özgüllük (MIT)</span><strong style="color:#34d399;">${g.specificity} / 100</strong></div>
        <div class="score-tile"><span>GC / Koordinat</span><strong>${g.gc.toFixed(1)}% · ${g.start}..${g.end}</strong></div>
        <div class="score-tile"><span>Off-Target (≤4 MM)</span><strong style="color:${g.offTargetCount ? "#fbbf24" : "#34d399"};">${g.offTargetCount} lokus</strong></div>
      </div>

      <div class="oligo-box">
        <div><strong>Klonlama Oligoları (${escapeHtml(g.oligos.system)})</strong>${g.oligos.addedG ? " · U6 için 5'-G eklendi" : ""}</div>
        <div>Üst (Sense):&nbsp; ${g.oligos.top}</div>
        <div>Alt (Anti):&nbsp;&nbsp; ${g.oligos.bot}</div>
      </div>
    `;

    // Off-Target Table
    el.otCountBadge.textContent = `${g.offTargetCount} olası lokus`;
    if (!g.topOffTargets.length) {
      el.otTableBody.innerHTML = `<tr><td colspan="7" style="text-align:center;color:#6ee7b7;">Taranan hedef ve paralog referansında ≤4 uyumsuzluklu off-target bulunmadı!</td></tr>`;
      return;
    }

    el.otTableBody.innerHTML = g.topOffTargets.map(ot => {
      const mmSet = new Set(ot.mismatches);
      let alignHtml = "";
      for (let i = 0; i < ot.spacer.length; i++) {
        if (mmSet.has(i)) alignHtml += `<span class="mm-char">${ot.spacer[i]}</span>`;
        else alignHtml += ".";
      }
      const riskPct = (ot.risk * 100).toFixed(2);
      const riskCls = ot.risk >= 0.2 ? "sc-low" : (ot.risk >= 0.04 ? "sc-mid" : "sc-high");
      return `
        <tr>
          <td>${escapeHtml(ot.source)}</td>
          <td>${alignHtml}</td>
          <td style="color:#22d3ee;">${ot.pam}</td>
          <td>${ot.strand}</td>
          <td>${ot.start} bp</td>
          <td>${ot.mismatchCount} MM</td>
          <td><span class="pill-score ${riskCls}">${riskPct}%</span></td>
        </tr>
      `;
    }).join("");
  }

  function renderLocusCanvas() {
    const canvas = el.locusCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;
    state.canvasHitboxes = [];

    ctx.fillStyle = "#080b14";
    ctx.fillRect(0, 0, W, H);

    const L = state.targetSeq.length;
    if (!L) return;

    const pad = { left: 42, right: 24, top: 28, bottom: 28 };
    const trackW = W - pad.left - pad.right;
    const midY = H / 2;
    const xOf = (bp) => pad.left + ((bp - 1) / Math.max(1, L - 1)) * trackW;

    // Strand backbone
    ctx.fillStyle = "#1c2440";
    ctx.fillRect(pad.left, midY - 6, trackW, 12);
    ctx.strokeStyle = "#3c4b7a";
    ctx.lineWidth = 1;
    ctx.strokeRect(pad.left, midY - 6, trackW, 12);

    // Axis ticks
    ctx.fillStyle = "#94a0c4";
    ctx.font = "10px Consolas, monospace";
    ctx.textAlign = "center";
    const ticks = 8;
    for (let i = 0; i <= ticks; i++) {
      const bp = Math.round(1 + (i / ticks) * (L - 1));
      const x = xOf(bp);
      ctx.strokeStyle = "#242e4d";
      ctx.beginPath();
      ctx.moveTo(x, pad.top);
      ctx.lineTo(x, H - pad.bottom);
      ctx.stroke();
      ctx.fillText(`${bp} bp`, x, H - 10);
    }

    ctx.textAlign = "left";
    ctx.font = "600 10.5px Segoe UI, sans-serif";
    ctx.fillStyle = "#c7d2fe";
    ctx.fillText("+ Zincir (5' → 3')", pad.left, 17);
    ctx.fillText("− Zincir (3' ← 5')", pad.left, H - 34);

    // Legend
    ctx.textAlign = "right";
    ctx.fillStyle = "#10b981"; ctx.fillText("■ ≥70 Yüksek", W - pad.right - 165, 17);
    ctx.fillStyle = "#f59e0b"; ctx.fillText("■ 48–69 Orta", W - pad.right - 82, 17);
    ctx.fillStyle = "#fb7185"; ctx.fillText("■ <48 Düşük", W - pad.right, 17);

    // Plot guides packed into horizontal rows above (+) and below (-) backbone
    const rowEndsPlus = [];
    const rowEndsMinus = [];

    for (const g of state.guides.slice(0, 75)) {
      const x1 = xOf(g.start);
      const x2 = Math.max(x1 + 10, xOf(g.end));
      const rowList = g.strand === "+" ? rowEndsPlus : rowEndsMinus;

      let rowIdx = 0;
      while (rowIdx < rowList.length && rowList[rowIdx] > x1 - 4) rowIdx++;
      if (rowIdx > 4) continue; // cap rows to keep crisp readability
      rowList[rowIdx] = x2;

      const barH = 10;
      const y = g.strand === "+"
        ? midY - 20 - rowIdx * 14
        : midY + 12 + rowIdx * 14;

      const isSel = g.rank === state.selectedRank;
      let fill = "#fb7185";
      if (g.composite >= 70) fill = "#10b981";
      else if (g.composite >= 48) fill = "#f59e0b";

      ctx.save();
      ctx.fillStyle = isSel ? "#22d3ee" : fill;
      ctx.globalAlpha = isSel ? 1.0 : 0.82;
      ctx.beginPath();
      ctx.roundRect(x1, y, x2 - x1, barH, 3);
      ctx.fill();

      if (isSel) {
        ctx.strokeStyle = "#ffffff";
        ctx.lineWidth = 1.6;
        ctx.stroke();
        // Cleavage crosshair line
        const cx = xOf(g.cutPos);
        ctx.strokeStyle = "#fb7185";
        ctx.setLineDash([3, 2]);
        ctx.beginPath();
        ctx.moveTo(cx, pad.top);
        ctx.lineTo(cx, H - pad.bottom);
        ctx.stroke();
      }
      ctx.restore();

      state.canvasHitboxes.push({ x: x1, y, w: x2 - x1, h: barH, rank: g.rank });
    }
  }

  function escapeHtml(s) {
    return String(s).replace(/[&<>"']/g, ch => (
      { "&": "&amp;", "<": "&lt;", ">": "&gt;", "\"": "&quot;", "'": "&#39;" }[ch]
    ));
  }

  function downloadFile(content, filename, mime) {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  function exportCSV() {
    if (!state.guides.length) return;
    const head = "Rank,Nuclease,Protospacer_5to3,PAM,Strand,Start_bp,End_bp,Cut_bp,GC_Pct,OnTarget_Score,MIT_Specificity,Composite_Score,OffTargets_le4MM,Cloning_Top,Cloning_Bottom\n";
    const rows = state.guides.map(g => [
      g.rank, g.nuclease, g.spacer, g.pam, g.strand, g.start, g.end, g.cutPos,
      g.gc.toFixed(1), g.onTarget, g.specificity, g.composite, g.offTargetCount,
      g.oligos.top, g.oligos.bot
    ].join(",")).join("\n");
    downloadFile(head + rows, `${state.targetHeader}_crispr_guides.csv`, "text/csv;charset=utf-8");
  }

  function exportFASTA() {
    if (!state.guides.length) return;
    const fasta = state.guides.slice(0, 25).map(g =>
      `>${state.targetHeader}_gRNA${g.rank}_${g.nuclease}_${g.strand}_cut${g.cutPos}bp_on${g.onTarget}_spec${g.specificity}_PAM-${g.pam}\n${g.spacer}`
    ).join("\n");
    downloadFile(fasta, `${state.targetHeader}_top_gRNAs.fasta`, "text/plain;charset=utf-8");
  }

  function exportPNG() {
    const link = document.createElement("a");
    link.download = `${state.targetHeader || "crisprscope"}_grna_map.png`;
    link.href = el.locusCanvas.toDataURL("image/png");
    document.body.appendChild(link);
    link.click();
    link.remove();
  }

  // Click handler on locus canvas
  el.locusCanvas.addEventListener("click", (evt) => {
    const rect = el.locusCanvas.getBoundingClientRect();
    const mx = (evt.clientX - rect.left) * (el.locusCanvas.width / rect.width);
    const my = (evt.clientY - rect.top) * (el.locusCanvas.height / rect.height);
    const hit = state.canvasHitboxes.find(b => mx >= b.x - 2 && mx <= b.x + b.w + 2 && my >= b.y - 2 && my <= b.y + b.h + 2);
    if (hit) {
      state.selectedRank = hit.rank;
      renderTable();
      renderSelected();
      renderLocusCanvas();
    }
  });

  // Events
  el.btnLoadSample.addEventListener("click", () => loadPreset(el.presetSelect.value));
  el.presetSelect.addEventListener("change", () => loadPreset(el.presetSelect.value));
  el.nucleaseSelect.addEventListener("change", runScan);
  el.btnScan.addEventListener("click", runScan);
  el.btnExportCSV.addEventListener("click", exportCSV);
  el.btnExportFASTA.addEventListener("click", exportFASTA);
  el.btnExportPNG.addEventListener("click", exportPNG);

  // Initial load
  loadPreset("hbb");
})();
