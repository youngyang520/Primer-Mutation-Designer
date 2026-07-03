(function () {
  "use strict";

  const core = window.MutatorCore;
  const state = {
    source: null,
    mutationText: "",
    mutationRecords: [],
    targets: [],
    current: null,
    outputMode: "both",
    selectedFeatureIndex: null,
  };

  const $ = (selector) => document.querySelector(selector);
  const els = {
    sourceFile: $("#sourceFile"),
    mutationFile: $("#mutationFile"),
    targetFiles: $("#targetFiles"),
    targetDir: $("#targetDir"),
    featureSelect: $("#featureSelect"),
    cdsRange: $("#cdsRange"),
    includeUpstreamMet: $("#includeUpstreamMet"),
    forceStartMet: $("#forceStartMet"),
    prefix: $("#prefix"),
    outputMode: $("#outputMode"),
    dnaOutput: $("#dnaOutput"),
    geneFeatureType: $("#geneFeatureType"),
    siteFeatureType: $("#siteFeatureType"),
    geneFeaturePrefix: $("#geneFeaturePrefix"),
    siteFeaturePrefix: $("#siteFeaturePrefix"),
    runButton: $("#runButton"),
    statusText: $("#statusText"),
    featurePanel: $("#featurePanel"),
    featureTable: $("#featureTable tbody"),
    inputSummary: $("#inputSummary"),
    resultSummary: $("#resultSummary"),
    validationBody: $("#validationTable tbody"),
    codonBody: $("#codonTable tbody"),
    resultSelect: $("#resultSelect"),
    sequenceBand: $("#sequenceBand"),
    alignmentView: $("#alignmentView"),
    downloadPanel: $("#downloadPanel"),
    downloads: $("#downloads"),
    errorBox: $("#errorBox"),
  };

  function setStatus(text) {
    els.statusText.textContent = text;
  }

  function setError(error) {
    if (!error) {
      els.errorBox.hidden = true;
      els.errorBox.textContent = "";
      return;
    }
    els.errorBox.hidden = false;
    els.errorBox.textContent = error.message || String(error);
  }

  function readAsText(file) {
    return file.text();
  }

  function readAsBuffer(file) {
    return file.arrayBuffer();
  }

  function setInputMetric(key, value) {
    const item = els.inputSummary.querySelector(`[data-key="${key}"]`);
    if (item) item.textContent = value;
  }

  function renderFeatures(features) {
    els.featurePanel.hidden = !features.length;
    state.selectedFeatureIndex = null;
    els.featureSelect.innerHTML = '<option value="">Select feature</option>';
    els.featureTable.innerHTML = "";
    features.forEach((feature, index) => {
      const label = `${feature.name || "(unnamed)"} ${feature.type ? `- ${feature.type}` : ""} ${feature.ranges.join(";")}`;
      const option = document.createElement("option");
      option.value = String(index);
      option.textContent = label;
      els.featureSelect.append(option);

      const row = document.createElement("tr");
      row.dataset.index = String(index);
      row.tabIndex = 0;
      row.innerHTML = `
        <td>${escapeHtml(feature.name)}</td>
        <td>${escapeHtml(feature.type)}</td>
        <td>${escapeHtml(feature.ranges.join("; "))}</td>
        <td><button class="mini-button" type="button" data-feature-index="${index}">Use</button></td>
      `;
      row.addEventListener("click", () => chooseFeature(index));
      row.addEventListener("keydown", (event) => {
        if (event.key === "Enter" || event.key === " ") {
          event.preventDefault();
          chooseFeature(index);
        }
      });
      els.featureTable.append(row);
    });
  }

  function chooseFeature(index) {
    if (!state.source || !state.source.features[index]) return;
    const feature = state.source.features[index];
    state.selectedFeatureIndex = index;
    els.featureSelect.value = String(index);
    if (feature.ranges.length === 1) {
      els.cdsRange.value = feature.ranges[0];
    }
    highlightSelectedFeature();
    setStatus(`Feature selected: ${feature.name || feature.ranges.join(";")}`);
  }

  function highlightSelectedFeature() {
    els.featureTable.querySelectorAll("tr").forEach((row) => {
      row.classList.toggle("selected-row", row.dataset.index === String(state.selectedFeatureIndex));
    });
  }

  async function handleSourceFile() {
    const file = els.sourceFile.files[0];
    if (!file) return;
    setError(null);
    if (file.name.toLowerCase().endsWith(".dna")) {
      const parsed = core.parseSnapGene(await readAsBuffer(file));
      state.source = {
        kind: "snapgene",
        fileName: file.name,
        sequence: parsed.sequence,
        features: parsed.features,
        featuresXml: parsed.featuresXml,
        packets: parsed.packets,
      };
      renderFeatures(parsed.features);
      setInputMetric("source", file.name);
      setInputMetric("length", `${parsed.sequence.length} nt`);
      setInputMetric("features", `${parsed.features.length}`);
      setStatus("SnapGene 已载入");
    } else {
      const records = core.parseFasta(await readAsText(file), stripExtension(file.name));
      if (!records.length) throw new Error("原始 DNA 文件为空");
      state.source = { kind: "fasta", fileName: file.name, record: records[0], features: [] };
      renderFeatures([]);
      els.cdsRange.value = "";
      setInputMetric("source", records[0].name);
      setInputMetric("length", `${records[0].sequence.length} nt`);
      setInputMetric("features", "0");
      setStatus("DNA 已载入");
    }
  }

  async function handleMutationFile() {
    const file = els.mutationFile.files[0];
    if (!file) return;
    setError(null);
    state.mutationText = await readAsText(file);
    state.mutationRecords = core.parseMutations(state.mutationText);
    setInputMetric("mutations", `${state.mutationRecords.length}`);
    setStatus("突变表已载入");
  }

  async function handleTargetFiles() {
    const files = [...Array.from(els.targetFiles.files || []), ...Array.from(els.targetDir.files || [])];
    const targets = [];
    for (const file of files) {
      if (!/\.(fa|fasta|txt)$/i.test(file.name)) continue;
      const records = core.parseFasta(await readAsText(file), stripExtension(file.name));
      records.forEach((record) => targets.push({ name: record.name, sequence: record.sequence.split("/")[0] }));
    }
    state.targets = targets;
    setInputMetric("targets", `${targets.length}`);
    setStatus("目标序列已载入");
  }

  function extractOriginalDna() {
    if (!state.source) throw new Error("请先选择原始 DNA 文件");
    if (state.source.kind === "fasta") {
      return { dna: state.source.record.sequence, cdsStart: 1, sourceName: state.source.record.name };
    }
    const rangeText = els.cdsRange.value.trim();
    if (!rangeText) throw new Error("SnapGene 文件需要选择 feature 或填写 CDS range");
    let { start, end } = core.parseRange(rangeText);
    if (els.includeUpstreamMet.checked && start > 3) {
      const upstream = state.source.sequence.slice(start - 4, start - 1);
      if (core.translate(upstream) === "M") start -= 3;
    }
    return {
      dna: state.source.sequence.slice(start - 1, end),
      cdsStart: start,
      sourceName: selectedFeatureName() || state.source.fileName,
    };
  }

  function selectedFeatureName() {
    if (!state.source || state.source.kind !== "snapgene") return "";
    if (els.featureSelect.value === "") return "";
    const index = Number(els.featureSelect.value);
    const feature = state.source.features[index];
    return feature ? feature.name : "";
  }

  function runWorkflow() {
    setError(null);
    if (!state.mutationRecords.length) throw new Error("请先选择突变位点表格");
    const source = extractOriginalDna();
    state.outputMode = els.outputMode.value;
    const run = core.runMutation({
      originalDna: source.dna,
      records: state.mutationRecords,
      targets: state.targets,
      prefix: els.prefix.value.trim() || "mutant",
      cdsStart: source.cdsStart,
      forceStartMet: els.forceStartMet.checked,
    });
    run.sourceName = source.sourceName;
    run.cdsStart = source.cdsStart;
    run.cdsEnd = source.cdsStart + run.originalDna.length - 1;
    state.current = run;
    renderResults(run);
    setStatus("结果已生成");
  }

  function renderResults(run) {
    const okCount = run.results.filter((result) => result.status === "OK").length;
    els.resultSummary.innerHTML = "";
    [
      ["CDS", `${run.cdsStart}-${run.cdsEnd}`],
      ["DNA", `${run.originalDna.length} nt`],
      ["AA", `${run.originalAa.length} aa`],
      ["突变体", `${run.results.length}`],
      ["校验 OK", `${okCount}/${run.results.length}`],
    ].forEach(([label, value]) => {
      const item = document.createElement("div");
      item.className = "metric";
      item.innerHTML = `<span>${label}</span><strong>${value}</strong>`;
      els.resultSummary.append(item);
    });

    renderValidation(run);
    renderCodons(run);
    renderDownloads(run);
    populateResultSelect(run);
    renderSelectedResult(0);
  }

  function renderValidation(run) {
    els.validationBody.innerHTML = "";
    run.results.forEach((result, index) => {
      const row = document.createElement("tr");
      row.dataset.index = String(index);
      row.innerHTML = `
        <td>${escapeHtml(result.outputName)}</td>
        <td>${escapeHtml(result.sourceName)}</td>
        <td>${renderMutationChips(result.mutationLabel)}</td>
        <td>${result.dna.length}</td>
        <td>${result.aminoAcids.length}</td>
        <td>${escapeHtml(result.targetName || "")}</td>
        <td><span class="status ${result.status === "OK" ? "ok" : "bad"}">${result.status}</span></td>
      `;
      row.addEventListener("click", () => {
        els.resultSelect.value = String(index);
        renderSelectedResult(index);
      });
      els.validationBody.append(row);
    });
  }

  function renderCodons(run) {
    els.codonBody.innerHTML = "";
    run.codonRows.forEach((row) => {
      const tr = document.createElement("tr");
      tr.innerHTML = `
        <td>${escapeHtml(row.output_name)}</td>
        <td>${escapeHtml(row.mutation)}</td>
        <td>${escapeHtml(row.aa_position)}</td>
        <td>${escapeHtml(row.dna_position_start_1based)}-${escapeHtml(row.dna_position_end_1based)}</td>
        <td><code>${escapeHtml(row.original_codon)}</code></td>
        <td><code>${escapeHtml(row.preferred_codon)}</code></td>
      `;
      els.codonBody.append(tr);
    });
  }

  function populateResultSelect(run) {
    els.resultSelect.innerHTML = "";
    run.results.forEach((result, index) => {
      const option = document.createElement("option");
      option.value = String(index);
      option.textContent = `${result.outputName} - ${result.mutationLabel}`;
      els.resultSelect.append(option);
    });
  }

  function renderSelectedResult(index) {
    const run = state.current;
    if (!run) return;
    const result = run.results[index] || run.results[0];
    if (!result) return;
    renderSequenceBand(run.originalAa, result.aminoAcids);
    els.alignmentView.innerHTML = "";
    els.alignmentView.append(alignmentElement("original DNA", run.originalDna, `${result.outputName} DNA`, result.dna));
    els.alignmentView.append(alignmentElement("original AA", run.originalAa, `${result.outputName} AA`, result.aminoAcids));
    if (result.targetSequence) {
      const target = result.targetSequence.split("/")[0];
      const targetLabel = `target ${result.targetName}`;
      if (core.isDna(target)) {
        els.alignmentView.append(alignmentElement(`${result.outputName} DNA`, result.dna, targetLabel, target));
      } else {
        els.alignmentView.append(alignmentElement(`${result.outputName} AA`, result.aminoAcids, targetLabel, target));
      }
    }
  }

  function renderSequenceBand(originalAa, mutantAa) {
    els.sequenceBand.innerHTML = "";
    for (let i = 0; i < mutantAa.length; i += 1) {
      const cell = document.createElement("span");
      cell.className = originalAa[i] === mutantAa[i] ? "aa-cell" : "aa-cell changed";
      cell.title = `${i + 1}: ${originalAa[i] || "-"} -> ${mutantAa[i] || "-"}`;
      cell.textContent = mutantAa[i] || "";
      els.sequenceBand.append(cell);
    }
  }

  function alignmentElement(labelA, seqA, labelB, seqB, width = 70) {
    const box = document.createElement("div");
    box.className = "alignment-block";
    const title = document.createElement("div");
    title.className = "alignment-title";
    title.textContent = `${labelA} / ${labelB}`;
    box.append(title);
    const max = Math.max(seqA.length, seqB.length);
    for (let start = 0; start < max; start += width) {
      const a = seqA.slice(start, start + width);
      const b = seqB.slice(start, start + width);
      const chunk = document.createElement("div");
      chunk.className = "alignment-chunk";
      chunk.append(lineElement(labelA, a, b));
      chunk.append(markerElement(a, b));
      chunk.append(lineElement(labelB, b, a));
      box.append(chunk);
    }
    return box;
  }

  function lineElement(label, sequence, compare) {
    const line = document.createElement("div");
    line.className = "seq-line";
    const name = document.createElement("span");
    name.className = "seq-label";
    name.textContent = label;
    line.append(name);
    for (let i = 0; i < sequence.length; i += 1) {
      const span = document.createElement("span");
      span.className = sequence[i] === compare[i] ? "base" : "base mismatch";
      span.textContent = sequence[i];
      line.append(span);
    }
    return line;
  }

  function markerElement(a, b) {
    const line = document.createElement("div");
    line.className = "seq-line marker";
    const name = document.createElement("span");
    name.className = "seq-label";
    line.append(name);
    for (let i = 0; i < Math.max(a.length, b.length); i += 1) {
      const span = document.createElement("span");
      span.className = "base";
      span.textContent = a[i] === b[i] ? "|" : " ";
      line.append(span);
    }
    return line;
  }

  function renderDownloads(run) {
    els.downloadPanel.hidden = false;
    els.downloads.innerHTML = "";
    const merged = run.results.map((result) => core.formatFasta(result.fastaHeader, result.dna)).join("");
    const translated = run.results
      .map((result) => core.formatFasta(`${result.outputName} | source=${result.sourceName} | mutations=${result.mutationLabel}`, result.aminoAcids))
      .join("");
    const validationRows = run.results.map((result) => ({
      output_name: result.outputName,
      source_name: result.sourceName,
      mutations: result.mutationLabel,
      dna_length: result.dna.length,
      aa_length: result.aminoAcids.length,
      changed_dna_positions_vs_original: result.changedDnaPositions,
      changed_aa_positions_vs_original: result.changedAaPositions,
      target_name: result.targetName,
      target_match: result.targetMatch,
      status: result.status,
    }));
    const validationCsv = core.formatCsv(validationRows, [
      "output_name",
      "source_name",
      "mutations",
      "dna_length",
      "aa_length",
      "changed_dna_positions_vs_original",
      "changed_aa_positions_vs_original",
      "target_name",
      "target_match",
      "status",
    ]);
    const codonCsv = core.formatCsv(run.codonRows, [
      "output_name",
      "source_name",
      "mutation",
      "aa_position",
      "dna_position_start_1based",
      "dna_position_end_1based",
      "original_codon",
      "preferred_codon",
    ]);

    const prefix = els.prefix.value.trim() || "mutant";
    if (state.outputMode === "merged" || state.outputMode === "both") {
      addDownloadButton(`${prefix}_mutants_merged.fasta`, merged, "text/plain", "合并 FASTA");
    }
    if (state.outputMode === "individual" || state.outputMode === "both") {
      const files = run.results.map((result) => ({
        name: `${result.outputName}.fasta`,
        text: core.formatFasta(result.fastaHeader, result.dna),
      }));
      addZipButton(`${prefix}_individual_fastas.zip`, files, "单独 FASTA ZIP");
    }
    addDownloadButton("translated_amino_acids.fasta", translated, "text/plain", "氨基酸 FASTA");
    addDownloadButton("mutation_validation_summary.csv", validationCsv, "text/csv", "校验 CSV");
    addDownloadButton("mutation_codon_summary.csv", codonCsv, "text/csv", "密码子 CSV");
    if (els.dnaOutput.checked && state.source && state.source.kind === "snapgene") {
      const dnaFiles = core.makeSnapGeneMutantFiles(state.source, run, {
        geneFeatureType: els.geneFeatureType.value,
        siteFeatureType: els.siteFeatureType.value,
        geneFeaturePrefix: els.geneFeaturePrefix.value.trim() || "mutant-gene",
        siteFeaturePrefix: els.siteFeaturePrefix.value.trim() || "mutation-site",
      });
      addZipButton(`${prefix}_annotated_dna_files.zip`, dnaFiles, "注释 .dna ZIP");
    }
  }

  function addDownloadButton(filename, text, type, label) {
    const button = document.createElement("button");
    button.className = "button secondary";
    button.type = "button";
    button.textContent = label;
    button.addEventListener("click", () => downloadBlob(filename, new Blob([text], { type })));
    els.downloads.append(button);
  }

  function addZipButton(filename, files, label) {
    const button = document.createElement("button");
    button.className = "button secondary";
    button.type = "button";
    button.textContent = label;
    button.addEventListener("click", () => downloadBlob(filename, createZip(files)));
    els.downloads.append(button);
  }

  function downloadBlob(filename, blob) {
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = filename;
    document.body.append(link);
    link.click();
    link.remove();
    URL.revokeObjectURL(url);
  }

  function createZip(files) {
    const encoder = new TextEncoder();
    const localParts = [];
    const centralParts = [];
    let offset = 0;
    files.forEach((file) => {
      const nameBytes = encoder.encode(file.name);
      const data = file.bytes ? file.bytes : encoder.encode(file.text);
      const crc = crc32(data);
      const local = new Uint8Array(30 + nameBytes.length);
      const view = new DataView(local.buffer);
      view.setUint32(0, 0x04034b50, true);
      view.setUint16(4, 20, true);
      view.setUint16(6, 0, true);
      view.setUint16(8, 0, true);
      view.setUint16(10, 0, true);
      view.setUint16(12, 0, true);
      view.setUint32(14, crc, true);
      view.setUint32(18, data.length, true);
      view.setUint32(22, data.length, true);
      view.setUint16(26, nameBytes.length, true);
      local.set(nameBytes, 30);
      localParts.push(local, data);

      const central = new Uint8Array(46 + nameBytes.length);
      const cview = new DataView(central.buffer);
      cview.setUint32(0, 0x02014b50, true);
      cview.setUint16(4, 20, true);
      cview.setUint16(6, 20, true);
      cview.setUint16(8, 0, true);
      cview.setUint16(10, 0, true);
      cview.setUint16(12, 0, true);
      cview.setUint16(14, 0, true);
      cview.setUint32(16, crc, true);
      cview.setUint32(20, data.length, true);
      cview.setUint32(24, data.length, true);
      cview.setUint16(28, nameBytes.length, true);
      cview.setUint32(42, offset, true);
      central.set(nameBytes, 46);
      centralParts.push(central);
      offset += local.length + data.length;
    });

    const centralSize = centralParts.reduce((sum, part) => sum + part.length, 0);
    const end = new Uint8Array(22);
    const eview = new DataView(end.buffer);
    eview.setUint32(0, 0x06054b50, true);
    eview.setUint16(8, files.length, true);
    eview.setUint16(10, files.length, true);
    eview.setUint32(12, centralSize, true);
    eview.setUint32(16, offset, true);
    return new Blob([...localParts, ...centralParts, end], { type: "application/zip" });
  }

  let crcTable = null;
  function crc32(bytes) {
    if (!crcTable) {
      crcTable = new Uint32Array(256);
      for (let n = 0; n < 256; n += 1) {
        let c = n;
        for (let k = 0; k < 8; k += 1) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
        crcTable[n] = c >>> 0;
      }
    }
    let crc = 0xffffffff;
    for (let i = 0; i < bytes.length; i += 1) crc = crcTable[(crc ^ bytes[i]) & 0xff] ^ (crc >>> 8);
    return (crc ^ 0xffffffff) >>> 0;
  }

  function renderMutationChips(label) {
    return String(label || "")
      .split(",")
      .filter(Boolean)
      .map((item) => `<span class="chip">${escapeHtml(item)}</span>`)
      .join("");
  }

  function stripExtension(name) {
    return String(name || "sequence").replace(/\.[^.]+$/, "");
  }

  function escapeHtml(value) {
    return String(value == null ? "" : value)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  els.sourceFile.addEventListener("change", () => handleSourceFile().catch(setError));
  els.mutationFile.addEventListener("change", () => handleMutationFile().catch(setError));
  els.targetFiles.addEventListener("change", () => handleTargetFiles().catch(setError));
  els.targetDir.addEventListener("change", () => handleTargetFiles().catch(setError));
  els.featureSelect.addEventListener("change", () => {
    if (els.featureSelect.value === "") return;
    chooseFeature(Number(els.featureSelect.value));
  });
  els.resultSelect.addEventListener("change", () => renderSelectedResult(Number(els.resultSelect.value)));
  els.runButton.addEventListener("click", () => {
    try {
      runWorkflow();
    } catch (error) {
      setError(error);
    }
  });

  setStatus("待输入");
})();
