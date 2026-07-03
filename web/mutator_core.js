(function (root, factory) {
  const api = factory();
  if (typeof module === "object" && module.exports) {
    module.exports = api;
  }
  root.MutatorCore = api;
})(typeof globalThis !== "undefined" ? globalThis : this, function () {
  "use strict";

  const GENETIC_CODE = {
    TTT: "F",
    TTC: "F",
    TTA: "L",
    TTG: "L",
    TCT: "S",
    TCC: "S",
    TCA: "S",
    TCG: "S",
    TAT: "Y",
    TAC: "Y",
    TAA: "*",
    TAG: "*",
    TGT: "C",
    TGC: "C",
    TGA: "*",
    TGG: "W",
    CTT: "L",
    CTC: "L",
    CTA: "L",
    CTG: "L",
    CCT: "P",
    CCC: "P",
    CCA: "P",
    CCG: "P",
    CAT: "H",
    CAC: "H",
    CAA: "Q",
    CAG: "Q",
    CGT: "R",
    CGC: "R",
    CGA: "R",
    CGG: "R",
    ATT: "I",
    ATC: "I",
    ATA: "I",
    ATG: "M",
    ACT: "T",
    ACC: "T",
    ACA: "T",
    ACG: "T",
    AAT: "N",
    AAC: "N",
    AAA: "K",
    AAG: "K",
    AGT: "S",
    AGC: "S",
    AGA: "R",
    AGG: "R",
    GTT: "V",
    GTC: "V",
    GTA: "V",
    GTG: "V",
    GCT: "A",
    GCC: "A",
    GCA: "A",
    GCG: "A",
    GAT: "D",
    GAC: "D",
    GAA: "E",
    GAG: "E",
    GGT: "G",
    GGC: "G",
    GGA: "G",
    GGG: "G",
  };

  const PREFERRED_CODONS = {
    F: "TTT",
    L: "CTG",
    S: "AGC",
    Y: "TAT",
    C: "TGC",
    "*": "TAA",
    W: "TGG",
    P: "CCG",
    H: "CAT",
    Q: "CAG",
    R: "CGC",
    I: "ATT",
    T: "ACC",
    N: "AAC",
    K: "AAA",
    M: "ATG",
    V: "GTG",
    A: "GCG",
    D: "GAT",
    E: "GAA",
    G: "GGC",
  };

  const DNA_RE = /^[ACGTN]+$/;
  const AA_RE = /^[ABCDEFGHIKLMNPQRSTVWXYZ*]+$/;

  function normalizeSequence(text) {
    return String(text || "")
      .replace(/[^A-Za-z*/]/g, "")
      .toUpperCase()
      .replace(/U/g, "T");
  }

  function parseFasta(text, fallbackName) {
    const records = [];
    let name = null;
    let chunks = [];
    let sawHeader = false;
    String(text || "")
      .split(/\r?\n/)
      .forEach((line) => {
        const trimmed = line.trim();
        if (!trimmed) return;
        if (trimmed.startsWith(">")) {
          sawHeader = true;
          if (name) records.push({ name, sequence: normalizeSequence(chunks.join("")) });
          name = trimmed.slice(1).trim().split(/\s+/)[0] || fallbackName || "sequence";
          chunks = [];
        } else {
          chunks.push(trimmed);
        }
      });
    if (sawHeader) {
      if (name) records.push({ name, sequence: normalizeSequence(chunks.join("")) });
    } else {
      records.push({ name: fallbackName || "sequence", sequence: normalizeSequence(text) });
    }
    return records;
  }

  function isDna(sequence) {
    return DNA_RE.test(sequence || "");
  }

  function translate(dna) {
    if (dna.length % 3 !== 0) {
      throw new Error(`DNA length must be divisible by 3, got ${dna.length}`);
    }
    const aminoAcids = [];
    for (let i = 0; i < dna.length; i += 3) {
      const codon = dna.slice(i, i + 3);
      if (!GENETIC_CODE[codon]) {
        throw new Error(`Unsupported codon ${codon} at codon ${i / 3 + 1}`);
      }
      aminoAcids.push(GENETIC_CODE[codon]);
    }
    return aminoAcids.join("");
  }

  function forceStartMet(dna) {
    if (dna.length < 3) throw new Error("Cannot force start Met on a sequence shorter than one codon");
    return `ATG${dna.slice(3)}`;
  }

  function wrapFasta(sequence, width = 70) {
    const lines = [];
    for (let i = 0; i < sequence.length; i += width) lines.push(sequence.slice(i, i + width));
    return lines.join("\n");
  }

  function formatFasta(header, sequence) {
    return `>${header}\n${wrapFasta(sequence)}\n`;
  }

  function parseCsv(text) {
    const rows = [];
    let row = [];
    let cell = "";
    let inQuotes = false;
    const source = String(text || "").replace(/\r\n/g, "\n").replace(/\r/g, "\n");
    for (let i = 0; i < source.length; i += 1) {
      const ch = source[i];
      const next = source[i + 1];
      if (ch === '"') {
        if (inQuotes && next === '"') {
          cell += '"';
          i += 1;
        } else {
          inQuotes = !inQuotes;
        }
      } else if (ch === "," && !inQuotes) {
        row.push(cell);
        cell = "";
      } else if (ch === "\n" && !inQuotes) {
        row.push(cell);
        if (row.some((value) => value !== "")) rows.push(row);
        row = [];
        cell = "";
      } else {
        cell += ch;
      }
    }
    row.push(cell);
    if (row.some((value) => value !== "")) rows.push(row);
    if (!rows.length) return [];
    const headers = rows[0].map((header) => header.trim());
    return rows.slice(1).map((values) => {
      const record = {};
      headers.forEach((header, index) => {
        record[header] = (values[index] || "").trim();
      });
      return record;
    });
  }

  function parseListCell(value) {
    const trimmed = String(value || "").trim();
    if (!trimmed.startsWith("[") || !trimmed.endsWith("]")) {
      throw new Error(`Expected list value, got ${value}`);
    }
    const inner = trimmed.slice(1, -1).trim();
    if (!inner) return [];
    return inner.split(",").map((part) => part.trim().replace(/^['"]|['"]$/g, ""));
  }

  function firstExisting(fields, candidates, required = true) {
    for (const candidate of candidates) {
      if (fields.includes(candidate)) return candidate;
    }
    if (required) throw new Error(`Mutation table missing one of these columns: ${candidates.join(", ")}`);
    return "";
  }

  function parseMutations(csvText) {
    const rows = parseCsv(csvText);
    if (!rows.length) return [];
    const fields = Object.keys(rows[0]);
    if (["fasta_name", "sites", "wt_list", "AS_list"].every((field) => fields.includes(field))) {
      return rows.map((row) => ({
        sample: row.fasta_name,
        sites: parseListCell(row.sites).map((site) => Number(site)),
        wtList: parseListCell(row.wt_list).map((aa) => String(aa).toUpperCase()),
        targetList: parseListCell(row.AS_list).map((aa) => String(aa).toUpperCase()),
      }));
    }

    const sampleCol = firstExisting(fields, ["sample", "fasta_name", "name", "id"], false);
    const siteCol = firstExisting(fields, ["site", "sites", "position", "aa_position"]);
    const wtCol = firstExisting(fields, ["wt", "wt_aa", "from", "original_aa"]);
    const targetCol = firstExisting(fields, ["target", "target_aa", "mut_aa", "to", "AS"]);
    const grouped = new Map();
    rows.forEach((row, index) => {
      const sample = sampleCol ? row[sampleCol] : `mutant-${index + 1}`;
      if (!grouped.has(sample)) grouped.set(sample, { sample, sites: [], wtList: [], targetList: [] });
      const item = grouped.get(sample);
      item.sites.push(Number(row[siteCol]));
      item.wtList.push(String(row[wtCol]).trim().toUpperCase());
      item.targetList.push(String(row[targetCol]).trim().toUpperCase());
    });
    return Array.from(grouped.values());
  }

  function parseRange(rangeText) {
    const match = String(rangeText || "").match(/^\s*(\d+)\s*[-:]\s*(\d+)\s*$/);
    if (!match) throw new Error(`Invalid range ${rangeText}; use START-END`);
    const start = Number(match[1]);
    const end = Number(match[2]);
    if (start < 1 || end < start) throw new Error(`Invalid range ${rangeText}`);
    return { start, end };
  }

  function getAttribute(text, name) {
    const re = new RegExp(`${name}\\s*=\\s*"([^"]*)"`);
    const match = text.match(re);
    return match ? decodeHtml(match[1]) : "";
  }

  function decodeHtml(value) {
    return String(value || "")
      .replace(/&quot;/g, '"')
      .replace(/&apos;/g, "'")
      .replace(/&lt;/g, "<")
      .replace(/&gt;/g, ">")
      .replace(/&amp;/g, "&");
  }

  function parseFeaturesXml(xmlText) {
    const features = [];
    const featureRe = /<Feature\b([^>]*)>([\s\S]*?)<\/Feature>/g;
    let featureMatch;
    while ((featureMatch = featureRe.exec(xmlText))) {
      const attrText = featureMatch[1];
      const body = featureMatch[2];
      const ranges = [];
      const segmentRe = /<Segment\b([^>]*)\/?>/g;
      let segmentMatch;
      while ((segmentMatch = segmentRe.exec(body))) {
        const range = getAttribute(segmentMatch[1], "range");
        if (range) ranges.push(range);
      }
      features.push({
        name: getAttribute(attrText, "name"),
        type: getAttribute(attrText, "type"),
        ranges,
      });
    }
    return features;
  }

  function parseSnapGene(buffer) {
    const bytes = new Uint8Array(buffer);
    const decoder = new TextDecoder();
    let offset = 0;
    let sequence = "";
    let featuresXml = "";
    const packets = [];
    while (offset < bytes.length) {
      if (offset + 5 > bytes.length) throw new Error(`Truncated SnapGene packet header at byte ${offset}`);
      const packetType = bytes[offset];
      const length =
        bytes[offset + 1] * 0x1000000 + bytes[offset + 2] * 0x10000 + bytes[offset + 3] * 0x100 + bytes[offset + 4];
      const payloadStart = offset + 5;
      const payloadEnd = payloadStart + length;
      if (payloadEnd > bytes.length) throw new Error(`Truncated SnapGene packet payload at byte ${offset}`);
      const payload = bytes.slice(payloadStart, payloadEnd);
      packets.push({ type: packetType, payload });
      if (packetType === 0) sequence = decoder.decode(payload.slice(1)).toUpperCase();
      if (packetType === 10) featuresXml = decoder.decode(payload);
      offset = payloadEnd;
    }
    if (!sequence) throw new Error("No sequence packet found in SnapGene file");
    const features = featuresXml ? parseFeaturesXml(featuresXml) : [];
    return { sequence, features, featuresXml, packets };
  }

  function escapeXmlAttribute(value) {
    return String(value == null ? "" : value)
      .replace(/&/g, "&amp;")
      .replace(/"/g, "&quot;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function nextFeatureId(featuresXml) {
    const ids = Array.from(String(featuresXml || "").matchAll(/recentID="(\d+)"/g), (match) => Number(match[1]));
    const maxRecent = ids.length ? Math.max(...ids) + 1 : 1;
    const nextMatch = String(featuresXml || "").match(/nextValidID="(\d+)"/);
    return Math.max(maxRecent, nextMatch ? Number(nextMatch[1]) : 1);
  }

  function featureXml(feature, recentId) {
    const name = escapeXmlAttribute(feature.name);
    const type = escapeXmlAttribute(feature.type || "misc_feature");
    const range = `${feature.start}-${feature.end}`;
    const color = escapeXmlAttribute(feature.color || "#ffcc00");
    const segmentTranslated = type === "CDS" ? ' translated="1"' : "";
    const note = feature.note
      ? `<Q name="note"><V text="${escapeXmlAttribute(feature.note)}"/></Q>`
      : "";
    return `<Feature recentID="${recentId}" name="${name}" type="${type}" allowSegmentOverlaps="0" consecutiveTranslationNumbering="1"><Segment range="${range}" color="${color}" type="standard"${segmentTranslated}/>${note}</Feature>`;
  }

  function appendFeaturesXml(featuresXml, newFeatures) {
    const source = String(featuresXml || '<?xml version="1.0"?><Features nextValidID="1"></Features>');
    if (!newFeatures.length) return source;
    let nextId = nextFeatureId(source);
    const additions = newFeatures.map((feature) => featureXml(feature, nextId++)).join("");
    let updated = source.includes("</Features>")
      ? source.replace("</Features>", `${additions}</Features>`)
      : `<?xml version="1.0"?><Features nextValidID="${nextId}">${additions}</Features>`;
    if (/nextValidID="\d+"/.test(updated)) {
      updated = updated.replace(/nextValidID="\d+"/, `nextValidID="${nextId}"`);
    } else {
      updated = updated.replace("<Features", `<Features nextValidID="${nextId}"`);
    }
    return updated;
  }

  function buildSnapGeneFile(packets, sequence, featuresXml) {
    if (!packets || !packets.length) throw new Error("SnapGene packet data is unavailable");
    const encoder = new TextEncoder();
    const chunks = packets.map((packet) => {
      let payload = packet.payload;
      if (packet.type === 0) {
        const seqBytes = encoder.encode(sequence);
        payload = new Uint8Array(1 + seqBytes.length);
        payload[0] = packet.payload[0] || 0;
        payload.set(seqBytes, 1);
      }
      if (packet.type === 10) {
        payload = encoder.encode(featuresXml);
      }
      const chunk = new Uint8Array(5 + payload.length);
      chunk[0] = packet.type;
      chunk[1] = (payload.length >>> 24) & 0xff;
      chunk[2] = (payload.length >>> 16) & 0xff;
      chunk[3] = (payload.length >>> 8) & 0xff;
      chunk[4] = payload.length & 0xff;
      chunk.set(payload, 5);
      return chunk;
    });
    const size = chunks.reduce((sum, chunk) => sum + chunk.length, 0);
    const out = new Uint8Array(size);
    let offset = 0;
    chunks.forEach((chunk) => {
      out.set(chunk, offset);
      offset += chunk.length;
    });
    return out;
  }

  function makeSnapGeneMutantFiles(sourceSnapGene, run, options) {
    if (!sourceSnapGene || sourceSnapGene.kind !== "snapgene") {
      throw new Error("SnapGene .dna output requires a .dna source file");
    }
    const geneFeatureType = options.geneFeatureType || "CDS";
    const siteFeatureType = options.siteFeatureType || "misc_feature";
    const genePrefix = options.geneFeaturePrefix || "mutant-gene";
    const sitePrefix = options.siteFeaturePrefix || "mutation-site";
    const cdsStart = run.cdsStart;
    const cdsEnd = run.cdsEnd;
    return run.results.map((result, index) => {
      const mutantIndex = index + 1;
      const fullSequence =
        sourceSnapGene.sequence.slice(0, cdsStart - 1) +
        result.dna +
        sourceSnapGene.sequence.slice(cdsEnd);
      const features = [
        {
          name: `${genePrefix}-${mutantIndex}`,
          type: geneFeatureType,
          start: cdsStart,
          end: cdsEnd,
          color: "#ff9900",
          note: `${result.outputName}; ${result.mutationLabel}`,
        },
      ];
      run.codonRows
        .filter((row) => row.output_name === result.outputName)
        .forEach((row, siteIndex) => {
          features.push({
            name: `${sitePrefix}-${mutantIndex}-${siteIndex + 1}`,
            type: siteFeatureType,
            start: Number(row.dna_position_start_1based),
            end: Number(row.dna_position_end_1based),
            color: "#cc3366",
            note: `${row.mutation}; ${row.original_codon}->${row.preferred_codon}`,
          });
        });
      const featuresXml = appendFeaturesXml(sourceSnapGene.featuresXml, features);
      return {
        name: `${result.outputName}.dna`,
        bytes: buildSnapGeneFile(sourceSnapGene.packets, fullSequence, featuresXml),
      };
    });
  }

  function diffPositions(left, right) {
    if (left.length !== right.length) return `length mismatch ${left.length} vs ${right.length}`;
    const positions = [];
    for (let i = 0; i < left.length; i += 1) {
      if (left[i] !== right[i]) positions.push(String(i + 1));
    }
    return positions.join(";");
  }

  function mutationLabel(record) {
    return record.sites.map((site, i) => `${record.wtList[i]}${site}${record.targetList[i]}`).join(",");
  }

  function selectTarget(targets, sampleName, outputName) {
    if (!targets || !targets.length) return { name: "", sequence: "" };
    const exact = targets.find((target) => target.name === sampleName) || targets.find((target) => target.name === outputName);
    if (exact) return exact;
    return targets.length === 1 ? targets[0] : { name: "", sequence: "" };
  }

  function compareToTarget(mutantDna, mutantAa, targetSequence) {
    if (!targetSequence) return "";
    const target = String(targetSequence).split("/")[0];
    if (isDna(target)) return mutantDna === target ? "True" : "False";
    if (AA_RE.test(target)) return mutantAa === target ? "True" : "False";
    return "False";
  }

  function runMutation(options) {
    const prefix = options.prefix || "mutant";
    let originalDna = normalizeSequence(options.originalDna);
    if (options.forceStartMet) originalDna = forceStartMet(originalDna);
    if (!isDna(originalDna)) throw new Error("Input sequence contains non-DNA characters");
    if (originalDna.length % 3) throw new Error(`Input coding DNA length must be divisible by 3, got ${originalDna.length}`);

    const originalAa = translate(originalDna);
    const records = options.records || [];
    const targets = options.targets || [];
    const cdsStart = options.cdsStart || 1;
    const results = [];
    const codonRows = [];

    records.forEach((record, index) => {
      if (record.sites.length !== record.wtList.length || record.sites.length !== record.targetList.length) {
        throw new Error(`Uneven mutation lists for ${record.sample}`);
      }
      const outputName = prefix ? `${prefix}-${index + 1}` : `mutant-${index + 1}`;
      const mutantDna = originalDna.split("");
      const expectedAa = originalAa.split("");
      const seen = new Set();
      record.sites.forEach((site, mutationIndex) => {
        const wt = record.wtList[mutationIndex];
        const targetAa = record.targetList[mutationIndex];
        if (seen.has(site)) throw new Error(`${record.sample}: duplicate mutation site ${site}`);
        seen.add(site);
        if (!PREFERRED_CODONS[targetAa]) throw new Error(`${record.sample}: unsupported target amino acid ${targetAa}`);
        if (site < 1 || site > originalAa.length) {
          throw new Error(`${record.sample}: mutation site ${site} outside AA length ${originalAa.length}`);
        }
        const observed = originalAa[site - 1];
        if (observed !== wt) throw new Error(`${record.sample}: site ${site} expected WT ${wt}, observed ${observed}`);
        const codonStart = (site - 1) * 3;
        const originalCodon = originalDna.slice(codonStart, codonStart + 3);
        const preferredCodon = PREFERRED_CODONS[targetAa];
        mutantDna.splice(codonStart, 3, ...preferredCodon.split(""));
        expectedAa[site - 1] = targetAa;
        codonRows.push({
          output_name: outputName,
          source_name: record.sample,
          mutation: `${wt}${site}${targetAa}`,
          aa_position: String(site),
          dna_position_start_1based: String(cdsStart + codonStart),
          dna_position_end_1based: String(cdsStart + codonStart + 2),
          original_codon: originalCodon,
          preferred_codon: preferredCodon,
        });
      });
      const mutantDnaText = mutantDna.join("");
      const mutantAa = translate(mutantDnaText);
      if (mutantAa !== expectedAa.join("")) {
        throw new Error(`${record.sample}: translated mutant does not match requested AA mutations`);
      }
      const target = selectTarget(targets, record.sample, outputName);
      const targetMatch = compareToTarget(mutantDnaText, mutantAa, target.sequence);
      const status = targetMatch === "" || targetMatch === "True" ? "OK" : "TARGET_MISMATCH";
      const label = mutationLabel(record);
      results.push({
        outputName,
        sourceName: record.sample,
        mutationLabel: label,
        dna: mutantDnaText,
        aminoAcids: mutantAa,
        targetName: target.name,
        targetSequence: target.sequence,
        targetMatch,
        status,
        changedDnaPositions: diffPositions(originalDna, mutantDnaText),
        changedAaPositions: diffPositions(originalAa, mutantAa),
        fastaHeader: `${outputName} | source=${record.sample} | mutations=${label} | length=${mutantDnaText.length}`,
      });
    });

    return { originalDna, originalAa, results, codonRows };
  }

  function formatCsv(rows, columns) {
    const escapeCell = (value) => {
      const text = String(value == null ? "" : value);
      return /[",\n]/.test(text) ? `"${text.replace(/"/g, '""')}"` : text;
    };
    return [columns.join(","), ...rows.map((row) => columns.map((col) => escapeCell(row[col])).join(","))].join("\n") + "\n";
  }

  return {
    GENETIC_CODE,
    PREFERRED_CODONS,
    normalizeSequence,
    parseFasta,
    parseCsv,
    parseMutations,
    parseRange,
    parseSnapGene,
    parseFeaturesXml,
    appendFeaturesXml,
    buildSnapGeneFile,
    makeSnapGeneMutantFiles,
    isDna,
    translate,
    forceStartMet,
    wrapFasta,
    formatFasta,
    diffPositions,
    runMutation,
    formatCsv,
  };
});
