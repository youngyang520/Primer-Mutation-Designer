const assert = require("assert");
const core = require("../web/mutator_core.js");

function packet(type, payload) {
  const length = payload.length;
  const out = new Uint8Array(5 + length);
  out[0] = type;
  out[1] = (length >>> 24) & 0xff;
  out[2] = (length >>> 16) & 0xff;
  out[3] = (length >>> 8) & 0xff;
  out[4] = length & 0xff;
  out.set(payload, 5);
  return out;
}

function concat(parts) {
  const size = parts.reduce((sum, part) => sum + part.length, 0);
  const out = new Uint8Array(size);
  let offset = 0;
  for (const part of parts) {
    out.set(part, offset);
    offset += part.length;
  }
  return out.buffer;
}

const mutations = core.parseMutations(
  [
    "fasta_name,sites,wt_list,AS_list",
    "sample-a,\"[2, 3]\",\"['K', 'S']\",\"['T', 'P']\"",
    "sample-b,\"[4]\",\"['A']\",\"['K']\"",
  ].join("\n"),
);

assert.strictEqual(mutations.length, 2);
assert.deepStrictEqual(mutations[0].sites, [2, 3]);

const run = core.runMutation({
  originalDna: "ATGAAATCTGCG",
  records: mutations,
  targets: core.parseFasta(">sample-a\nMTPA\n>sample-b\nMKSK\n"),
  prefix: "LEH178",
});

assert.strictEqual(run.results[0].dna, "ATGACCCCGGCG");
assert.strictEqual(run.results[1].dna, "ATGAAATCTAAA");
assert.deepStrictEqual(
  run.results.map((result) => result.status),
  ["OK", "OK"],
);

const forced = core.runMutation({
  originalDna: "GCGAAATCT",
  records: core.parseMutations("fasta_name,sites,wt_list,AS_list\nsample-a,\"[2]\",\"['K']\",\"['T']\"\n"),
  targets: core.parseFasta(">sample-a\nMTS\n"),
  forceStartMet: true,
});
assert.strictEqual(forced.results[0].dna, "ATGACCTCT");
assert.strictEqual(forced.results[0].status, "OK");

const enc = new TextEncoder();
const snap = core.parseSnapGene(
  concat([
    packet(9, enc.encode("SnapGene\0\x01\0\x0f\0\x14")),
    packet(0, enc.encode("\0ATGAAATCTGCG")),
    packet(10, enc.encode('<?xml version="1.0"?><Features nextValidID="2"><Feature recentID="1" name="geneA" type="CDS"><Segment range="1-12"/></Feature></Features>')),
  ]),
);
assert.strictEqual(snap.sequence, "ATGAAATCTGCG");
assert.strictEqual(snap.features[0].name, "geneA");
assert.strictEqual(snap.features[0].ranges[0], "1-12");

const dnaFiles = core.makeSnapGeneMutantFiles(
  { ...snap, kind: "snapgene" },
  { ...run, cdsStart: 1, cdsEnd: 12 },
  {
    geneFeatureType: "CDS",
    siteFeatureType: "misc_feature",
    geneFeaturePrefix: "gene-mut",
  },
);
assert.strictEqual(dnaFiles.length, 2);
const reparsed = core.parseSnapGene(dnaFiles[0].bytes.buffer);
assert.strictEqual(reparsed.sequence, "ATGACCCCGGCG");
assert.ok(reparsed.features.some((feature) => feature.name === "gene-mut-1" && feature.type === "CDS"));
assert.ok(reparsed.features.some((feature) => feature.name === "K2T" && feature.ranges[0] === "4-6"));
assert.ok(reparsed.features.some((feature) => feature.name === "S3P" && feature.ranges[0] === "7-9"));

console.log("web core smoke tests passed");
