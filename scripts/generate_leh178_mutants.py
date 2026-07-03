#!/usr/bin/env python3
"""Generate LEH178 mutant coding DNA and amino-acid FASTA files."""

from __future__ import annotations

import argparse
import ast
import csv
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path


GENETIC_CODE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}


# Green-highlighted preferred codons from the supplied E. coli codon table PDF.
PREFERRED_CODONS = {
    "F": "TTT",
    "L": "CTG",
    "S": "AGC",
    "Y": "TAT",
    "C": "TGC",
    "*": "TAA",
    "W": "TGG",
    "P": "CCG",
    "H": "CAT",
    "Q": "CAG",
    "R": "CGC",
    "I": "ATT",
    "T": "ACC",
    "N": "AAC",
    "K": "AAA",
    "M": "ATG",
    "V": "GTG",
    "A": "GCG",
    "D": "GAT",
    "E": "GAA",
    "G": "GGC",
}


@dataclass(frozen=True)
class MutationRecord:
    sample: str
    sites: list[int]
    wt_list: list[str]
    target_list: list[str]


def read_snapgene(path: Path) -> tuple[str, str]:
    data = path.read_bytes()
    i = 0
    sequence = None
    features_xml = None
    while i < len(data):
        if i + 5 > len(data):
            raise ValueError(f"Truncated SnapGene packet header at byte {i}")
        packet_type = data[i]
        length = int.from_bytes(data[i + 1 : i + 5], "big")
        payload = data[i + 5 : i + 5 + length]
        if len(payload) != length:
            raise ValueError(f"Truncated SnapGene packet payload at byte {i}")
        if packet_type == 0:
            sequence = payload[1:].decode("ascii").upper()
        elif packet_type == 10:
            features_xml = payload.decode("utf-8", errors="replace")
        i += 5 + length
    if sequence is None:
        raise ValueError("No sequence packet found in SnapGene file")
    if features_xml is None:
        raise ValueError("No feature packet found in SnapGene file")
    return sequence, features_xml


def parse_segment_range(range_text: str) -> tuple[int, int]:
    start_text, end_text = range_text.split("-", 1)
    return int(start_text), int(end_text)


def locate_cds(sequence: str, features_xml: str, feature_name: str) -> tuple[int, int, str]:
    root = ET.fromstring(features_xml)
    feature = None
    for item in root.findall("Feature"):
        if item.attrib.get("name") == feature_name:
            feature = item
            break
    if feature is None:
        raise ValueError(f"Feature {feature_name!r} not found")

    segments = feature.findall("Segment")
    if len(segments) != 1:
        raise ValueError(f"Expected one segment for {feature_name}, found {len(segments)}")
    feature_start, feature_end = parse_segment_range(segments[0].attrib["range"])

    # The mutation table and supplied amino-acid FASTA use a 149-aa numbering
    # that includes the immediately upstream ATG before the LEH178 feature.
    cds_start = feature_start
    upstream_start = feature_start - 3
    if upstream_start >= 1:
        upstream_codon = sequence[upstream_start - 1 : feature_start - 1]
        if GENETIC_CODE.get(upstream_codon) == "M":
            cds_start = upstream_start

    cds = sequence[cds_start - 1 : feature_end]
    if len(cds) % 3:
        raise ValueError(f"CDS length is not divisible by 3: {len(cds)}")
    return cds_start, feature_end, cds


def translate(dna: str) -> str:
    amino_acids = []
    for i in range(0, len(dna), 3):
        codon = dna[i : i + 3]
        try:
            amino_acids.append(GENETIC_CODE[codon])
        except KeyError as exc:
            raise ValueError(f"Unsupported codon {codon!r} at codon {i // 3 + 1}") from exc
    return "".join(amino_acids)


def parse_mutations(path: Path) -> list[MutationRecord]:
    records = []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"fasta_name", "sites", "wt_list", "AS_list"}
        if set(reader.fieldnames or []) != required:
            missing = required - set(reader.fieldnames or [])
            raise ValueError(f"Unexpected mutation CSV columns; missing {sorted(missing)}")
        for row in reader:
            records.append(
                MutationRecord(
                    sample=row["fasta_name"],
                    sites=list(ast.literal_eval(row["sites"])),
                    wt_list=list(ast.literal_eval(row["wt_list"])),
                    target_list=list(ast.literal_eval(row["AS_list"])),
                )
            )
    return records


def wrap_fasta(sequence: str, width: int = 70) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def read_fasta_sequence(path: Path) -> str:
    return "".join(
        line.strip()
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
        if line.strip() and not line.startswith(">")
    )


def mutation_label(record: MutationRecord) -> str:
    return ",".join(
        f"{wt}{site}{target}"
        for site, wt, target in zip(record.sites, record.wt_list, record.target_list)
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dna", type=Path, required=True)
    parser.add_argument("--mutations", type=Path, required=True)
    parser.add_argument("--sample-fasta-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--feature-name", default="LEH178")
    args = parser.parse_args()

    vector_sequence, features_xml = read_snapgene(args.dna)
    cds_start, cds_end, wt_cds = locate_cds(vector_sequence, features_xml, args.feature_name)
    wt_aa = translate(wt_cds)
    records = parse_mutations(args.mutations)

    args.outdir.mkdir(parents=True, exist_ok=True)
    aa_fasta_lines = []
    dna_fasta_lines = []
    summary_rows = []
    validation_rows = []

    for record in records:
        if not (len(record.sites) == len(record.wt_list) == len(record.target_list)):
            raise ValueError(f"Uneven mutation lists for {record.sample}")

        mutant_cds = list(wt_cds)
        mutated_codons = []
        for site, expected_wt, target_aa in zip(record.sites, record.wt_list, record.target_list):
            if site < 1 or site > len(wt_aa):
                raise ValueError(f"{record.sample}: mutation site {site} outside AA length {len(wt_aa)}")
            observed_wt = wt_aa[site - 1]
            if observed_wt != expected_wt:
                raise ValueError(
                    f"{record.sample}: site {site} expected WT {expected_wt}, observed {observed_wt}"
                )
            preferred_codon = PREFERRED_CODONS[target_aa]
            codon_start = (site - 1) * 3
            original_codon = wt_cds[codon_start : codon_start + 3]
            mutant_cds[codon_start : codon_start + 3] = list(preferred_codon)
            mutated_codons.append(f"{site}:{preferred_codon}")
            summary_rows.append(
                {
                    "sample": record.sample,
                    "mutation": f"{expected_wt}{site}{target_aa}",
                    "aa_position": site,
                    "vector_nt_start_1based": cds_start + codon_start,
                    "vector_nt_end_1based": cds_start + codon_start + 2,
                    "wt_aa": expected_wt,
                    "target_aa": target_aa,
                    "original_codon": original_codon,
                    "preferred_codon": preferred_codon,
                }
            )

        mutant_cds_text = "".join(mutant_cds)
        mutant_aa = translate(mutant_cds_text)
        label = mutation_label(record)
        codon_label = ",".join(mutated_codons)
        aa_fasta_lines.extend(
            [
                f">{record.sample} | mutations={label} | length={len(mutant_aa)}",
                wrap_fasta(mutant_aa),
            ]
        )
        dna_fasta_lines.extend(
            [
                (
                    f">{record.sample} | mutations={label} | preferred_codons={codon_label} "
                    f"| cds={cds_start}-{cds_end}"
                ),
                wrap_fasta(mutant_cds_text),
            ]
        )

        sample_fasta = args.sample_fasta_dir / f"{record.sample}.fasta"
        sample_found = sample_fasta.exists()
        sample_match = ""
        duplicate_parts_identical = ""
        sample_part_lengths = ""
        if sample_found:
            sample_text = read_fasta_sequence(sample_fasta)
            parts = sample_text.split("/")
            sample_part_lengths = ";".join(str(len(part)) for part in parts)
            sample_match = str(parts[0] == mutant_aa)
            duplicate_parts_identical = str(len(set(parts)) == 1)
        validation_rows.append(
            {
                "sample": record.sample,
                "generated_aa_length": len(mutant_aa),
                "sample_fasta_found": str(sample_found),
                "sample_part_lengths": sample_part_lengths,
                "first_part_matches_generated": sample_match,
                "duplicate_parts_identical": duplicate_parts_identical,
            }
        )

    aa_path = args.outdir / "LEH178_mutated_amino_acids.fasta"
    dna_path = args.outdir / "LEH178_mutated_coding_dna_preferred_codons.fasta"
    summary_path = args.outdir / "LEH178_mutation_codon_summary.csv"
    validation_path = args.outdir / "LEH178_validation_summary.csv"

    aa_path.write_text("\n".join(aa_fasta_lines) + "\n", encoding="ascii")
    dna_path.write_text("\n".join(dna_fasta_lines) + "\n", encoding="ascii")
    with summary_path.open("w", newline="", encoding="ascii") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]))
        writer.writeheader()
        writer.writerows(summary_rows)
    with validation_path.open("w", newline="", encoding="ascii") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(validation_rows[0]))
        writer.writeheader()
        writer.writerows(validation_rows)

    print(f"WT CDS: {cds_start}-{cds_end}; {len(wt_cds)} nt; {len(wt_aa)} aa")
    print(f"Mutants: {len(records)}")
    print(aa_path)
    print(dna_path)
    print(summary_path)
    print(validation_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
