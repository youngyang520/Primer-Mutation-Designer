#!/usr/bin/env python3
"""Mutate a coding DNA sequence with built-in E. coli preferred codons."""

from __future__ import annotations

import argparse
import ast
import csv
import re
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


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


# Green-highlighted preferred codons from the supplied E. coli codon table.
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


DNA_ALPHABET = set("ACGTN")
AA_ALPHABET = set("ABCDEFGHIKLMNPQRSTVWXYZ*")


@dataclass(frozen=True)
class FastaRecord:
    name: str
    sequence: str


@dataclass(frozen=True)
class MutationRecord:
    sample: str
    sites: list[int]
    wt_list: list[str]
    target_list: list[str]


@dataclass(frozen=True)
class FeatureInfo:
    name: str
    feature_type: str
    ranges: list[str]


@dataclass(frozen=True)
class MutantResult:
    output_name: str
    source_name: str
    mutation_label: str
    dna: str
    amino_acids: str
    status: str
    target_match: str
    target_name: str
    alignment_path: Path


def normalize_sequence(text: str) -> str:
    return re.sub(r"[^A-Za-z*/]", "", text).upper().replace("U", "T")


def read_fasta_records(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    name: str | None = None
    chunks: list[str] = []
    saw_header = False
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            saw_header = True
            if name is not None:
                records.append(FastaRecord(name, normalize_sequence("".join(chunks))))
            name = line[1:].strip().split()[0] or path.stem
            chunks = []
        else:
            chunks.append(line)
    if saw_header:
        if name is not None:
            records.append(FastaRecord(name, normalize_sequence("".join(chunks))))
    else:
        sequence = normalize_sequence(path.read_text(encoding="utf-8", errors="replace"))
        records.append(FastaRecord(path.stem, sequence))
    return records


def wrap_fasta(sequence: str, width: int = 70) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def format_fasta(record_name: str, sequence: str) -> str:
    return f">{record_name}\n{wrap_fasta(sequence)}\n"


def is_dna(sequence: str) -> bool:
    return bool(sequence) and set(sequence) <= DNA_ALPHABET


def parse_range(range_text: str) -> tuple[int, int]:
    match = re.fullmatch(r"\s*(\d+)\s*[-:]\s*(\d+)\s*", range_text)
    if not match:
        raise ValueError(f"Invalid range {range_text!r}; use START-END")
    start, end = int(match.group(1)), int(match.group(2))
    if start < 1 or end < start:
        raise ValueError(f"Invalid range {range_text!r}; start must be <= end and 1-based")
    return start, end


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


def feature_range(features_xml: str, feature_name: str) -> tuple[int, int]:
    root = ET.fromstring(features_xml)
    for feature in root.findall("Feature"):
        if feature.attrib.get("name") != feature_name:
            continue
        segments = feature.findall("Segment")
        if len(segments) != 1:
            raise ValueError(f"Expected one segment for {feature_name}, found {len(segments)}")
        return parse_range(segments[0].attrib["range"])
    raise ValueError(f"Feature {feature_name!r} not found")


def list_features(features_xml: str) -> list[FeatureInfo]:
    root = ET.fromstring(features_xml)
    return [
        FeatureInfo(
            name=feature.attrib.get("name", ""),
            feature_type=feature.attrib.get("type", ""),
            ranges=[segment.attrib.get("range", "") for segment in feature.findall("Segment")],
        )
        for feature in root.findall("Feature")
    ]


def load_input_dna(
    path: Path,
    *,
    cds_range: str | None = None,
    feature_name: str | None = None,
    include_upstream_met: bool = False,
    whole_sequence: bool = False,
) -> tuple[str, str, int, int]:
    if path.suffix.lower() == ".dna":
        sequence, features_xml = read_snapgene(path)
        source_name = feature_name or path.stem
        if cds_range:
            start, end = parse_range(cds_range)
        elif feature_name:
            start, end = feature_range(features_xml, feature_name)
        elif whole_sequence:
            start, end = 1, len(sequence)
        else:
            feature_hint = ", ".join(
                f"{feature.name}({';'.join(feature.ranges)})"
                for feature in list_features(features_xml)[:8]
                if feature.name
            )
            raise ValueError(
                "SnapGene .dna input contains a full plasmid. Specify --feature-name or "
                "--cds-range to select the coding gene sequence, or pass --whole-sequence "
                f"intentionally. Available features include: {feature_hint}"
            )
        if include_upstream_met and start > 3:
            upstream = sequence[start - 4 : start - 1]
            if GENETIC_CODE.get(upstream) == "M":
                start -= 3
        dna = sequence[start - 1 : end]
    else:
        records = read_fasta_records(path)
        if not records:
            raise ValueError(f"No sequence found in {path}")
        source_name = records[0].name
        dna = records[0].sequence
        start, end = 1, len(dna)

    if not is_dna(dna):
        raise ValueError(f"Input sequence contains non-DNA characters: {path}")
    if len(dna) % 3:
        raise ValueError(f"Input coding DNA length must be divisible by 3, got {len(dna)}")
    return source_name, dna, start, end


def translate(dna: str) -> str:
    amino_acids = []
    for i in range(0, len(dna), 3):
        codon = dna[i : i + 3]
        try:
            amino_acids.append(GENETIC_CODE[codon])
        except KeyError as exc:
            raise ValueError(f"Unsupported codon {codon!r} at codon {i // 3 + 1}") from exc
    return "".join(amino_acids)


def force_start_met(dna: str) -> str:
    if len(dna) < 3:
        raise ValueError("Cannot force start Met on a sequence shorter than one codon")
    return "ATG" + dna[3:]


def list_from_cell(value: str) -> list:
    parsed = ast.literal_eval(value)
    if not isinstance(parsed, list):
        raise ValueError(f"Expected list value, got {value!r}")
    return parsed


def parse_mutations(path: Path) -> list[MutationRecord]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        fieldnames = set(reader.fieldnames or [])
    if not rows:
        return []

    if {"fasta_name", "sites", "wt_list", "AS_list"} <= fieldnames:
        return [
            MutationRecord(
                sample=row["fasta_name"],
                sites=[int(site) for site in list_from_cell(row["sites"])],
                wt_list=[str(aa).upper() for aa in list_from_cell(row["wt_list"])],
                target_list=[str(aa).upper() for aa in list_from_cell(row["AS_list"])],
            )
            for row in rows
        ]

    sample_col = first_existing(fieldnames, ["sample", "fasta_name", "name", "id"], required=False)
    site_col = first_existing(fieldnames, ["site", "sites", "position", "aa_position"])
    wt_col = first_existing(fieldnames, ["wt", "wt_aa", "from", "original_aa"])
    target_col = first_existing(fieldnames, ["target", "target_aa", "mut_aa", "to", "AS"])

    grouped: dict[str, MutationRecord] = {}
    order: list[str] = []
    for index, row in enumerate(rows, start=1):
        sample = row[sample_col] if sample_col else f"mutant-{index}"
        if sample not in grouped:
            grouped[sample] = MutationRecord(sample=sample, sites=[], wt_list=[], target_list=[])
            order.append(sample)
        grouped[sample].sites.append(int(row[site_col]))
        grouped[sample].wt_list.append(row[wt_col].strip().upper())
        grouped[sample].target_list.append(row[target_col].strip().upper())
    return [grouped[sample] for sample in order]


def first_existing(fieldnames: set[str], candidates: Sequence[str], required: bool = True) -> str:
    for candidate in candidates:
        if candidate in fieldnames:
            return candidate
    if required:
        raise ValueError(f"Mutation table missing one of these columns: {', '.join(candidates)}")
    return ""


def mutation_label(record: MutationRecord) -> str:
    return ",".join(
        f"{wt}{site}{target}"
        for site, wt, target in zip(record.sites, record.wt_list, record.target_list)
    )


def load_target_records(target_sequence: Path | None, target_dir: Path | None) -> dict[str, str]:
    targets: dict[str, str] = {}
    if target_sequence:
        for record in read_fasta_records(target_sequence):
            targets[record.name] = record.sequence.split("/")[0]
    if target_dir:
        for path in sorted(target_dir.glob("*.fasta")):
            for record in read_fasta_records(path):
                targets[record.name] = record.sequence.split("/")[0]
    return targets


def select_target(
    targets: dict[str, str],
    *,
    sample_name: str,
    output_name: str,
) -> tuple[str, str]:
    if not targets:
        return "", ""
    if sample_name in targets:
        return sample_name, targets[sample_name]
    if output_name in targets:
        return output_name, targets[output_name]
    if len(targets) == 1:
        name, sequence = next(iter(targets.items()))
        return name, sequence
    return "", ""


def compare_to_target(mutant_dna: str, mutant_aa: str, target: str) -> str:
    if not target:
        return ""
    if is_dna(target):
        return str(mutant_dna == target)
    if set(target) <= AA_ALPHABET:
        return str(mutant_aa == target)
    return "False"


def diff_positions(left: str, right: str) -> str:
    if len(left) != len(right):
        return f"length mismatch {len(left)} vs {len(right)}"
    return ";".join(str(i + 1) for i, (a, b) in enumerate(zip(left, right)) if a != b)


def alignment_block(label_a: str, seq_a: str, label_b: str, seq_b: str, width: int = 70) -> str:
    lines = [f"{label_a} vs {label_b}", f"lengths: {len(seq_a)} / {len(seq_b)}"]
    limit = max(len(seq_a), len(seq_b))
    for start in range(0, limit, width):
        part_a = seq_a[start : start + width]
        part_b = seq_b[start : start + width]
        marker = "".join("|" if a == b else " " for a, b in zip(part_a, part_b))
        lines.extend(
            [
                f"{label_a:<12} {part_a}",
                f"{'':12} {marker}",
                f"{label_b:<12} {part_b}",
                "",
            ]
        )
    return "\n".join(lines).rstrip() + "\n"


def write_alignment(
    path: Path,
    *,
    original_dna: str,
    original_aa: str,
    mutant_dna: str,
    mutant_aa: str,
    target_name: str,
    target_sequence: str,
) -> None:
    parts = [
        alignment_block("originalDNA", original_dna, "mutantDNA", mutant_dna),
        alignment_block("originalAA", original_aa, "mutantAA", mutant_aa),
    ]
    if target_sequence:
        label = f"target:{target_name}" if target_name else "target"
        if is_dna(target_sequence):
            parts.append(alignment_block("mutantDNA", mutant_dna, label, target_sequence))
        else:
            parts.append(alignment_block("mutantAA", mutant_aa, label, target_sequence))
    path.write_text("\n".join(parts), encoding="ascii")


def make_mutants(
    *,
    source_name: str,
    original_dna: str,
    cds_start: int,
    records: Iterable[MutationRecord],
    targets: dict[str, str],
    prefix: str,
    outdir: Path,
) -> tuple[list[MutantResult], list[dict[str, str]]]:
    original_aa = translate(original_dna)
    individual_dir = outdir / "individual"
    alignment_dir = outdir / "alignments"
    individual_dir.mkdir(parents=True, exist_ok=True)
    alignment_dir.mkdir(parents=True, exist_ok=True)
    results: list[MutantResult] = []
    codon_rows: list[dict[str, str]] = []

    for index, record in enumerate(records, start=1):
        if not (len(record.sites) == len(record.wt_list) == len(record.target_list)):
            raise ValueError(f"Uneven mutation lists for {record.sample}")
        output_name = f"{prefix}-{index}" if prefix else f"mutant-{index}"
        mutant_dna = list(original_dna)
        expected_aa = list(original_aa)
        seen_sites: set[int] = set()

        for site, expected_wt, target_aa in zip(record.sites, record.wt_list, record.target_list):
            if site in seen_sites:
                raise ValueError(f"{record.sample}: duplicate mutation site {site}")
            seen_sites.add(site)
            if target_aa not in PREFERRED_CODONS:
                raise ValueError(f"{record.sample}: unsupported target amino acid {target_aa!r}")
            if site < 1 or site > len(original_aa):
                raise ValueError(f"{record.sample}: mutation site {site} outside AA length {len(original_aa)}")
            observed_wt = original_aa[site - 1]
            if observed_wt != expected_wt:
                raise ValueError(
                    f"{record.sample}: site {site} expected WT {expected_wt}, observed {observed_wt}"
                )

            codon_start = (site - 1) * 3
            original_codon = original_dna[codon_start : codon_start + 3]
            preferred_codon = PREFERRED_CODONS[target_aa]
            mutant_dna[codon_start : codon_start + 3] = list(preferred_codon)
            expected_aa[site - 1] = target_aa
            codon_rows.append(
                {
                    "output_name": output_name,
                    "source_name": record.sample,
                    "mutation": f"{expected_wt}{site}{target_aa}",
                    "aa_position": str(site),
                    "dna_position_start_1based": str(cds_start + codon_start),
                    "dna_position_end_1based": str(cds_start + codon_start + 2),
                    "original_codon": original_codon,
                    "preferred_codon": preferred_codon,
                }
            )

        mutant_dna_text = "".join(mutant_dna)
        mutant_aa = translate(mutant_dna_text)
        if mutant_aa != "".join(expected_aa):
            raise ValueError(f"{record.sample}: translated mutant does not match requested AA mutations")

        target_name, target_sequence = select_target(
            targets,
            sample_name=record.sample,
            output_name=output_name,
        )
        target_match = compare_to_target(mutant_dna_text, mutant_aa, target_sequence)
        status = "OK" if target_match in {"", "True"} else "TARGET_MISMATCH"
        alignment_path = alignment_dir / f"{output_name}_alignment.txt"
        write_alignment(
            alignment_path,
            original_dna=original_dna,
            original_aa=original_aa,
            mutant_dna=mutant_dna_text,
            mutant_aa=mutant_aa,
            target_name=target_name,
            target_sequence=target_sequence,
        )
        result = MutantResult(
            output_name=output_name,
            source_name=record.sample,
            mutation_label=mutation_label(record),
            dna=mutant_dna_text,
            amino_acids=mutant_aa,
            status=status,
            target_match=target_match,
            target_name=target_name,
            alignment_path=alignment_path,
        )
        results.append(result)
        header = (
            f"{output_name} | source={record.sample} | mutations={result.mutation_label} "
            f"| length={len(mutant_dna_text)}"
        )
        (individual_dir / f"{output_name}.fasta").write_text(
            format_fasta(header, mutant_dna_text),
            encoding="ascii",
        )

    (outdir / "original_sequence.fasta").write_text(
        format_fasta(f"{source_name} | original | length={len(original_dna)}", original_dna),
        encoding="ascii",
    )
    (outdir / "translated_amino_acids.fasta").write_text(
        "".join(
            format_fasta(
                f"{result.output_name} | source={result.source_name} | mutations={result.mutation_label}",
                result.amino_acids,
            )
            for result in results
        ),
        encoding="ascii",
    )
    return results, codon_rows


def write_merged_fasta(path: Path, results: Iterable[MutantResult]) -> None:
    text = "".join(
        format_fasta(
            (
                f"{result.output_name} | source={result.source_name} "
                f"| mutations={result.mutation_label} | length={len(result.dna)}"
            ),
            result.dna,
        )
        for result in results
    )
    path.write_text(text, encoding="ascii")


def write_csv(path: Path, rows: list[dict[str, str]], fieldnames: Sequence[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate preferred-codon DNA mutants and validation alignments."
    )
    parser.add_argument("--input-dna", type=Path, required=True, help="Original coding DNA FASTA/plain file or SnapGene .dna")
    parser.add_argument("--target-sequence", type=Path, help="Optional expected target FASTA/plain file")
    parser.add_argument("--target-dir", type=Path, help="Optional directory of expected target FASTA files")
    parser.add_argument("--mutations", type=Path, help="Mutation table CSV")
    parser.add_argument("--outdir", type=Path, help="Output directory")
    parser.add_argument("--prefix", default="mutant", help="Output FASTA prefix, e.g. LEH178")
    parser.add_argument(
        "--output-mode",
        choices=["individual", "merged", "both"],
        default="both",
        help="Write individual FASTA files, a merged FASTA, or both",
    )
    parser.add_argument("--feature-name", help="Feature name to extract from SnapGene .dna")
    parser.add_argument("--cds-range", help="1-based coding DNA range to extract, e.g. 5205-5651")
    parser.add_argument(
        "--whole-sequence",
        action="store_true",
        help="Treat an entire .dna sequence as coding DNA. Usually only useful for non-plasmid files.",
    )
    parser.add_argument(
        "--list-features",
        action="store_true",
        help="List SnapGene features in --input-dna and exit.",
    )
    parser.add_argument(
        "--include-upstream-met",
        action="store_true",
        help="For SnapGene feature extraction, include an immediately upstream ATG codon if present",
    )
    parser.add_argument(
        "--force-start-met",
        action="store_true",
        help="Replace the first CDS codon with ATG without shifting amino-acid numbering.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.list_features:
        if args.input_dna.suffix.lower() != ".dna":
            parser.error("--list-features only works with SnapGene .dna input")
        _, features_xml = read_snapgene(args.input_dna)
        print("name,type,ranges")
        for feature in list_features(features_xml):
            print(f"{feature.name},{feature.feature_type},{';'.join(feature.ranges)}")
        return 0

    if args.mutations is None:
        parser.error("--mutations is required unless --list-features is used")
    if args.outdir is None:
        parser.error("--outdir is required unless --list-features is used")

    source_name, original_dna, cds_start, cds_end = load_input_dna(
        args.input_dna,
        cds_range=args.cds_range,
        feature_name=args.feature_name,
        include_upstream_met=args.include_upstream_met,
        whole_sequence=args.whole_sequence,
    )
    if args.force_start_met:
        original_dna = force_start_met(original_dna)
    records = parse_mutations(args.mutations)
    if not records:
        raise ValueError("Mutation table has no rows")
    targets = load_target_records(args.target_sequence, args.target_dir)

    args.outdir.mkdir(parents=True, exist_ok=True)
    results, codon_rows = make_mutants(
        source_name=source_name,
        original_dna=original_dna,
        cds_start=cds_start,
        records=records,
        targets=targets,
        prefix=args.prefix,
        outdir=args.outdir,
    )

    if args.output_mode in {"merged", "both"}:
        merged_name = f"{args.prefix}_mutants_merged.fasta" if args.prefix else "mutants_merged.fasta"
        write_merged_fasta(args.outdir / merged_name, results)
    if args.output_mode == "merged":
        for fasta in (args.outdir / "individual").glob("*.fasta"):
            fasta.unlink()

    validation_rows = [
        {
            "output_name": result.output_name,
            "source_name": result.source_name,
            "mutations": result.mutation_label,
            "dna_length": str(len(result.dna)),
            "aa_length": str(len(result.amino_acids)),
            "changed_dna_positions_vs_original": diff_positions(original_dna, result.dna),
            "changed_aa_positions_vs_original": diff_positions(translate(original_dna), result.amino_acids),
            "target_name": result.target_name,
            "target_match": result.target_match,
            "status": result.status,
            "alignment_file": result.alignment_path.relative_to(args.outdir).as_posix(),
        }
        for result in results
    ]
    write_csv(
        args.outdir / "mutation_validation_summary.csv",
        validation_rows,
        [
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
            "alignment_file",
        ],
    )
    write_csv(
        args.outdir / "mutation_codon_summary.csv",
        codon_rows,
        [
            "output_name",
            "source_name",
            "mutation",
            "aa_position",
            "dna_position_start_1based",
            "dna_position_end_1based",
            "original_codon",
            "preferred_codon",
        ],
    )

    print(f"Original CDS: {cds_start}-{cds_end}; {len(original_dna)} nt; {len(translate(original_dna))} aa")
    print(f"Mutant sequences: {len(results)}")
    print(args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
