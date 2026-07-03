from __future__ import annotations

import contextlib
import csv
import io
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts import mutate_gene_preferred_codons as mutator


class MutateGenePreferredCodonsTests(unittest.TestCase):
    def make_snapgene(self, path: Path) -> None:
        sequence_payload = b"\x00ATGAAA"
        features_payload = b'<?xml version="1.0"?><Features><Feature name="geneA" type="CDS"><Segment range="1-6"/></Feature></Features>'
        path.write_bytes(
            b"\x09\x00\x00\x00\x0eSnapGene\x00\x01\x00\x0f\x00\x14"
            + bytes([0])
            + len(sequence_payload).to_bytes(4, "big")
            + sequence_payload
            + bytes([10])
            + len(features_payload).to_bytes(4, "big")
            + features_payload
        )

    def test_snapgene_input_requires_feature_or_range(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            snapgene = root / "plasmid.dna"
            self.make_snapgene(snapgene)

            with self.assertRaisesRegex(ValueError, "--feature-name or --cds-range"):
                mutator.load_input_dna(snapgene)

    def test_list_features_does_not_require_mutation_arguments(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            snapgene = root / "plasmid.dna"
            self.make_snapgene(snapgene)
            output = io.StringIO()

            with contextlib.redirect_stdout(output):
                result = mutator.main(["--input-dna", str(snapgene), "--list-features"])

            self.assertEqual(result, 0)
            self.assertIn("geneA,CDS,1-6", output.getvalue())

    def test_generates_numbered_individual_and_merged_fastas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "original.fasta"
            targets = root / "targets.fasta"
            mutations = root / "mutations.csv"
            outdir = root / "out"

            source.write_text(">WT\nATGAAATCTGCG\n", encoding="ascii")
            targets.write_text(
                ">sample-a\nMTPA\n>sample-b\nMKSK\n",
                encoding="ascii",
            )
            mutations.write_text(
                "\n".join(
                    [
                        "fasta_name,sites,wt_list,AS_list",
                        "sample-a,\"[2, 3]\",\"['K', 'S']\",\"['T', 'P']\"",
                        "sample-b,\"[4]\",\"['A']\",\"['K']\"",
                    ]
                )
                + "\n",
                encoding="ascii",
            )

            result = mutator.main(
                [
                    "--input-dna",
                    str(source),
                    "--target-sequence",
                    str(targets),
                    "--mutations",
                    str(mutations),
                    "--outdir",
                    str(outdir),
                    "--prefix",
                    "LEH178",
                    "--output-mode",
                    "both",
                ]
            )

            self.assertEqual(result, 0)
            self.assertEqual(
                (outdir / "individual" / "LEH178-1.fasta").read_text(encoding="ascii"),
                ">LEH178-1 | source=sample-a | mutations=K2T,S3P | length=12\nATGACCCCGGCG\n",
            )
            self.assertEqual(
                (outdir / "individual" / "LEH178-2.fasta").read_text(encoding="ascii"),
                ">LEH178-2 | source=sample-b | mutations=A4K | length=12\nATGAAATCTAAA\n",
            )
            merged = (outdir / "LEH178_mutants_merged.fasta").read_text(encoding="ascii")
            self.assertIn(">LEH178-1 | source=sample-a", merged)
            self.assertIn(">LEH178-2 | source=sample-b", merged)

            with (outdir / "mutation_validation_summary.csv").open(newline="", encoding="ascii") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual([row["target_match"] for row in rows], ["True", "True"])
            self.assertEqual([row["status"] for row in rows], ["OK", "OK"])

    def test_can_force_first_codon_to_met_without_shifting_sites(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "original.fasta"
            targets = root / "targets.fasta"
            mutations = root / "mutations.csv"
            outdir = root / "out"

            source.write_text(">WT\nGCGAAATCT\n", encoding="ascii")
            targets.write_text(">sample-a\nMTS\n", encoding="ascii")
            mutations.write_text(
                "fasta_name,sites,wt_list,AS_list\nsample-a,\"[2]\",\"['K']\",\"['T']\"\n",
                encoding="ascii",
            )

            result = mutator.main(
                [
                    "--input-dna",
                    str(source),
                    "--target-sequence",
                    str(targets),
                    "--mutations",
                    str(mutations),
                    "--outdir",
                    str(outdir),
                    "--force-start-met",
                ]
            )

            self.assertEqual(result, 0)
            self.assertEqual(
                (outdir / "individual" / "mutant-1.fasta").read_text(encoding="ascii"),
                ">mutant-1 | source=sample-a | mutations=K2T | length=9\nATGACCTCT\n",
            )
            with (outdir / "mutation_validation_summary.csv").open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]["target_match"], "True")

    def test_individual_mode_does_not_write_merged_fasta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "original.fasta"
            mutations = root / "mutations.csv"
            outdir = root / "out"

            source.write_text(">WT\nATGAAATCTGCG\n", encoding="ascii")
            mutations.write_text(
                "\n".join(
                    [
                        "fasta_name,sites,wt_list,AS_list",
                        "sample-a,\"[2]\",\"['K']\",\"['T']\"",
                    ]
                )
                + "\n",
                encoding="ascii",
            )

            result = mutator.main(
                [
                    "--input-dna",
                    str(source),
                    "--mutations",
                    str(mutations),
                    "--outdir",
                    str(outdir),
                    "--output-mode",
                    "individual",
                ]
            )

            self.assertEqual(result, 0)
            self.assertTrue((outdir / "individual" / "mutant-1.fasta").exists())
            self.assertFalse((outdir / "mutants_merged.fasta").exists())


if __name__ == "__main__":
    sys.exit(unittest.main())
