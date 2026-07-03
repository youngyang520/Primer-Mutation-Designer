# Primer Mutation Designer

Local web and command-line tools for preferred-codon mutation design.

## Features

- Read coding DNA from FASTA/plain text or SnapGene `.dna` files.
- Parse mutation CSV files in `fasta_name,sites,wt_list,AS_list` format.
- Use the built-in preferred codon table for *E. coli*.
- Generate individual FASTA files, merged FASTA files, translated amino-acid FASTA files, and validation CSV files.
- In the web app, visualize mutation validation, codon replacement, and sequence alignments.
- For SnapGene inputs, export annotated mutant `.dna` files with new gene and mutation-site features.

## Web App

Open:

```text
web/index.html
```

The app runs locally in the browser and does not upload sequence files.

## Command Line

Example:

```powershell
python scripts/mutate_gene_preferred_codons.py `
  --input-dna "input.dna" `
  --feature-name "PvEH1-Z6" `
  --force-start-met `
  --target-dir "targets" `
  --mutations "mutations_all_per_sequence.csv" `
  --outdir "output_dir" `
  --prefix R2-M6 `
  --output-mode both
```

## Tests

```powershell
python -m unittest tests.test_mutate_gene_preferred_codons
node tests/web_core_smoke.js
```
