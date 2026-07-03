# Primer Mutation Designer

Local web and command-line tools for preferred-codon mutation design.

## 程序简介

Primer Mutation Designer 是一个用于基因定点突变设计的本地工具。程序可读取 SnapGene `.dna`、FASTA 或纯 DNA 序列文件，根据突变位点表自动使用内置的大肠杆菌首选密码子生成突变后的目的基因序列，并将结果与目标序列进行校验。

项目包含网页界面和命令行脚本。网页界面支持可视化选择 SnapGene feature、查看突变位点、比对原始序列/突变序列/目标序列，并下载 FASTA、校验表和带注释的突变 `.dna` 文件。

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
