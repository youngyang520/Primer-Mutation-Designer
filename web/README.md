# 突变设计工作台

打开 `index.html` 即可使用。所有解析和突变计算都在浏览器本地完成。

## 输入

- 原始 DNA：支持 SnapGene `.dna`、FASTA、纯 DNA 文本。
- 突变表 CSV：支持 `fasta_name,sites,wt_list,AS_list` 格式。
- 目标 FASTA：可选择单个或多个 FASTA 文件，也可选择 FASTA 文件夹。

## SnapGene 选项

- `SnapGene feature`：选择目的基因 feature。
- `CDS range`：也可以手动填写 `start-end`。
- `包含上游 ATG`：适用于 LEH178 这种位点表包含上游单独 ATG 的编号方式。
- `首密码子设为 ATG`：适用于 PvEH/R2-M6 这种 feature 本体编号用于突变位点、但目标 FASTA 首位为 Met 的情况。

## DNA 注释输出

勾选 `输出突变后的 .dna 文件` 时，网页会基于输入的 SnapGene 文件生成每个突变体对应的 `.dna` 文件，并打包成 ZIP。

生成的 `.dna` 文件会保留原载体注释，并新增两类 feature：

- 突变后的目的基因 feature：名称为 `目的基因命名前缀-序号`。
- 突变位点 feature：名称为 `原氨基酸+位号+突变后氨基酸`，例如 `S19P`。

两类 feature 都可以在页面上选择 feature 类型。

## 输出

- 单独 FASTA：打包为 ZIP 下载。
- 合并 FASTA：一个 FASTA 文件包含全部突变 DNA 序列。
- 注释 `.dna`：每个突变体一个 SnapGene DNA 文件，打包为 ZIP。
- 氨基酸 FASTA。
- 校验 CSV。
- 密码子替换 CSV。
