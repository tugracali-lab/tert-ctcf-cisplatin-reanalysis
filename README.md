# TERT and CTCF expression in ovarian cancer cells exposed to cisplatin

This reanalysis examines baseline differences between cisplatin-sensitive A2780 cells and their resistant derivative A2780cis, and asks whether either gene responds to cisplatin. It combines two public RNA-seq experiments with a targeted analysis of chromatin accessibility at TERT exon 1.

## Findings

| Comparison | TERT | CTCF |
|---|---|---|
| Untreated A2780cis versus A2780 | 51% lower (adjusted p = 6.06 × 10⁻¹²) | 2% lower (adjusted p = 0.732) |
| A2780, 3 h at 200 µM versus control | 6% lower (adjusted p = 0.671) | 21% lower (adjusted p = 8.89 × 10⁻⁸) |
| A2780cis, 3 h at 200 µM versus control | 14% lower (adjusted p = 0.477) | 22% lower (adjusted p = 3.84 × 10⁻⁸) |
| A2780, 24 h at 10 µM versus vehicle | 35% lower (adjusted p = 0.261) | 8% lower (adjusted p = 0.665) |

Percentages are model estimates. The baseline TERT result reproduces Supplementary Table S6 of the [original study](https://doi.org/10.3390/ijms22115814). In the 3 h experiment (three replicates per group), the cell line × treatment interaction yielded adjusted p = 0.752 for TERT and 0.878 for CTCF. CTCFL was absent from the published count matrix by symbol and Ensembl ID. The independent 24 h experiment included three A2780 replicates per group. Dose and study differ between experiments, precluding a time-course interpretation.

![Normalized CTCF counts at three hours](GSE173201_CTCF.png)

Across all four GSE173201 ATAC-seq conditions, no published peak overlapped the candidate CTCF-binding interval (GRCh38 chr5:1294951–1294986, 1-based inclusive) or the window extending 1 kb on each side. The nearest peak was 3,264–3,452 intervening bases away. The interval corresponds to positions +4 through +39 relative to the translation start in [Renaud et al.](https://doi.org/10.1093/nar/gki989). Condition-level tracks provide descriptive signal profiles. CTCF occupancy and nascent TERT transcription were not measured.

## Reproduce the analyses

Run commands with the repository root as the working directory. The supplied figures and tables can also be viewed directly. Install dependencies once in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "GenomicRanges", "rtracklayer", "tximport", "ggplot2", "scales"))
```

1. **GSE173201 RNA-seq.** Download the [gene count matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE173nnn/GSE173201/suppl/GSE173201_DESEQ2_raw_counts.csv.gz) to the repository root. Keep the original filename and the supplied sample sheet `ornek_bilgisi.csv`. Run `Rscript --vanilla GSE173201_analiz.R` in a terminal. The script fits a DESeq2 cell-line-by-treatment model and exports eight target-gene results, three figures, and session information.
2. **GSE173201 ATAC-seq.** Download the BigWig (.bw) and peak (.narrowPeak.gz) files from each sample directory below into `ATAC/`, retaining original filenames. Run `Rscript --vanilla GSE173201_ATAC.R`. The two output tables report target overlap, BigWig coverage and mean signal over recorded bases, and nearest-peak distance.
3. **GSE310424 RNA-seq.** Run `Rscript --vanilla GSE310424_24saat.R`. The script downloads six RSEM gene-level files, imports estimated counts and effective lengths with tximport, and fits a treatment-only DESeq2 model. Outputs are written to `GSE310424_24saat/`.

| ATAC sample files | Condition |
|---|---|
| [GSM5261787](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5261nnn/GSM5261787/suppl/) | A2780 control |
| [GSM5261789](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5261nnn/GSM5261789/suppl/) | A2780 cisplatin |
| [GSM5261788](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5261nnn/GSM5261788/suppl/) | A2780cis control |
| [GSM5261790](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5261nnn/GSM5261790/suppl/) | A2780cis cisplatin |

GEO records: [GSE173201](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173201) and [GSE310424](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310424). Result CSVs use semicolon delimiters and decimal commas (R: `read.csv2()`). The root sample sheet uses comma delimiters (`read.csv()`).
