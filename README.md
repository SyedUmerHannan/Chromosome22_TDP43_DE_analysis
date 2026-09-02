# Chromosome 22-Specific Gene Expression Analysis Following TDP-43 Knockout

[![MIT License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![RNA-seq Analysis](https://img.shields.io/badge/Analysis-RNA--seq-brightgreen)](https://en.wikipedia.org/wiki/RNA-seq)

## Overview

This repository contains a comprehensive bioinformatics pipeline for analyzing chromosome 22-specific gene expression changes following TDP-43 (TAR DNA-binding protein 43) knockout using RNA-seq data from the NCBI GEO database ([GSE136366](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136366)). 

TDP-43 is an RNA-binding protein implicated in neurodegenerative diseases including Amyotrophic Lateral Sclerosis (ALS) and Frontotemporal Dementia (FTD). This analysis identifies differentially expressed genes, enriched biological processes, and potential mechanistic links to ALS/FTD pathology with a specific focus on chromosome 22.

## Key Features

- ✅ **End-to-end RNA-seq pipeline** from raw sequencing data to publication-ready results
- ✅ **Chromosome 22-focused analysis** for targeted genomic investigation
- ✅ **Comprehensive quality control** at every step
- ✅ **Reproducible analysis** with detailed scripts and documentation
- ✅ **Functional enrichment analysis** using GO terms and KEGG pathways
- ✅ **Publication-quality visualizations** for results presentation

## Biological Context

### TDP-43 and Neurodegeneration
- **TDP-43** is a ubiquitously expressed nuclear protein that regulates transcription and RNA splicing
- Pathological TDP-43 aggregation is a hallmark of ALS, FTD, and other neurodegenerative diseases
- Knockout studies help identify TDP-43-regulated genes and downstream molecular mechanisms
- **Chromosome 22** contains several genes relevant to neurodegeneration

### Study Design
- **Dataset**: GSE136366 (published RNA-seq data)
- **Samples**: 3 biological replicates each of:
  - Wild-type (WT) control
  - TDP-43 knockout (KO)
- **Total**: 6 samples, paired-end sequencing
- **Comparison**: KO vs WT to identify TDP-43-dependent gene expression changes

## Repository Structure

```
Chromosome22_TDP43_DE_analysis/
├── Download Files           # Instructions for downloading reference data and raw reads
├── Quality Control          # QC pipeline scripts (FastQC, fastp, MultiQC)
├── Genome Alignment         # Read alignment and quantification (STAR, Salmon)
├── Differential Expression  # DESeq2 analysis for identifying DE genes
├── Gene Enrichment          # Functional annotation and pathway analysis
├── LICENSE                  # MIT License
└── README.md               # This file
```

## Pipeline Overview

### 1. **Download & Setup** (`Download Files`)
Prepares the computational environment and retrieves genomic reference data:
- Creates project directory structure
- Downloads human chromosome 22 genome sequence (GRCh38, Ensembl release 110)
- Retrieves gene annotations (GTF file)
- Extracts chromosome 22-specific transcriptome (cDNA)
- Downloads raw RNA-seq reads from GEO (GSE136366)

**Key outputs:**
- `references/Homo_sapiens.GRCh38.dna.chromosome.22.fa` - Chromosome 22 genome sequence
- `references/Homo_sapiens.GRCh38.110.chr22.gtf` - Gene annotations for chr22
- `references/transcriptome_chr22.fa` - Chr22 transcriptome (cDNA)
- `raw_data/` - Downloaded FASTQ files from GEO

### 2. **Quality Control** (`Quality Control`)
Assesses quality of raw sequencing data and trims low-quality reads:

**Step 2.1: Raw Data QC**
- Runs FastQC on raw FASTQ files
- Checks for quality scores, adapter contamination, overrepresented sequences

**Step 2.2: Read Trimming**
- Uses **fastp** for:
  - Adapter removal
  - Quality-based trimming (Phred score ≥ 20)
  - Length filtering (minimum 36 bp)
  - Overrepresentation analysis
- Generates HTML reports for each sample

**Step 2.3: Trimmed Data QC**
- Runs FastQC on trimmed reads
- Compares before/after trimming metrics
- Generates MultiQC combined report

**Key outputs:**
- `qc_reports/fastqc_raw/` - FastQC reports for raw data
- `qc_reports/fastqc_trimmed/` - FastQC reports for trimmed data
- `qc_reports/fastp/` - fastp trimming reports (HTML + JSON)
- `qc_reports/multiqc_all.html` - Combined QC summary
- `trimmed_data/*.fastq.gz` - Quality-filtered reads

**Expected Results:**
- >80% uniquely mapped reads
- Quality scores >30 (Q30) for majority of bases
- No strong adapter contamination

### 3. **Genome Alignment** (`Genome Alignment`)
Maps trimmed reads to the chromosome 22 reference and quantifies expression:

**Step 3.1: STAR Index Generation**
- Builds STAR alignment index from chr22 genome and GTF annotations
- Optimized parameters for chromosome-level analysis
- Runtime: ~5-10 minutes, ~4 GB RAM

**Step 3.2: STAR Alignment**
- Maps paired-end reads to chromosome 22 reference
- Generates BAM files (sorted by coordinate)
- Produces alignment statistics for quality assessment

**Step 3.3: Alignment QC & Visualization**
- Indexes BAM files with samtools
- Generates alignment statistics:
  - Total reads, uniquely mapped, multiply mapped
  - Properly paired reads
- Enables visualization in IGV (Integrative Genomics Viewer)
- Example: Queries reads at specific loci (e.g., MDK gene region)

**Step 3.4: Salmon Pseudoalignment & Quantification**
- Builds Salmon index from chr22 transcriptome
- Fast pseudoalignment for transcript quantification
- Accounts for GC bias and sequencing bias
- Performs bias correction

**Step 3.5: Transcript-to-Gene Aggregation**
- Converts Salmon transcript quantifications to gene-level counts
- Uses tximport for proper normalization
- Generates count matrix for DESeq2

**Key outputs:**
- `references/star_index/` - STAR alignment index
- `alignment/*_Aligned.sortedByCoord.out.bam` - Aligned reads (BAM files)
- `alignment/*_Aligned.sortedByCoord.out.bam.bai` - BAM index files
- `salmon_quant/*/quant.sf` - Salmon quantification matrices
- `counts/tximport.rds` - Gene-level count matrix for DESeq2
- `counts/sample_info.tsv` - Sample metadata

**QC Metrics:**
- STAR mapping rate: >80% for chr22
- Fragment length distribution
- Read distribution across genes

### 4. **Differential Expression Analysis** (`Differential Expression`)
Identifies genes whose expression differs between WT and KO:

**Workflow:**
1. Load Salmon quantifications using tximport
2. Create DESeq2 object with sample conditions
3. Pre-filtering: Remove genes with <10 counts in <3 samples
4. Estimate size factors and dispersions
5. Perform statistical testing (negative binomial GLM)
6. Adjust for multiple testing (FDR correction)

**Significance Criteria:**
- Adjusted p-value (padj) < 0.05
- |log₂FoldChange| > 1 (≥2-fold change)

**Outputs Generated:**
- `results/tables/deseq2_all_results.csv` - Complete results for all genes
- `results/tables/deseq2_significant.csv` - Filtered significant genes only
- `results/tables/normalized_counts.csv` - DESeq2-normalized counts
- `results/deseq2_object.rds` - DESeq2 object for downstream analysis

**Summary Statistics:**
- Total genes analyzed after filtering
- Number of significantly upregulated genes (in KO)
- Number of significantly downregulated genes (in KO)
- MA plot (M = log₂FC vs A = log₁₀[mean expression])
- Volcano plot (log₂FC vs -log₁₀[p-value])

### 5. **Functional Enrichment Analysis** (`Gene Enrichment`)
Interprets biological significance of differentially expressed genes:

**Analysis Types:**

**5.1: Gene Ontology (GO) Enrichment**
- Biological Process (GO:BP)
- Molecular Function (GO:MF)
- Cellular Component (GO:CC)
- Identifies biological themes overrepresented in DE genes

**5.2: KEGG Pathway Enrichment**
- Maps genes to known metabolic and signaling pathways
- Links DE genes to biological networks

**5.3: Separate Analyses for Gene Sets**
- All significant DE genes
- Upregulated genes (KO > WT)
- Downregulated genes (KO < WT)

**Tools Used:**
- **g:Profiler** - Fast, comprehensive gene annotation tool
- FDR correction for multiple testing (p < 0.05)
- Term size and query size filtering

**Outputs Generated:**
- `results/enrichment/go_all_significant_genes.tsv` - GO results for all genes
- `results/enrichment/go_upregulated_genes.tsv` - GO results for upregulated genes
- `results/enrichment/go_downregulated_genes.tsv` - GO results for downregulated genes
- `results/enrichment/kegg_*.tsv` - KEGG pathway results

**Visualizations:**
- Bar plots showing top enriched terms (-log₁₀[p-value])
- Dot plots (clusterProfiler style) with gene ratio and significance
- Publication-ready figures (PNG, 150 DPI)

**Key Outputs:**
- `results/enrichment/go_all_genes_bar.png` - GO enrichment bar chart
- `results/enrichment/go_all_genes_dot.png` - GO enrichment dot plot
- `results/enrichment/kegg_all_bar.png` - KEGG pathway chart
- `results/enrichment/analysis_summary.txt` - Analysis summary report

## Installation & Dependencies

### Requirements
- **Operating System**: Linux/macOS (or Windows with WSL2)
- **RAM**: ≥8 GB (recommended 16 GB for STAR alignment)
- **Disk Space**: ~50 GB for full analysis
- **Internet**: Required for downloading data and reference genomes

### Software Environment

Create a conda environment with all required tools:

```bash
# Create environment
conda create -n genomics -c conda-forge -c bioconda \
    python jupyter jupyterlab r-irkernel \
    star samtools salmon fastqc fastp multiqc seqkit \
    igv -y

# Activate environment
conda activate genomics

# Install R packages
R -e "install.packages('DESeq2', 'tximport', 'ggplot2', 'tidyverse', repos='https://cloud.r-project.org')"
pip install gprofiler2 pandas numpy matplotlib seaborn
```

### Key Tools & Versions
| Tool | Purpose | Version |
|------|---------|---------|
| **STAR** | Read alignment | 2.7+ |
| **Salmon** | Quantification | 1.10+ |
| **DESeq2** | DE analysis | 1.30+ |
| **FastQC** | QC reports | 0.12+ |
| **fastp** | Read trimming | 0.23+ |
| **samtools** | BAM processing | 1.16+ |
| **g:Profiler** | Enrichment | Python API |

## Quick Start Guide

### 1. Download Data & Setup
```bash
cd ~/genomics
# Follow "Download Files" script to:
# - Create directory structure
# - Download reference files from Ensembl
# - Download RNA-seq data from GEO (GSE136366)
```

### 2. Quality Control
```bash
# Run FastQC on raw data
fastqc raw_data/*.fastq.gz -o qc_reports/fastqc_raw -t 4

# Trim reads with fastp (see "Quality Control" script)
for SAMPLE in KO_1 KO_2 KO_3 WT_1 WT_2 WT_3; do
    # Run fastp for each sample
done

# Run FastQC on trimmed data
fastqc trimmed_data/*.fastq.gz -o qc_reports/fastqc_trimmed -t 4

# Generate combined MultiQC report
multiqc qc_reports/ -o qc_reports
```

### 3. Alignment & Quantification
```bash
# Build STAR index
STAR --runMode genomeGenerate \
    --genomeDir references/star_index \
    --genomeFastaFiles references/Homo_sapiens.GRCh38.dna.chromosome.22.fa \
    --sjdbGTFfile references/Homo_sapiens.GRCh38.110.chr22.gtf \
    --runThreadN 4

# Align all samples (see "Genome Alignment" script)
# Build Salmon index and run quantification

# Aggregate to gene level with tximport
Rscript scripts/run_tximport.R \
    --gtf references/Homo_sapiens.GRCh38.110.chr22.gtf \
    --salmon_dir salmon_quant \
    --outdir counts
```

### 4. Differential Expression
```bash
# Run in Jupyter notebook with R kernel
jupyter notebook

# Follow "Differential Expression" script to:
# - Load count matrix
# - Create DESeq2 object
# - Run DESeq2 analysis
# - Generate result tables and plots
```

### 5. Enrichment Analysis
```bash
# Run in Jupyter notebook (Python kernel)
jupyter notebook

# Follow "Gene Enrichment" script to:
# - Run GO and KEGG enrichment
# - Generate visualization plots
# - Save enrichment tables
```

## Expected Results

### Differential Expression
- **Significant DE genes**: Typically 50-200 genes on chromosome 22
- **Upregulated in KO**: Genes dependent on TDP-43 for suppression
- **Downregulated in KO**: Direct or indirect TDP-43 targets
- **Log₂FC range**: Typically -4 to +4

### Enrichment Findings
Expected biological themes for TDP-43 knockout:
- **RNA processing** - Splicing, mRNA stability
- **Neuronal function** - Synaptic transmission, axon guidance
- **Protein homeostasis** - Proteasomal degradation, protein folding
- **Apoptosis** - Cell death pathways
- **Stress responses** - Oxidative stress, ER stress

## File Organization

```
~/genomics/
├── raw_data/                           # Raw FASTQ files from GEO
│   ├── KO_1_SRR10045016_1.fastq.gz
│   ├── KO_1_SRR10045016_2.fastq.gz
│   └── ... (6 samples total)
├── trimmed_data/                       # Quality-filtered reads
├── references/                         # Reference genomes & annotations
│   ├── Homo_sapiens.GRCh38.dna.chromosome.22.fa
│   ├── Homo_sapiens.GRCh38.110.chr22.gtf
│   ├── transcriptome_chr22.fa
│   ├── star_index/                     # STAR alignment index
│   └── salmon_index/                   # Salmon quantification index
├── qc_reports/                         # Quality control reports
│   ├── fastqc_raw/
│   ├── fastqc_trimmed/
│   ├── fastp/
│   └── multiqc_all.html               # Combined QC report
├── alignment/                          # Aligned BAM files
│   ├── KO_1_Aligned.sortedByCoord.out.bam
│   ├── KO_1_Aligned.sortedByCoord.out.bam.bai
│   └── ... (alignment files + indices)
├── salmon_quant/                       # Salmon quantification
│   ├── KO_1/quant.sf
│   └── ...
├── counts/                             # Gene-level count matrix
│   ├── tximport.rds
│   ├── sample_info.tsv
│   └── gene_lengths.rds
├── results/                            # Analysis results
│   ├── tables/
│   │   ├── deseq2_all_results.csv      # All genes
│   │   ├── deseq2_significant.csv      # Sig genes only
│   │   └── normalized_counts.csv       # Normalized counts
│   ├── figures/                        # Publication plots
│   │   ├── ma_plot.png
│   │   ├── volcano_plot.png
│   │   └── heatmap.png
│   ├── enrichment/                     # Functional annotations
│   │   ├── go_all_significant_genes.tsv
│   │   ├── go_all_genes_bar.png
│   │   ├── go_all_genes_dot.png
│   │   ├── kegg_all_significant_genes.tsv
│   │   ├── kegg_all_bar.png
│   │   └── analysis_summary.txt
│   └── deseq2_object.rds              # DESeq2 object for downstream
└── logs/                               # Processing logs
    ├── star.log
    ├── salmon.log
    └── fastp.log
```

## Interpretation Guide

### Differential Expression Results

**Key Columns in `deseq2_significant.csv`:**
- `gene_id`: Ensembl gene identifier
- `baseMean`: Average normalized count across all samples
- `log2FoldChange`: Log₂(KO/WT) ratio
  - Positive = upregulated in KO
  - Negative = downregulated in KO
  - |value| > 1 = ≥2-fold change
- `lfcSE`: Standard error of log₂FoldChange
- `pvalue`: Unadjusted p-value from negative binomial test
- `padj`: Adjusted p-value (FDR) - use for significance threshold

**Interpretation Examples:**
- Gene with `log2FoldChange = 2` is **4-fold upregulated** in KO
- Gene with `log2FoldChange = -1.5` is **2.8-fold downregulated** in KO
- Gene with `padj = 0.001` is highly significant

### Enrichment Analysis Results

**Key Columns in enrichment TSV files:**
- `source`: Database (GO:BP, GO:MF, GO:CC, KEGG)
- `native`: Term ID (e.g., GO:0008150)
- `name`: Biological term description
- `p_value`: Enrichment significance
- `term_size`: Total genes in term
- `query_size`: Input gene set size
- `intersection_size`: Overlapping genes (n)
- `intersections`: List of overlapping genes

**Example Interpretation:**
> "GO Enrichment identified that 18 of our 45 upregulated genes are involved in 'RNA splicing' (p=0.0001, GO:0008380). This suggests TDP-43 knockout affects genes involved in RNA processing."

## Troubleshooting

### Common Issues

**Issue 1: Low mapping rates (<70%)**
- Check raw data quality (FastQC)
- Verify reference genome/GTF compatibility
- Try different STAR parameters

**Issue 2: Few significant DE genes**
- Check depth of sequencing (read counts)
- Verify sample grouping/design
- Consider relaxing significance thresholds (padj < 0.1)

**Issue 3: STAR memory error**
- Reduce `--runThreadN` parameter
- Use smaller genome (chr22 only)
- Increase available RAM

**Issue 4: No enrichment results**
- Check that significant gene list is not empty
- Verify gene ID format matches g:Profiler (Ensembl IDs)
- Try broadening p-value threshold

## Methods Summary

### RNA-seq Processing
1. **Alignment**: STAR 2-pass mode with Ensembl GTF
2. **Quantification**: Salmon pseudoalignment with GC/sequence bias correction
3. **Aggregation**: tximport with scaledTPM offset

### Differential Expression
- **Method**: DESeq2 with Wald test
- **Design**: ~condition (two-group comparison)
- **Size factors**: Calculated using estimateSizeFactors
- **Dispersion**: Estimated with fitType="parametric"

### Functional Annotation
- **GO Enrichment**: g:Profiler with hypergeometric test
- **Pathway Analysis**: KEGG database mapping
- **Multiple testing**: FDR correction (Benjamini-Hochberg)

## Citation

If you use this pipeline or data, please cite:
- **DESeq2**: Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.
- **Salmon**: Patro, R., Duggal, G., Love, M. I., Irizarry, R. A., & Kingsford, C. (2017). Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*, 14, 417-419.
- **STAR**: Dobin, A., Davis, C. A., Schlesinger, F., et al. (2013). STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*, 29, 15-21.
- **g:Profiler**: Raudvere, U., Kolberg, L., Kuzmin, I., et al. (2019). g:Profiler: a web server for functional enrichment analysis and conversions of gene lists (2019 update). *Nucleic Acids Research*, 47, W191-W198.
- **Original Data**: [GSE136366](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136366) on NCBI GEO

## Related Resources

- **TDP-43 Biology**: [WikiPathways TDP-43 pathway](https://www.wikipathways.org/)
- **ALS/FTD**: [ALSDatabase](https://www.als.umassmed.edu/)
- **Chromosome 22**: [Ensembl Chr22 overview](https://www.ensembl.org/Homo_sapiens/Location/View?r=22)
- **RNA-seq Best Practices**: [EMBL-EBI RNA-seq analysis guide](https://www.ebi.ac.uk/training/materials/)

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contributing

Contributions, bug reports, and suggestions are welcome! Please feel free to open an issue or submit a pull request.

## Contact

For questions or collaboration inquiries:
- GitHub: [@SyedUmerHannan](https://github.com/SyedUmerHannan)
- Repository: [Chromosome22_TDP43_DE_analysis](https://github.com/SyedUmerHannan/Chromosome22_TDP43_DE_analysis)

---

**Last Updated**: September 2026  
**Pipeline Version**: 1.0  
**Analysis Status**: Production-ready
