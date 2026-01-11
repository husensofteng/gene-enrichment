# Gene Enrichment Analysis

A standalone Python script for performing GO (Gene Ontology) and KEGG pathway enrichment analysis on gene lists.

## Description

This script performs functional enrichment analysis on a list of target genes using a background gene set. It generates:
- **GO enrichment**: Biological Process (BP), Cellular Component (CC), and Molecular Function (MF)
- **KEGG pathway enrichment**
- **Visualizations**: Dotplots and bubble plots for each enrichment category
- **Excel output**: Comprehensive results in a multi-sheet Excel file

## Installation

### Prerequisites

- Python 3.7 or higher
- pip (Python package manager)

### Install Dependencies

1. **Using pip with requirements file** (recommended):
   ```bash
   pip install -r requirements_enrichment.txt
   ```

2. **Manual installation**:
   ```bash
   pip install pandas>=1.3.0 numpy>=1.20.0 matplotlib>=3.3.0 gprofiler2>=1.0.0 openpyxl>=3.0.0
   ```

### Verify Installation

```bash
python enrichment_analysis.py --help
```

If the help message appears, installation was successful.

## Usage

### Basic Command

```bash
python enrichment_analysis.py --target_genes <target_file> --background_genes <background_file> [OPTIONS]
```

### Required Arguments

| Argument | Description |
|----------|-------------|
| `--target_genes` | Path to file with target gene IDs (one per line) OR comma-separated gene list |
| `--background_genes` | Path to file with background gene IDs (one per line) OR comma-separated gene list |

### Optional Arguments

| Argument | Default | Description |
|----------|---------|-------------|
| `--output_dir` | `enrichment_results` | Output directory for results |
| `--organism` | `hsapiens` | Organism code for gprofiler (e.g., `hsapiens`, `mmusculus`, `athaliana`) |
| `--fdr_threshold` | `0.05` | FDR threshold for filtering results |
| `--top_n` | `20` | Number of top terms to plot |
| `--plot_type` | `both` | Type of plot: `dotplot`, `bubble`, or `both` |
| `--prefix` | `enrichment` | Prefix for output files |
| `--max_circle_size` | `300` | Maximum size for circles in plots |

## Input File Format

### Gene List Files

Gene IDs should be provided one per line. Lines starting with `#` are treated as comments and ignored. The script also supports comma-separated or space-separated values on a single line.

**Example `target_genes.txt`:**
```
AT1G01010
AT1G01020
AT1G01030
AT1G01040
```

**Example `background_genes.txt`:**
```
AT1G01010
AT1G01020
AT1G01030
# ... many more genes ...
AT5G67320
```

### Example Usage: Species arabidopsis thaliana and FDR 0.05

```bash
python enrichment_analysis.py \
    --target_genes target_genes.txt \
    --background_genes background_genes.txt \
    --output_dir results/ \
    --fdr_threshold 0.05 \
    --organism athaliana
```

## Output Files

The script generates the following files in the specified output directory:

### Excel File
- **`{prefix}_results.xlsx`**: Multi-sheet Excel file containing:
  - `GO_BP`: GO Biological Process enrichment results
  - `GO_CC`: GO Cellular Component enrichment results
  - `GO_MF`: GO Molecular Function enrichment results
  - `KEGG`: KEGG pathway enrichment results

### Dot Plot Files
Each plot is saved in both PDF and SVG formats:
- **`{prefix}_GO_BP_dotplot.pdf`** and **`{prefix}_GO_BP_dotplot.svg`**
- **`{prefix}_GO_CC_dotplot.pdf`** and **`{prefix}_GO_CC_dotplot.svg`**
- **`{prefix}_GO_MF_dotplot.pdf`** and **`{prefix}_GO_MF_dotplot.svg`**
- **`{prefix}_KEGG_dotplot.pdf`** and **`{prefix}_KEGG_dotplot.svg`**

### Bubble Plot Files
Each plot is saved in both PDF and SVG formats:
- **`{prefix}_GO_BP_bubble.pdf`** and **`{prefix}_GO_BP_bubble.svg`**
- **`{prefix}_GO_CC_bubble.pdf`** and **`{prefix}_GO_CC_bubble.svg`**
- **`{prefix}_GO_MF_bubble.pdf`** and **`{prefix}_GO_MF_bubble.svg`**
- **`{prefix}_KEGG_bubble.pdf`** and **`{prefix}_KEGG_bubble.svg`**

## Output Columns

### GO Enrichment Results
- `go_id`: GO term identifier
- `name`: GO term name/description
- `pval`: P-value
- `fdr_bh`: Benjamini-Hochberg FDR-adjusted p-value
- `study_hits`: Number of target genes in this term
- `pop_hits`: Total number of genes in this term
- `namespace`: GO namespace (BP, CC, or MF)
- `query_size`: Number of target genes
- `effective_domain_size`: Number of background genes

### KEGG Enrichment Results
- `kegg_id`: KEGG pathway identifier
- `name`: KEGG pathway name
- `pval`: P-value
- `fdr_bh`: Benjamini-Hochberg FDR-adjusted p-value
- `study_hits`: Number of target genes in this pathway
- `pop_hits`: Total number of genes in this pathway
- `query_size`: Number of target genes
- `effective_domain_size`: Number of background genes

## Supported Organisms

The script uses gprofiler2, which supports many organisms. Common organism codes include:
- `hsapiens` - Homo sapiens (human)
- `athaliana` - Arabidopsis thaliana
- `mmusculus` - Mus musculus (mouse)
- `dmelanogaster` - Drosophila melanogaster (fruit fly)
- `celegans` - Caenorhabditis elegans
- `scerevisiae` - Saccharomyces cerevisiae (yeast)

For a complete list, see the [g:Profiler documentation](https://biit.cs.ut.ee/gprofiler/page/organism-list).

## Troubleshooting

### No enrichment results found
- Check that your target genes are present in the background gene set
- Verify that gene IDs are in the correct format for your organism
- Try increasing the FDR threshold (e.g., `--fdr_threshold 0.1`)

### Circles in plots are too large/small
- Adjust the `--max_circle_size` parameter (default: 300)
- Smaller values (e.g., 200) will make circles smaller
- Larger values (e.g., 500) will make circles larger

### Module not found errors
- Ensure all dependencies are installed: `pip install -r requirements_enrichment.txt`

### Network/API errors
- The script requires internet connection to query g:Profiler API
- Check your internet connection
- g:Profiler API may be temporarily unavailable

## Notes

- The script filters target genes to only include those present in the background set
- Results are sorted by FDR (ascending) - most significant terms first
- Circle sizes in plots use square root scaling to prevent very large circles
- Gene IDs can be provided as files or comma-separated strings

## Citation

If you use this script, please cite:
- **g:Profiler**: Raudvere et al. (2019) g:Profiler: a web server for functional enrichment analysis. Nucleic Acids Research, 47(W1), W191-W198.

## License

This script is provided as-is for research purposes.

