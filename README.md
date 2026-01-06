# DNA Methylation and SNP Analysis Tool

A comprehensive Python tool for analyzing Illumina EPIC 850k methylation array data and identifying nearby causal SNPs associated with diseases.

## Features

- **Methylation Data Loading**: Load and process Illumina EPIC 850k array data (beta values, M-values)
- **CpG Site Mapping**: Map CpG sites to genomic coordinates using EPIC manifest
- **SNP Discovery**: Find SNPs within a specified distance of CpG sites
- **Disease Association**: Query public databases (GWAS Catalog, ClinVar) for disease associations
- **Causal SNP Prioritization**: Rank SNPs based on distance and disease evidence
- **Comprehensive Reporting**: Generate detailed analysis reports and visualizations

## Installation

### Prerequisites

- Python 3.8 or higher
- pip package manager

### Setup

1. Clone or download this repository:
```bash
cd mDNA.DB
```

2. Install dependencies:
```bash
pip install -r requirements.txt
```

3. (Optional) Verify installation:
```bash
python test_setup.py
```

3. (Optional) Download EPIC manifest file from Illumina:
   - Visit: https://support.illumina.com/downloads/infinium-methylationepic-v1-0-product-files.html
   - Download the manifest file (CSV format)
   - Place it in the project directory or specify path when running

## Usage

### Basic Usage

```bash
python -m methylation_analyzer.main -i your_methylation_data.csv -o results/
```

### Advanced Usage

```bash
# With disease filtering
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -d "type 2 diabetes" \
  -dist 5000

# With custom manifest
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -m path/to/EPIC_manifest.csv \
  -dist 10000

# With local VCF file (dbSNP or 1000 Genomes)
# Note: VCF files are opened in READ-ONLY mode - original files are never modified
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s path/to/dbsnp.vcf.gz \
  --vcf-type dbsnp

# With 1000 Genomes VCF (pre-indexed, recommended)
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  --vcf-type 1000genomes
```

### Command Line Arguments

- `-i, --input`: **Required**. Path to input methylation data file (CSV/TSV)
- `-o, --output`: Output directory for results (default: `results/`)
- `-m, --manifest`: Path to EPIC manifest file (optional, will use basic structure if not provided)
- `-s, --snp-db`: Path to local SNP database VCF file (dbSNP or 1000 Genomes, optional, uses API if not provided)
- `--vcf-type`: Type of VCF file - `dbsnp` or `1000genomes` (auto-detected if not specified)
- `-d, --disease`: Disease/trait name for filtering associations (optional)
- `-dist, --distance`: Maximum distance to search for SNPs in bp (default: 10000)
- `--sample-sheet`: Sample sheet with metadata (optional)

### Input Data Format

The input methylation file should be a CSV or TSV file with:
- **Rows**: CpG site identifiers (e.g., `cg00000029`, `cg00000108`)
- **Columns**: Sample IDs
- **Values**: Beta values (0-1) or M-values

Example:
```csv
CpG_ID,Sample1,Sample2,Sample3
cg00000029,0.85,0.82,0.88
cg00000108,0.45,0.43,0.47
cg00000109,0.12,0.15,0.10
```

## Output Files

The analysis generates several output files in the specified output directory:

1. **`cpg_coordinates.csv`**: Genomic coordinates for all CpG sites
2. **`snp_cpg_pairs.csv`**: All SNP-CpG pairs with distances
3. **`disease_associations.csv`**: Disease associations for SNPs from GWAS Catalog
4. **`prioritized_causal_snps.csv`**: All SNPs ranked by causal score
5. **`top_100_causal_snps.csv`**: Top 100 prioritized causal SNPs
6. **`analysis_summary.txt`**: Text summary of the analysis

## Programmatic Usage

You can also use the tool programmatically in Python:

```python
from methylation_analyzer.main import MethylationSNPAnalyzer

# Initialize analyzer
analyzer = MethylationSNPAnalyzer(
    manifest_path="path/to/manifest.csv",
    max_distance=10000
)

# Run analysis
results = analyzer.analyze(
    methylation_file="beta_values.csv",
    output_dir="results/",
    distance=10000,
    disease_name="type 2 diabetes"
)

# Access results
cpg_coords = results['cpg_coordinates']
snp_pairs = results['snp_cpg_pairs']
disease_assoc = results['disease_associations']
prioritized = results['prioritized_snps']
```

## Module Structure

- **`data_loader.py`**: Handles loading and processing of Illumina EPIC data
- **`snp_finder.py`**: Finds SNPs near CpG sites and queries disease associations
- **`disease_analyzer.py`**: Analyzes disease associations from public databases
- **`main.py`**: Main CLI interface and workflow orchestrator

## Data Sources

The tool integrates with several public databases:

### SNP Data Sources (choose one):

1. **Local VCF Files** (Recommended for speed and offline use):
   - **dbSNP VCF**: Comprehensive SNP database from NCBI
   - **1000 Genomes VCF**: High-quality phased genotype data
   - See `download_vcf_guide.md` for download instructions
   - Supports bgzipped and indexed VCF files for fast queries

2. **Online APIs** (fallback if no VCF file):
   - **Ensembl REST API**: Variant information and genomic coordinates
   - Requires internet connection and subject to rate limiting

### Disease Association Sources:

- **GWAS Catalog**: SNP-trait associations from genome-wide association studies
- **dbSNP**: SNP identifiers and basic information
- **ClinVar**: Clinical significance of genetic variants (requires additional setup)

## Limitations and Notes

1. **VCF File Support**: 
   - **Recommended**: Use local VCF files (dbSNP or 1000 Genomes) for faster, offline analysis
   - **READ-ONLY**: VCF files are opened in read-only mode. Original files are NEVER modified.
   - Supports both uncompressed and bgzipped VCF files
   - Indexed VCF files (`.tbi`) provide much faster queries
   - 1000 Genomes files come pre-indexed from: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
   - See `download_vcf_guide.md` for detailed instructions on downloading VCF files

2. **API Rate Limiting**: If not using local VCF files, the tool uses public APIs which have rate limits. For large-scale analyses:
   - **Strongly recommended**: Use local VCF files instead
   - Implement caching if using APIs
   - Use batch processing

2. **Manifest File**: For full functionality, download the official EPIC manifest from Illumina. The tool will work with a basic structure but may have limited coordinate mapping.

3. **IDAT Files**: Direct IDAT file parsing requires R/minfi integration. The tool currently focuses on processed beta values.

4. **Disease Associations**: Disease association queries are limited to publicly available APIs. For comprehensive analysis, consider integrating additional databases or local curated datasets.

## Example Workflow

1. **Prepare your data**: Export beta values from your methylation analysis pipeline
2. **Download manifest** (optional but recommended): Get EPIC manifest from Illumina
3. **Run analysis**: Execute the tool with your data
4. **Review results**: Check prioritized SNPs and disease associations
5. **Validate findings**: Cross-reference with literature and additional databases

## Troubleshooting

### No CpG coordinates found
- Ensure you have the EPIC manifest file
- Check that CpG IDs in your data match the manifest format
- Verify the manifest file is properly formatted

### No SNPs found
- Increase the search distance using `-dist` parameter
- If using VCF file: Check that VCF file contains SNPs for your chromosomes of interest
- If using API: Check internet connection
- Verify VCF file is properly indexed (has `.tbi` file) for fast queries

### API errors
- Check internet connection
- Wait and retry (rate limiting)
- Consider using local databases for large analyses

## Citation

If you use this tool in your research, please cite:

```
DNA Methylation and SNP Analysis Tool
For Illumina EPIC 850k Array Data
```

## License

This project is provided as-is for research purposes.

## Contributing

Contributions are welcome! Please feel free to submit issues or pull requests.

## Contact

For questions or issues, please open an issue on the repository.

