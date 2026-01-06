# Quick Start Guide

## Installation

```bash
# Install dependencies
pip install -r requirements.txt

# Or install as a package
pip install -e .
```

## Basic Workflow

### 1. Prepare Your Data

Your methylation data should be in CSV format with:
- **Rows**: CpG site IDs (e.g., `cg00000029`)
- **Columns**: Sample IDs
- **Values**: Beta values (0-1) or M-values

Example:
```csv
CpG_ID,Sample1,Sample2,Sample3
cg00000029,0.85,0.82,0.88
cg00000108,0.45,0.43,0.47
```

### 2. (Optional) Download EPIC Manifest

For full functionality, download the EPIC manifest:
1. Visit: https://support.illumina.com/downloads/infinium-methylationepic-v1-0-product-files.html
2. Register and download the manifest CSV file
3. Note the path for use in analysis

### 2b. (Recommended) Download VCF File for SNP Data

For faster, offline SNP analysis, download a VCF file:
- **dbSNP**: Comprehensive SNP database (see `download_vcf_guide.md`)
- **1000 Genomes**: High-quality population data (see `download_vcf_guide.md`)
- Recommended: Use bgzipped and indexed (`.tbi`) VCF files for best performance

### 3. Run Analysis

```bash
# Basic analysis
python -m methylation_analyzer.main -i your_data.csv -o results/

# With disease filtering
python -m methylation_analyzer.main \
  -i your_data.csv \
  -o results/ \
  -d "diabetes" \
  -dist 5000

# With custom manifest
python -m methylation_analyzer.main \
  -i your_data.csv \
  -o results/ \
  -m path/to/manifest.csv

# With local VCF file (much faster, works offline)
python -m methylation_analyzer.main \
  -i your_data.csv \
  -o results/ \
  -s path/to/dbsnp.vcf.gz \
  --vcf-type dbsnp
```

### 4. Review Results

Check the output directory for:
- `prioritized_causal_snps.csv` - All SNPs ranked by causal potential
- `top_100_causal_snps.csv` - Top candidates
- `disease_associations.csv` - Disease associations from GWAS Catalog
- `analysis_summary.txt` - Summary report

## Example

```python
from methylation_analyzer.main import MethylationSNPAnalyzer

# Initialize
analyzer = MethylationSNPAnalyzer(max_distance=10000)

# Analyze
results = analyzer.analyze(
    methylation_file="beta_values.csv",
    output_dir="results/",
    disease_name="type 2 diabetes"
)

# Access results
print(f"Found {len(results['snp_cpg_pairs'])} SNP-CpG pairs")
print(f"Found {len(results['disease_associations'])} disease associations")
```

## Troubleshooting

**No CpG coordinates found?**
- Download and provide the EPIC manifest file
- Check that CpG IDs match manifest format

**No SNPs found?**
- Increase search distance: `-dist 20000`
- If using VCF: Check that VCF contains SNPs for your chromosomes
- If using API: Check internet connection
- Verify VCF file is properly indexed (has `.tbi` file)

**API errors?**
- Wait and retry (rate limiting)
- Consider using local SNP databases for large analyses

## Next Steps

1. Review prioritized SNPs in `top_100_causal_snps.csv`
2. Cross-reference with literature
3. Validate findings with additional databases
4. Consider functional validation experiments

