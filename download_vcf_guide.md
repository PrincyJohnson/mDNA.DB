# Guide to Downloading VCF Files for SNP Analysis

This guide explains how to download dbSNP or 1000 Genomes VCF files for use with the methylation analyzer.

## Option 1: dbSNP VCF Files

dbSNP provides comprehensive SNP data from multiple sources.

### Download Links

1. **dbSNP Human Build 155 (or latest)**:
   - Main page: https://www.ncbi.nlm.nih.gov/snp/docs/downloads/
   - Direct download: https://ftp.ncbi.nih.gov/snp/latest_release/VCF/
   - Files are organized by chromosome: `GCF_000001405.40.gz` (all chromosomes) or individual chromosome files

2. **Recommended**: Download the **common SNPs** (MAF > 0.01) for faster processing:
   - Look for files with "common" in the name
   - Example: `common_all_20180418.vcf.gz`

### Steps

1. Navigate to: https://ftp.ncbi.nih.gov/snp/latest_release/VCF/
2. Choose your preferred build (latest recommended)
3. Download the VCF file(s) for your chromosomes of interest
4. **Important**: Download the corresponding `.tbi` (tabix index) file for fast queries
5. Place files in a location accessible to the analyzer

### Example

```bash
# Download dbSNP VCF for chromosome 1 (example)
wget https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40/GCF_000001405.40_chr1.vcf.gz
wget https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40/GCF_000001405.40_chr1.vcf.gz.tbi
```

## Option 2: 1000 Genomes Project VCF Files

1000 Genomes provides high-quality phased genotype data from diverse populations.

### Download Links

1. **1000 Genomes Phase 3** (final release):
   - Main page: https://www.internationalgenome.org/data
   - FTP: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
   - VCF files: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/vcf_with_sample_level_annotation/

2. **1000 Genomes High Coverage** (newer, higher quality):
   - https://www.internationalgenome.org/data-portal/data-collection/30x-grch38

### Steps

1. Navigate to the 1000 Genomes FTP site
2. Choose your preferred release (Phase 3 or High Coverage)
3. Download VCF files for chromosomes of interest
4. Files are typically already bgzipped and indexed

### Example

```bash
# Download 1000 Genomes VCF for chromosome 1 (Phase 3)
# Base URL: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/

# Download VCF file and index for chromosome 1
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi

# Download for other chromosomes (replace chr1 with chr2, chr3, etc.)
# For example, chromosome 2:
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi
```

### All Available 1000 Genomes Phase 3 Files

All files are available at: **https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/**

**Autosomes (chr1-22):**
- Format: `ALL.chr{1-22}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`
- Example: `ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`
- Each has a corresponding `.tbi` index file

**Sex Chromosomes:**
- X: `ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz`
- Y: `ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz`
- MT: `ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz`

**Note:** All files are pre-indexed with `.tbi` files available for download.

## Indexing VCF Files

If your VCF file doesn't have a `.tbi` index, you can create one using `tabix`:

```bash
# Install tabix (part of htslib)
# On macOS: brew install htslib
# On Ubuntu: sudo apt-get install tabix

# Index a bgzipped VCF file
tabix -p vcf your_file.vcf.gz
```

## Using VCF Files with the Analyzer

**IMPORTANT:** VCF files are opened in **READ-ONLY** mode. The original files are **NEVER modified** - they are only read from. Your downloaded VCF files remain completely unchanged.

### Command Line

```bash
# With dbSNP VCF
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s path/to/dbsnp.vcf.gz \
  --vcf-type dbsnp

# With 1000 Genomes VCF (recommended - files are pre-indexed)
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s path/to/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  --vcf-type 1000genomes

# Auto-detect VCF type (works for 1000 Genomes files)
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s path/to/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
```

### Example with 1000 Genomes Files

```bash
# After downloading chromosome 1 files:
python -m methylation_analyzer.main \
  -i your_methylation_data.csv \
  -o results/ \
  -s ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz

# The tool will:
# 1. Open the VCF file in read-only mode
# 2. Auto-detect it's a 1000 Genomes file
# 3. Use the .tbi index for fast queries
# 4. Never modify the original VCF file
```

### Programmatic Usage

```python
from methylation_analyzer.main import MethylationSNPAnalyzer

analyzer = MethylationSNPAnalyzer(
    snp_db_path="path/to/dbsnp.vcf.gz",
    vcf_type="dbsnp"  # or "1000genomes", or None for auto-detect
)

results = analyzer.analyze(
    methylation_file="beta_values.csv",
    output_dir="results/"
)
```

## File Size Considerations

- **dbSNP**: Very large (tens of GBs for all chromosomes). Consider downloading only chromosomes of interest.
- **1000 Genomes**: Also large but manageable. Phase 3 files are ~100-200 GB total.
  - Individual chromosome files: ~200MB - 1.8GB each
  - All files come pre-indexed with `.tbi` files
- **Indexed files**: Much faster for queries. 1000 Genomes files are already indexed!

## Important Notes

✅ **Read-Only Access**: VCF files are opened in read-only mode. Your original downloaded files are never modified.

✅ **Pre-Indexed**: 1000 Genomes VCF files come with `.tbi` index files already available for download.

✅ **No Modifications**: The analyzer only reads from VCF files - it never writes, modifies, or creates temporary files from your VCF.

## Recommendations

1. **For comprehensive SNP coverage**: Use dbSNP
2. **For population-specific analysis**: Use 1000 Genomes
3. **For faster analysis**: Download only chromosomes of interest
4. **For best performance**: Always use bgzipped and indexed (`.tbi`) VCF files

## Troubleshooting

**VCF file not found?**
- Check file path is correct
- Ensure file is not corrupted (try `tabix -l file.vcf.gz` to list chromosomes)

**Slow queries?**
- Ensure VCF file is indexed (has `.tbi` file)
- Use bgzipped VCF files (`.vcf.gz`)
- Consider using chromosome-specific files instead of whole genome

**Wrong chromosome format?**
- The tool auto-detects `chr1` vs `1` format
- If issues persist, check VCF header with: `zcat file.vcf.gz | head -20`

