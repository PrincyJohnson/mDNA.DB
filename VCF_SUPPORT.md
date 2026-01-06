# VCF File Support

The methylation analyzer now supports local VCF files for SNP queries, providing faster and offline analysis capabilities.

## Supported VCF Formats

1. **dbSNP VCF Files**
   - Comprehensive SNP database from NCBI
   - Typically contains rs IDs and basic annotation
   - No sample genotype data

2. **1000 Genomes VCF Files**
   - High-quality phased genotype data
   - Population-specific allele frequencies
   - Contains sample genotype data

## Features

- ✅ **Automatic format detection**: Detects dbSNP vs 1000 Genomes automatically
- ✅ **Chromosome format handling**: Automatically handles `chr1` vs `1` formats
- ✅ **Indexed VCF support**: Fast queries with tabix-indexed (`.tbi`) files
- ✅ **Uncompressed VCF support**: Works with uncompressed VCF files (slower)
- ✅ **Bgzipped VCF support**: Works with bgzipped VCF files
- ✅ **Efficient region queries**: Uses pysam for fast genomic region queries
- ✅ **Fallback to API**: Automatically falls back to Ensembl API if VCF unavailable

## Usage

### Command Line

```bash
# With dbSNP VCF
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s /path/to/dbsnp.vcf.gz \
  --vcf-type dbsnp

# With 1000 Genomes VCF
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s /path/to/1000genomes.vcf.gz \
  --vcf-type 1000genomes

# Auto-detect VCF type
python -m methylation_analyzer.main \
  -i beta_values.csv \
  -o results/ \
  -s /path/to/snps.vcf.gz
```

### Programmatic

```python
from methylation_analyzer.main import MethylationSNPAnalyzer

analyzer = MethylationSNPAnalyzer(
    snp_db_path="path/to/dbsnp.vcf.gz",
    vcf_type="dbsnp"  # Optional: auto-detected if None
)

results = analyzer.analyze(
    methylation_file="beta_values.csv",
    output_dir="results/"
)
```

## Performance

- **Indexed VCF files**: Very fast region queries (seconds for thousands of CpG sites)
- **Unindexed VCF files**: Slower, requires scanning (minutes for large files)
- **API queries**: Slowest, rate-limited, requires internet

**Recommendation**: Always use bgzipped and indexed (`.tbi`) VCF files for best performance.

## File Requirements

1. **VCF file**: Standard VCF format (v4.0+)
2. **Index file** (recommended): `.tbi` file created with `tabix`
3. **Compression** (recommended): bgzipped (`.vcf.gz`)

### Creating Index

```bash
# Install tabix (part of htslib)
# macOS: brew install htslib
# Ubuntu: sudo apt-get install tabix

# Index a bgzipped VCF
tabix -p vcf your_file.vcf.gz
```

## Download Instructions

See `download_vcf_guide.md` for detailed instructions on downloading:
- dbSNP VCF files
- 1000 Genomes VCF files
- How to index files

## Implementation Details

The VCF support is implemented in `methylation_analyzer/snp_finder.py`:

- Uses `pysam.VariantFile` for efficient VCF reading
- **READ-ONLY MODE**: VCF files are opened in read-only mode. Original files are NEVER modified.
- Supports both indexed and unindexed VCF files
- Automatically detects chromosome naming conventions
- Parses SNP information including:
  - SNP ID (rs numbers)
  - Position
  - Reference and alternate alleles
  - Quality scores
  - Filter status
  - INFO fields (allele frequencies, gene annotations, etc.)

### File Safety

- ✅ VCF files are opened with read-only permissions
- ✅ No write operations are performed on VCF files
- ✅ Original downloaded files remain completely unchanged
- ✅ File handles are properly closed after use
- ✅ No temporary files are created from your VCF files

## Troubleshooting

**VCF file not opening?**
- Check file path is correct
- Ensure file is not corrupted
- Verify file permissions

**Slow queries?**
- Ensure VCF file is indexed (has `.tbi` file)
- Use bgzipped VCF files
- Consider using chromosome-specific files instead of whole genome

**Wrong chromosome format?**
- The tool auto-detects `chr1` vs `1` format
- Check VCF header: `zcat file.vcf.gz | head -20`

**No SNPs found?**
- Verify VCF file contains SNPs for your chromosomes
- Check that search distance is appropriate
- Ensure VCF file covers your genomic regions of interest

