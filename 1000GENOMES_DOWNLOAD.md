# Quick Guide: Downloading 1000 Genomes VCF Files

This is a quick reference for downloading 1000 Genomes Phase 3 VCF files for use with the methylation analyzer.

## Base URL

All files are available at:
**https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/**

## Download Commands

### Download Individual Chromosomes

```bash
# Set base URL
BASE_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

# Download chromosome 1 (VCF + index)
wget ${BASE_URL}/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
wget ${BASE_URL}/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi

# Download chromosome 2
wget ${BASE_URL}/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
wget ${BASE_URL}/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi

# Continue for other chromosomes (chr3-chr22, chrX, chrY, chrMT)
```

### Download All Chromosomes (Script)

```bash
#!/bin/bash
BASE_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

# Download autosomes (1-22)
for chr in {1..22}; do
    echo "Downloading chromosome $chr..."
    wget ${BASE_URL}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
    wget ${BASE_URL}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi
done

# Download sex chromosomes
wget ${BASE_URL}/ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz
wget ${BASE_URL}/ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz.tbi

wget ${BASE_URL}/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz
wget ${BASE_URL}/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz.tbi

wget ${BASE_URL}/ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz
wget ${BASE_URL}/ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz.tbi
```

## File Naming Convention

- **Autosomes (1-22)**: `ALL.chr{1-22}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`
- **Chromosome X**: `ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz`
- **Chromosome Y**: `ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz`
- **Mitochondrial**: `ALL.chrMT.phase3_callmom-v0_4.20130502.genotypes.vcf.gz`

Each VCF file has a corresponding `.tbi` (tabix index) file with the same name + `.tbi` extension.

## File Sizes (Approximate)

- Chromosomes 1-10: ~600MB - 1.2GB each
- Chromosomes 11-22: ~200MB - 700MB each
- Chromosome X: ~1.8GB
- Chromosome Y: ~5.4MB
- Mitochondrial: ~201KB
- Index files (.tbi): ~35KB - 232KB each

**Total for all chromosomes**: ~100-200GB

## Using Downloaded Files

```bash
# After downloading, use with the analyzer:
python -m methylation_analyzer.main \
  -i your_methylation_data.csv \
  -o results/ \
  -s ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz

# The tool will:
# ✅ Open file in READ-ONLY mode
# ✅ Auto-detect 1000 Genomes format
# ✅ Use the .tbi index for fast queries
# ✅ Never modify your original VCF file
```

## Important Notes

✅ **Pre-Indexed**: All files come with `.tbi` index files - no need to create them!

✅ **Read-Only**: The analyzer opens VCF files in read-only mode. Your downloaded files remain completely unchanged.

✅ **Selective Download**: You can download only chromosomes of interest to save space and time.

✅ **Resume Downloads**: If a download is interrupted, `wget -c` can resume:
```bash
wget -c ${BASE_URL}/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
```

## Verification

After downloading, verify files are not corrupted:

```bash
# Check VCF file (should list chromosomes)
tabix -l ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz

# Or check file integrity
gunzip -t ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
```

## Reference

- Full directory listing: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
- 1000 Genomes Project: https://www.internationalgenome.org/
- Phase 3 documentation: See README files in the release directory



