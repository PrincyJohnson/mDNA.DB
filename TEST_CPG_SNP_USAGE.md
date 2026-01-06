# Testing CpG-SNP Finder with Your Data

This guide explains how to use the test script to find closest SNPs for your CpG sites.

## Input File Format

Your `cpg.txt` file should have the following format (tab or space separated):

```
cpg	chr_num	position
cg00812770	1	1073510
cg13360866	1	1135492
cg09315878	1	1152580
cg14531564	1	1154853
cg09276842	1	1155026
cg06724693	1	3010896
```

**Required columns:**
- `cpg` or `cpg_id` or `probe_id`: CpG probe identifier
- `chr_num` or `chr` or `chromosome`: Chromosome number (1-22, X, Y)
- `position` or `pos` or `MAPINFO`: Genomic position (base pair)

The script will automatically detect column names, so variations like `cpg_id`, `chr`, `pos` will work.

## Step 1: Download 1000 Genomes VCF File for Chromosome 20

```bash
# Download the VCF file and index
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi
```

**File size:** ~312 MB (VCF) + 55 KB (index)

## Step 2: Run the Test Script

```bash
python test_cpg_snp_finder.py \
  -c cpg.txt \
  -v ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  -o results.txt \
  -d 1000000
```

**Parameters:**
- `-c, --cpg-file`: Your CpG data file (cpg.txt)
- `-v, --vcf-file`: Path to 1000 Genomes VCF file for chromosome 20
- `-o, --output`: Output file path
- `-d, --distance`: Maximum search distance in bp (default: 1000000 = 1000kb)

## Step 3: Check Results

The script generates two output files:

1. **Full results** (`results.txt`): Contains all CpG sites with additional information
   - Columns: `cpg_id`, `snp_id`, `distance`, `snp_position`, `chr`, `cpg_position`

2. **Summary** (`results_summary.txt`): Contains only successful matches with requested columns
   - Columns: `cpg_id`, `snp_id`, `distance`

## Example Output

**results_summary.txt:**
```
cpg_id	snp_id	distance
cg00812770	rs123456	15234
cg13360866	rs789012	45678
cg09315878	rs345678	12345
```

## Notes

- The script automatically filters for chromosome 1 only
- Search distance is 1000kb (1,000,000 bp) by default
- VCF file is opened in **read-only mode** - your file remains unchanged
- The script finds the **closest** SNP within the search distance for each CpG
- If no SNP is found within the distance, `snp_id` will be 'none' and distance will be > 1000000

## Troubleshooting

**"VCF file not found"**
- Make sure you've downloaded the VCF file
- Check the file path is correct
- Ensure both `.vcf.gz` and `.tbi` files are in the same directory

**"No SNPs found"**
- Try increasing the search distance: `-d 2000000` (2MB)
- Verify your CpG positions are correct
- Check that the VCF file contains data for your chromosome

**"Error opening VCF file"**
- Ensure the file is not corrupted (try `gunzip -t file.vcf.gz`)
- Check file permissions
- Verify the `.tbi` index file exists

## Quick Test

To test with a small example, create `cpg_test.txt` with chromosome 20 data:

```
cpg	chr_num	position
cg12345678	20	1234567
cg87654321	20	2345678
```

Then run:
```bash
python test_cpg_snp_finder.py -c cpg_test.txt -v ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz -o test_results.txt
```

