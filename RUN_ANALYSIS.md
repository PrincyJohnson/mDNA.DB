# Running the CpG-SNP Analysis

## Prerequisites

Before running the analysis, you need:

1. **Install Python dependencies:**
   ```bash
   pip install pandas numpy pysam
   ```
   Or install all requirements:
   ```bash
   pip install -r requirements.txt
   ```

2. **Download 1000 Genomes VCF file for chromosome 20:**
   ```bash
   # Download VCF file (~312 MB)
   wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
   
   # Download index file (~55 KB)
   wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi
   ```

## Run the Analysis

Once you have the VCF file downloaded, run:

```bash
python test_cpg_snp_finder.py \
  -c cpg.txt \
  -v ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
  -o results.txt \
  -d 1000000
```

**Parameters:**
- `-c cpg.txt`: Your CpG data file (already in the folder)
- `-v`: Path to the 1000 Genomes VCF file
- `-o results.txt`: Output file name
- `-d 1000000`: Search distance in bp (1000kb = 1,000,000 bp)

## Expected Output

The script will create two files:

1. **`results.txt`**: Full results with all information
2. **`results_summary.txt`**: Summary with columns: `cpg_id`, `snp_id`, `distance`

## Notes

- The analysis processes all CpG sites on chromosome 20 from your `cpg.txt` file (~97 CpG sites)
- Search distance is 1000kb (1,000,000 bp) around each CpG site
- The VCF file is opened in read-only mode (your file remains unchanged)
- Processing time depends on the number of CpG sites (~3200 in your file)

