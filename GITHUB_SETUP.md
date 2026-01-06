# Setting Up GitHub Repository

## Step 1: Create a New Repository on GitHub

1. Go to https://github.com/PrincyJohnson
2. Click the "+" icon in the top right corner
3. Select "New repository"
4. Name it: `mDNA.DB` (or any name you prefer)
5. Choose **Public** or **Private**
6. **DO NOT** initialize with README, .gitignore, or license (we already have these)
7. Click "Create repository"

## Step 2: Remove Large Files from Staging

Before committing, we need to unstage large files that shouldn't be in git:

```bash
# Unstage large VCF files
git rm --cached ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
git rm --cached ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi

# Unstage large result files
git rm --cached results.txt
git rm --cached results_summary.txt
git rm --cached results_closest.txt
git rm --cached results_closest_with_na.txt
```

## Step 3: Add Remote and Push

After creating the repository on GitHub, run these commands:

```bash
# Add the remote repository (replace YOUR_USERNAME with PrincyJohnson if different)
git remote add origin https://github.com/PrincyJohnson/mDNA.DB.git

# Or if you prefer SSH:
# git remote add origin git@github.com:PrincyJohnson/mDNA.DB.git

# Commit your changes
git commit -m "Initial commit: DNA methylation and SNP analysis tool"

# Push to GitHub
git branch -M main
git push -u origin main
```

## Step 4: Verify

Check your repository at: https://github.com/PrincyJohnson/mDNA.DB

## Notes

- Large VCF files (>300MB) are excluded via `.gitignore`
- Result files are excluded to keep the repository clean
- Users should download VCF files separately using the instructions in `1000GENOMES_DOWNLOAD.md`
- The `cpg.txt` file is included as an example, but you may want to exclude it if it contains sensitive data

## Alternative: Using GitHub CLI

If you have GitHub CLI installed:

```bash
gh repo create mDNA.DB --public --source=. --remote=origin --push
```


