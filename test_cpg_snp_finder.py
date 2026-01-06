"""
Test script to find closest SNPs for CpG sites using 1000 Genomes VCF file
"""

import pandas as pd
import numpy as np
import sys
from pathlib import Path
from methylation_analyzer.snp_finder import SNPFinder
from methylation_analyzer.utils import format_chromosome


def find_closest_snps_for_cpgs(cpg_file: str, vcf_file: str, output_file: str, 
                                max_distance: int = 1000000):
    """
    Find ALL SNPs within distance for each CpG site in the input file
    
    Args:
        cpg_file: Path to cpg.txt file with columns: cpg, chr_num, position
        vcf_file: Path to 1000 Genomes VCF file (e.g., chr20 VCF)
        output_file: Path to output CSV file
        max_distance: Maximum distance to search for SNPs (in bp, default 1000kb = 1,000,000)
        
    Note: Returns ALL SNPs within the search distance, not just the closest.
          Each row in the output represents one SNP-CpG pair.
    """
    print("=" * 60)
    print("CpG-SNP Finder Test Script")
    print("=" * 60)
    
    # Read CpG data
    print(f"\nReading CpG data from: {cpg_file}")
    try:
        # Try tab-separated first, then space-separated
        try:
            cpg_data = pd.read_csv(cpg_file, sep='\t', header=0)
        except:
            # Try space-separated
            cpg_data = pd.read_csv(cpg_file, sep=r'\s+', header=0, engine='python')
        # Handle different possible column names
        if 'cpg' not in cpg_data.columns:
            if 'cpg_id' in cpg_data.columns:
                cpg_data.rename(columns={'cpg_id': 'cpg'}, inplace=True)
            elif 'probe_id' in cpg_data.columns:
                cpg_data.rename(columns={'probe_id': 'cpg'}, inplace=True)
            else:
                # Assume first column is cpg
                cpg_data.columns = ['cpg'] + list(cpg_data.columns[1:])
        
        if 'chr_num' not in cpg_data.columns:
            if 'chr' in cpg_data.columns:
                cpg_data.rename(columns={'chr': 'chr_num'}, inplace=True)
            elif 'chromosome' in cpg_data.columns:
                cpg_data.rename(columns={'chromosome': 'chr_num'}, inplace=True)
            else:
                # Assume second column is chromosome
                cpg_data.columns = [cpg_data.columns[0], 'chr_num'] + list(cpg_data.columns[2:])
        
        if 'position' not in cpg_data.columns:
            if 'pos' in cpg_data.columns:
                cpg_data.rename(columns={'pos': 'position'}, inplace=True)
            elif 'MAPINFO' in cpg_data.columns:
                cpg_data.rename(columns={'MAPINFO': 'position'}, inplace=True)
            else:
                # Assume third column is position
                cpg_data.columns = list(cpg_data.columns[:2]) + ['position'] + list(cpg_data.columns[3:])
        
        print(f"Loaded {len(cpg_data)} CpG sites")
        print(f"Columns: {list(cpg_data.columns)}")
        
    except Exception as e:
        print(f"Error reading CpG file: {e}")
        sys.exit(1)
    
    # Filter for chromosome 20 only
    cpg_data = cpg_data[cpg_data['chr_num'] == 20].copy()
    print(f"Filtered to {len(cpg_data)} CpG sites on chromosome 20")
    
    if len(cpg_data) == 0:
        print("No CpG sites found on chromosome 20!")
        sys.exit(1)
    
    # Initialize SNP finder with VCF file
    print(f"\nOpening VCF file: {vcf_file}")
    if not Path(vcf_file).exists():
        print(f"Error: VCF file not found: {vcf_file}")
        print("\nPlease download the 1000 Genomes VCF file for chromosome 20:")
        print("wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
        print("wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi")
        sys.exit(1)
    
    snp_finder = SNPFinder(snp_db_path=vcf_file, max_distance=max_distance, vcf_type='1000genomes')
    
    if snp_finder.vcf_file is None:
        print("Error: Could not open VCF file")
        sys.exit(1)
    
    print(f"Search distance: {max_distance:,} bp ({max_distance/1000:.0f}kb)")
    print("\nFinding ALL SNPs within distance for each CpG site...")
    print("(Each CpG may have multiple SNPs within the search distance)")
    
    # Find SNPs for each CpG
    results = []
    
    for idx, row in cpg_data.iterrows():
        cpg_id = row['cpg']
        chrom = int(row['chr_num'])
        position = int(row['position'])
        
        print(f"Processing {cpg_id} (chr{chrom}:{position:,})...", end=' ')
        
        # Find nearby SNPs
        try:
            # Create a dummy cpg_coords DataFrame for the function signature
            dummy_coords = pd.DataFrame({
                'IlmnID': [cpg_id],
                'CHR': [str(chrom)],
                'MAPINFO': [position]
            })
            
            # Use the internal _search_local_db method directly for better control
            chrom_str = str(chrom)
            snps = snp_finder._search_local_db(chrom_str, position, max_distance)
            
            if len(snps) > 0:
                # QC Step 5: Restrict to SNPs within ±1000 kb (already done by _search_local_db)
                # Ensure distance is calculated if not already present
                if 'distance' not in snps.columns:
                    snps['distance'] = abs(snps['position'] - position)
                
                # Ensure distance is within the specified window
                snps = snps[snps['distance'] <= max_distance].copy()
                
                if len(snps) > 0:
                    # Sort by distance deterministically
                    # For ties, sort by position (then by SNP ID) for consistent results
                    snps = snps.sort_values(['distance', 'position', 'snp_id'], 
                                           ascending=[True, True, True]).reset_index(drop=True)
                    
                    # Add ALL SNPs within distance (not just the closest)
                    for _, snp_row in snps.iterrows():
                        snp_id = snp_row.get('snp_id', 'unknown')
                        distance = int(snp_row.get('distance', max_distance))
                        snp_pos = int(snp_row.get('position', 0))
                        
                        # Extract alleles - handle both direct access and Series access
                        ref_allele = ''
                        alt_allele = ''
                        if 'ref_allele' in snp_row.index:
                            ref_allele = str(snp_row['ref_allele']) if pd.notna(snp_row['ref_allele']) else ''
                        if 'alt_allele' in snp_row.index:
                            alt_allele = str(snp_row['alt_allele']) if pd.notna(snp_row['alt_allele']) else ''
                        
                        # Extract allele frequency and population-specific MAF
                        allele_freq = np.nan
                        maf_global = np.nan
                        maf_eur = np.nan
                        maf_afr = np.nan
                        maf_eas = np.nan
                        maf_sas = np.nan
                        maf_amr = np.nan
                        variant_type = 'SNP'
                        gene = ''
                        region = ''
                        
                        # Extract from direct columns (preferred)
                        if 'allele_frequency' in snp_row.index:
                            allele_freq = snp_row['allele_frequency']
                        if 'maf_global' in snp_row.index:
                            maf_global = snp_row['maf_global']
                        if 'maf_eur' in snp_row.index:
                            maf_eur = snp_row['maf_eur']
                        if 'maf_afr' in snp_row.index:
                            maf_afr = snp_row['maf_afr']
                        if 'maf_eas' in snp_row.index:
                            maf_eas = snp_row['maf_eas']
                        if 'maf_sas' in snp_row.index:
                            maf_sas = snp_row['maf_sas']
                        if 'maf_amr' in snp_row.index:
                            maf_amr = snp_row['maf_amr']
                        if 'variant_type' in snp_row.index:
                            variant_type = str(snp_row['variant_type']) if pd.notna(snp_row['variant_type']) else 'SNP'
                        if 'gene' in snp_row.index:
                            gene = str(snp_row['gene']) if pd.notna(snp_row['gene']) else ''
                        if 'region' in snp_row.index:
                            region = str(snp_row['region']) if pd.notna(snp_row['region']) else ''
                        
                        # Fallback to info dict if needed
                        if (pd.isna(allele_freq) or pd.isna(maf_global)) and 'info' in snp_row.index:
                            info_dict = snp_row['info']
                            if isinstance(info_dict, dict):
                                if pd.isna(allele_freq):
                                    allele_freq = info_dict.get('allele_frequency', np.nan)
                                if pd.isna(maf_global):
                                    maf_global = info_dict.get('maf_global', np.nan)
                            elif pd.notna(info_dict):
                                try:
                                    import ast
                                    if isinstance(info_dict, str):
                                        info_dict_parsed = ast.literal_eval(info_dict)
                                        if isinstance(info_dict_parsed, dict):
                                            if pd.isna(allele_freq):
                                                allele_freq = info_dict_parsed.get('allele_frequency', np.nan)
                                            if pd.isna(maf_global):
                                                maf_global = info_dict_parsed.get('maf_global', np.nan)
                                except:
                                    pass
                        
                        # Create formatted SNP ID: chr20:position:ref:alt
                        if ref_allele and alt_allele:
                            formatted_snp_id = f"chr{chrom}:{snp_pos}:{ref_allele}:{alt_allele}"
                        else:
                            formatted_snp_id = snp_id  # Fallback to original ID
                        
                        # Determine direction (upstream/downstream)
                        if snp_pos < position:
                            direction = 'upstream'
                        elif snp_pos > position:
                            direction = 'downstream'
                        else:
                            direction = 'overlapping'  # SNP at exact CpG position
                        
                        # Build result according to requested schema
                        results.append({
                            'cpg_id': cpg_id,
                            'chr': chrom,
                            'cpg_pos': position,
                            'snpid': formatted_snp_id,  # chr:pos:ref:alt format
                            'snp_pos': snp_pos,
                            'distance': distance,
                            'direction': direction,
                            'ref': ref_allele,
                            'alt': alt_allele,
                            'maf_global': maf_global,
                            'maf_eur': maf_eur,
                            'maf_afr': maf_afr,
                            'variant_type': variant_type,
                            'gene': gene,
                            'region': region,
                            # Keep additional fields for reference
                            'snp_id_original': snp_id,
                            'allele_frequency': allele_freq
                        })
                    
                    closest_distance = int(snps.iloc[0].get('distance', max_distance))
                    print(f"Found {len(snps)} SNP(s) after QC (closest at {closest_distance:,} bp)")
                else:
                    # No SNPs passed QC filters
                    print("No SNPs found after QC filters")
                    results.append({
                        'cpg_id': cpg_id,
                        'chr': chrom,
                        'cpg_pos': position,
                        'snpid': 'NA',
                        'snp_pos': np.nan,
                        'distance': np.nan,
                        'direction': 'NA',
                        'ref': '',
                        'alt': '',
                        'maf_global': np.nan,
                        'maf_eur': np.nan,
                        'maf_afr': np.nan,
                        'variant_type': 'NA',
                        'gene': '',
                        'region': ''
                    })
            else:
                print("No SNPs found within search distance")
                results.append({
                    'cpg_id': cpg_id,
                    'chr': chrom,
                    'cpg_pos': position,
                    'snpid': 'NA',
                    'snp_pos': np.nan,
                    'distance': np.nan,
                    'direction': 'NA',
                    'ref': '',
                    'alt': '',
                    'maf_global': np.nan,
                    'maf_eur': np.nan,
                    'maf_afr': np.nan,
                    'variant_type': 'NA',
                    'gene': '',
                    'region': ''
                })
        
        except Exception as e:
            print(f"Error: {e}")
            results.append({
                'cpg_id': cpg_id,
                'chr': chrom,
                'cpg_pos': position,
                'snpid': 'NA',
                'snp_pos': np.nan,
                'distance': np.nan,
                'direction': 'NA',
                'ref': '',
                'alt': '',
                'maf_global': np.nan,
                'maf_eur': np.nan,
                'maf_afr': np.nan,
                'variant_type': 'NA',
                'gene': '',
                'region': ''
            })
    
    # Close VCF file
    snp_finder.close()
    
    # Create results DataFrame
    results_df = pd.DataFrame(results)
    
    # Filter to only include successful finds (remove 'NA')
    successful_results = results_df[results_df['snpid'] != 'NA'].copy()
    
    print(f"\n{'='*60}")
    print("Summary:")
    print(f"  Total CpG sites processed: {len(results_df)}")
    print(f"  CpG sites with SNPs found: {len(successful_results)}")
    print(f"  CpG sites without SNPs: {len(results_df) - len(successful_results)}")
    
    if len(successful_results) > 0:
        print(f"\n  Total SNP-CpG pairs found: {len(successful_results)}")
        print(f"  Unique CpG sites with SNPs: {successful_results['cpg_id'].nunique()}")
        print(f"  Average SNPs per CpG: {len(successful_results) / successful_results['cpg_id'].nunique():.2f}")
        print(f"\n  Distance statistics:")
        print(f"    Average distance: {successful_results['distance'].mean():,.0f} bp")
        print(f"    Minimum distance: {successful_results['distance'].min():,} bp")
        print(f"    Maximum distance: {successful_results['distance'].max():,} bp")
    
    # Save results
    print(f"\nSaving results to: {output_file}")
    
    # Save full results
    results_df.to_csv(output_file, index=False, sep='\t')
    print(f"Saved {len(results_df)} results")
    
    # Save results with requested schema
    # Define the output schema columns in order
    output_schema = [
        'cpg_id', 'chr', 'cpg_pos', 'snpid', 'snp_pos', 'distance', 
        'direction', 'ref', 'alt', 'maf_global', 'maf_eur', 'maf_afr',
        'variant_type', 'gene', 'region'
    ]
    
    # Reorder results to match schema (only include columns that exist)
    available_schema_cols = [col for col in output_schema if col in results_df.columns]
    results_df_ordered = results_df[available_schema_cols].copy()
    
    # Save full results with schema
    results_df_ordered.to_csv(output_file, index=False, sep='\t', na_rep='NA')
    print(f"Saved {len(results_df_ordered)} results with requested schema")
    
    # Also save a summary with all SNPs (excluding NA)
    output_summary = output_file.replace('.txt', '_summary.txt').replace('.csv', '_summary.csv')
    summary_df = successful_results[available_schema_cols].copy()
    summary_df.to_csv(output_summary, index=False, sep='\t', na_rep='NA')
    print(f"Saved summary with all SNPs ({len(summary_df)} rows) to: {output_summary}")
    
    # Also save closest SNP per CpG (one row per CpG)
    # Deterministic selection: sort by distance, then position, then SNP ID for consistent tie-breaking
    output_closest = output_file.replace('.txt', '_closest.txt').replace('.csv', '_closest.csv')
    closest_df = successful_results.sort_values(['distance', 'snp_pos', 'snpid'], 
                                               ascending=[True, True, True]).groupby('cpg_id').first().reset_index()
    closest_df = closest_df[available_schema_cols].copy()
    closest_df.to_csv(output_closest, index=False, sep='\t', na_rep='NA')
    print(f"Saved closest SNP per CpG ({len(closest_df)} rows) to: {output_closest}")
    
    # Also create a file with NA for CpGs without SNPs (all CpGs included)
    all_cpgs = cpg_data[['cpg']].copy()
    all_cpgs.columns = ['cpg_id']
    closest_with_na = all_cpgs.merge(closest_df, on='cpg_id', how='left')
    # Fill NA values explicitly for all schema columns
    for col in available_schema_cols:
        if col == 'cpg_id':
            continue
        elif col in ['snpid', 'direction', 'variant_type']:
            closest_with_na[col] = closest_with_na[col].fillna('NA')
        elif col in ['ref', 'alt', 'gene', 'region']:
            closest_with_na[col] = closest_with_na[col].fillna('')
        else:
            closest_with_na[col] = closest_with_na[col].fillna(np.nan)
    
    output_closest_na = output_file.replace('.txt', '_closest_with_na.txt').replace('.csv', '_closest_with_na.csv')
    closest_with_na[available_schema_cols].to_csv(output_closest_na, index=False, sep='\t', na_rep='NA')
    print(f"Saved closest SNP per CpG with NA for missing ({len(closest_with_na)} rows) to: {output_closest_na}")
    
    print("\nDone!")
    return results_df


def main():
    """Main entry point"""
    import argparse
    
    parser = argparse.ArgumentParser(
        description="Find ALL SNPs within distance for CpG sites using 1000 Genomes VCF file",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example:
  python test_cpg_snp_finder.py \\
    -c cpg.txt \\
    -v ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \\
    -o results.txt \\
    -d 1000000
        """
    )
    
    parser.add_argument('-c', '--cpg-file', required=True,
                       help='Input file with CpG data (columns: cpg, chr_num, position)')
    parser.add_argument('-v', '--vcf-file', required=True,
                       help='1000 Genomes VCF file for chromosome 20')
    parser.add_argument('-o', '--output', required=True,
                       help='Output file path')
    parser.add_argument('-d', '--distance', type=int, default=1000000,
                       help='Maximum search distance in bp (default: 1000000 = 1000kb)')
    
    args = parser.parse_args()
    
    # Run analysis
    try:
        results = find_closest_snps_for_cpgs(
            cpg_file=args.cpg_file,
            vcf_file=args.vcf_file,
            output_file=args.output,
            max_distance=args.distance
        )
        
        print(f"\n✓ Analysis complete! Results saved to: {args.output}")
        
    except Exception as e:
        print(f"\n✗ Error: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()

