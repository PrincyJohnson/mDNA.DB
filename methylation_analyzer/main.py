"""
Main CLI interface for DNA methylation analysis and SNP mapping
"""

import argparse
import sys
from pathlib import Path
import pandas as pd
from typing import Optional

from .data_loader import IlluminaEPICLoader
from .snp_finder import SNPFinder
from .disease_analyzer import DiseaseAnalyzer


class MethylationSNPAnalyzer:
    """
    Main analyzer class that orchestrates the analysis pipeline
    """
    
    def __init__(self, manifest_path: Optional[str] = None, 
                 snp_db_path: Optional[str] = None,
                 max_distance: int = 10000,
                 vcf_type: Optional[str] = None):
        """
        Initialize the analyzer
        
        Args:
            manifest_path: Path to EPIC manifest file
            snp_db_path: Path to local SNP database (VCF file - dbSNP or 1000 Genomes)
            max_distance: Maximum distance to search for SNPs (bp)
            vcf_type: Type of VCF file - 'dbsnp' or '1000genomes' (auto-detected if None)
        """
        self.loader = IlluminaEPICLoader(manifest_path=manifest_path)
        self.snp_finder = SNPFinder(snp_db_path=snp_db_path, max_distance=max_distance, vcf_type=vcf_type)
        self.disease_analyzer = DiseaseAnalyzer()
    
    def analyze(self, 
               methylation_file: str,
               output_dir: str = "results",
               distance: int = 10000,
               disease_name: Optional[str] = None,
               sample_sheet: Optional[str] = None) -> Dict[str, pd.DataFrame]:
        """
        Run complete analysis pipeline
        
        Args:
            methylation_file: Path to methylation data file (beta values)
            output_dir: Directory to save results
            distance: Distance to search for SNPs (bp)
            disease_name: Optional disease name for filtering associations
            sample_sheet: Optional sample sheet with metadata
            
        Returns:
            Dictionary with analysis results
        """
        output_path = Path(output_dir)
        output_path.mkdir(exist_ok=True)
        
        print("Loading methylation data...")
        beta_values = self.loader.load_beta_values(methylation_file)
        print(f"Loaded {len(beta_values)} CpG sites for {len(beta_values.columns)} samples")
        
        print("Mapping CpG sites to genomic coordinates...")
        cpg_ids = beta_values.index.tolist()
        cpg_coords = self.loader.get_cpg_coordinates(cpg_ids)
        print(f"Mapped {len(cpg_coords)} CpG sites to coordinates")
        
        if len(cpg_coords) == 0:
            print("Warning: No CpG coordinates found. Please ensure manifest is loaded.")
            return {}
        
        print(f"Finding SNPs within {distance}bp of CpG sites...")
        snp_cpg_pairs = self.snp_finder.find_snps_for_cpgs(cpg_coords, distance=distance)
        print(f"Found {len(snp_cpg_pairs)} SNP-CpG pairs")
        
        if len(snp_cpg_pairs) == 0:
            print("No SNPs found near CpG sites. Try increasing search distance.")
            return {
                'cpg_coordinates': cpg_coords,
                'snp_cpg_pairs': pd.DataFrame()
            }
        
        # Get unique SNP IDs
        snp_ids = snp_cpg_pairs['snp_id'].unique().tolist()
        print(f"Querying disease associations for {len(snp_ids)} unique SNPs...")
        
        # Query disease associations
        disease_associations = []
        for snp_id in snp_ids[:100]:  # Limit to avoid rate limiting
            if disease_name:
                assoc = self.disease_analyzer.query_gwas_catalog(snp_id, trait=disease_name)
            else:
                assoc = self.disease_analyzer.query_gwas_catalog(snp_id)
            
            if len(assoc) > 0:
                disease_associations.append(assoc)
        
        if disease_associations:
            all_associations = pd.concat(disease_associations, ignore_index=True)
            print(f"Found {len(all_associations)} disease associations")
        else:
            all_associations = pd.DataFrame()
            print("No disease associations found in GWAS Catalog")
        
        # Prioritize causal SNPs
        print("Prioritizing causal SNPs...")
        prioritized = self.snp_finder.prioritize_causal_snps(
            snp_cpg_pairs, 
            all_associations
        )
        
        # Save results
        print(f"Saving results to {output_dir}...")
        cpg_coords.to_csv(output_path / "cpg_coordinates.csv", index=False)
        snp_cpg_pairs.to_csv(output_path / "snp_cpg_pairs.csv", index=False)
        
        if len(all_associations) > 0:
            all_associations.to_csv(output_path / "disease_associations.csv", index=False)
        
        if len(prioritized) > 0:
            prioritized.to_csv(output_path / "prioritized_causal_snps.csv", index=False)
            # Save top results
            top_prioritized = prioritized.head(100)
            top_prioritized.to_csv(output_path / "top_100_causal_snps.csv", index=False)
        
        # Create summary report
        self._create_summary_report(output_path, beta_values, cpg_coords, 
                                   snp_cpg_pairs, all_associations, prioritized)
        
        return {
            'methylation_data': beta_values,
            'cpg_coordinates': cpg_coords,
            'snp_cpg_pairs': snp_cpg_pairs,
            'disease_associations': all_associations,
            'prioritized_snps': prioritized
        }
    
    def _create_summary_report(self, output_path: Path, beta_values: pd.DataFrame,
                               cpg_coords: pd.DataFrame, snp_cpg_pairs: pd.DataFrame,
                               disease_associations: pd.DataFrame,
                               prioritized: pd.DataFrame):
        """Create a summary text report"""
        report_path = output_path / "analysis_summary.txt"
        
        with open(report_path, 'w') as f:
            f.write("DNA Methylation and SNP Analysis Summary\n")
            f.write("=" * 50 + "\n\n")
            
            f.write(f"Total CpG sites analyzed: {len(beta_values)}\n")
            f.write(f"CpG sites with coordinates: {len(cpg_coords)}\n")
            f.write(f"Total samples: {len(beta_values.columns)}\n\n")
            
            f.write(f"SNP-CpG pairs found: {len(snp_cpg_pairs)}\n")
            f.write(f"Unique SNPs: {snp_cpg_pairs['snp_id'].nunique() if len(snp_cpg_pairs) > 0 else 0}\n\n")
            
            if len(disease_associations) > 0:
                f.write(f"Disease associations found: {len(disease_associations)}\n")
                f.write(f"Unique diseases/traits: {disease_associations['trait'].nunique()}\n\n")
            
            if len(prioritized) > 0:
                f.write("Top 10 Prioritized Causal SNPs:\n")
                f.write("-" * 50 + "\n")
                top_10 = prioritized.head(10)
                for idx, row in top_10.iterrows():
                    f.write(f"\nSNP: {row.get('snp_id', 'N/A')}\n")
                    f.write(f"  CpG: {row.get('cpg_id', 'N/A')}\n")
                    f.write(f"  Distance: {row.get('distance', 'N/A')} bp\n")
                    f.write(f"  Causal Score: {row.get('causal_score', 'N/A'):.3f}\n")
                    if 'trait' in row and pd.notna(row['trait']):
                        f.write(f"  Disease/Trait: {row['trait']}\n")
                    if 'p_value' in row and pd.notna(row['p_value']):
                        f.write(f"  P-value: {row['p_value']:.2e}\n")


def main():
    """Main CLI entry point"""
    parser = argparse.ArgumentParser(
        description="Analyze Illumina EPIC 850k methylation data and find nearby causal SNPs",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic analysis
  python -m methylation_analyzer.main -i beta_values.csv -o results/
  
  # Analysis with disease filtering
  python -m methylation_analyzer.main -i beta_values.csv -o results/ -d "type 2 diabetes" -dist 5000
  
  # With custom manifest
  python -m methylation_analyzer.main -i beta_values.csv -o results/ -m manifest.csv
        """
    )
    
    parser.add_argument('-i', '--input', required=True,
                       help='Input methylation data file (CSV/TSV with beta values)')
    parser.add_argument('-o', '--output', default='results',
                       help='Output directory for results (default: results/)')
    parser.add_argument('-m', '--manifest', default=None,
                       help='Path to EPIC manifest file (optional)')
    parser.add_argument('-s', '--snp-db', default=None,
                       help='Path to local SNP database VCF file (dbSNP or 1000 Genomes, optional)')
    parser.add_argument('--vcf-type', choices=['dbsnp', '1000genomes'], default=None,
                       help='Type of VCF file (auto-detected if not specified)')
    parser.add_argument('-d', '--disease', default=None,
                       help='Disease/trait name for filtering associations')
    parser.add_argument('-dist', '--distance', type=int, default=10000,
                       help='Maximum distance to search for SNPs in bp (default: 10000)')
    parser.add_argument('--sample-sheet', default=None,
                       help='Sample sheet with metadata (optional)')
    
    args = parser.parse_args()
    
    # Initialize analyzer
    analyzer = MethylationSNPAnalyzer(
        manifest_path=args.manifest,
        snp_db_path=args.snp_db,
        max_distance=args.distance,
        vcf_type=args.vcf_type
    )
    
    # Run analysis
    try:
        results = analyzer.analyze(
            methylation_file=args.input,
            output_dir=args.output,
            distance=args.distance,
            disease_name=args.disease,
            sample_sheet=args.sample_sheet
        )
        
        print("\nAnalysis complete!")
        print(f"Results saved to: {args.output}")
        
    except Exception as e:
        print(f"Error during analysis: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)
    finally:
        # Cleanup
        if hasattr(analyzer, 'snp_finder'):
            analyzer.snp_finder.close()


if __name__ == "__main__":
    main()

