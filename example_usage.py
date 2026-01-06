"""
Example script demonstrating how to use the methylation analyzer
"""

from methylation_analyzer.main import MethylationSNPAnalyzer
import pandas as pd
import numpy as np

def create_example_data():
    """Create example methylation data for testing"""
    # Example CpG IDs from EPIC array
    cpg_ids = [
        'cg00000029', 'cg00000108', 'cg00000109', 'cg00000165',
        'cg00000236', 'cg00000289', 'cg00000292', 'cg00000321',
        'cg00000363', 'cg00000622'
    ]
    
    # Create example beta values (0-1 range)
    np.random.seed(42)
    n_samples = 10
    beta_values = pd.DataFrame(
        np.random.beta(2, 2, size=(len(cpg_ids), n_samples)),
        index=cpg_ids,
        columns=[f'Sample_{i+1}' for i in range(n_samples)]
    )
    
    # Save to CSV
    beta_values.to_csv('example_beta_values.csv')
    print("Created example_beta_values.csv")
    return 'example_beta_values.csv'


def example_basic_analysis():
    """Example: Basic analysis workflow"""
    print("\n=== Example: Basic Analysis ===\n")
    
    # Create example data
    data_file = create_example_data()
    
    # Initialize analyzer
    analyzer = MethylationSNPAnalyzer(max_distance=10000)
    
    # Run analysis
    results = analyzer.analyze(
        methylation_file=data_file,
        output_dir="example_results/",
        distance=10000
    )
    
    print("\nAnalysis complete!")
    print(f"Found {len(results.get('cpg_coordinates', []))} CpG sites with coordinates")
    print(f"Found {len(results.get('snp_cpg_pairs', []))} SNP-CpG pairs")
    
    return results


def example_with_disease_filtering():
    """Example: Analysis with disease filtering"""
    print("\n=== Example: Disease-Specific Analysis ===\n")
    
    analyzer = MethylationSNPAnalyzer(max_distance=5000)
    
    results = analyzer.analyze(
        methylation_file='example_beta_values.csv',
        output_dir="example_results_disease/",
        distance=5000,
        disease_name="diabetes"
    )
    
    print("\nDisease-specific analysis complete!")
    if len(results.get('disease_associations', [])) > 0:
        print(f"Found {len(results['disease_associations'])} disease associations")
    
    return results


def example_programmatic_access():
    """Example: Accessing individual components"""
    print("\n=== Example: Programmatic Access ===\n")
    
    from methylation_analyzer.data_loader import IlluminaEPICLoader
    from methylation_analyzer.snp_finder import SNPFinder
    
    # Load data
    loader = IlluminaEPICLoader()
    beta_values = loader.load_beta_values('example_beta_values.csv')
    
    # Convert to M-values
    m_values = loader.beta_to_mvalue(beta_values)
    print(f"Converted {len(m_values)} CpG sites to M-values")
    
    # Find SNPs for specific CpG
    snp_finder = SNPFinder(max_distance=10000)
    
    # Example: Find SNPs near a specific position
    # (In real usage, you'd get coordinates from manifest)
    cpg_coords = pd.DataFrame({
        'IlmnID': ['cg00000029'],
        'CHR': ['1'],
        'MAPINFO': [15865],
        'Strand': ['F']
    })
    
    snps = snp_finder.find_snps_for_cpgs(cpg_coords, distance=10000)
    print(f"Found {len(snps)} SNPs near CpG sites")
    
    return snps


if __name__ == "__main__":
    print("DNA Methylation and SNP Analysis - Example Usage")
    print("=" * 60)
    
    # Run examples
    try:
        # Example 1: Basic analysis
        example_basic_analysis()
        
        # Example 2: Disease filtering
        # example_with_disease_filtering()
        
        # Example 3: Programmatic access
        # example_programmatic_access()
        
    except Exception as e:
        print(f"Error running examples: {e}")
        print("\nNote: Some examples require internet connection for API queries")
        print("and may need the EPIC manifest file for full functionality.")



