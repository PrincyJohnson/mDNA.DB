"""
Utility functions for methylation analysis
"""

import pandas as pd
# Optional import for API calls
try:
    import requests
    REQUESTS_AVAILABLE = True
except (ImportError, PermissionError, OSError):
    REQUESTS_AVAILABLE = False
    requests = None
from pathlib import Path
from typing import Optional
import zipfile
import io


def download_epic_manifest(output_path: str = "EPIC_manifest.csv") -> str:
    """
    Download EPIC manifest file from Illumina
    
    Note: This is a placeholder. The actual manifest requires
    registration and download from Illumina's website.
    
    Args:
        output_path: Path to save the manifest file
        
    Returns:
        Path to downloaded manifest file
    """
    # Note: The actual manifest URL requires authentication
    # Users should download manually from:
    # https://support.illumina.com/downloads/infinium-methylationepic-v1-0-product-files.html
    
    print("EPIC manifest download requires manual registration.")
    print("Please download from: https://support.illumina.com/downloads/")
    print("infinium-methylationepic-v1-0-product-files.html")
    print(f"Then place it at: {output_path}")
    
    return output_path


def validate_methylation_data(data: pd.DataFrame) -> bool:
    """
    Validate methylation data format
    
    Args:
        data: DataFrame with methylation data
        
    Returns:
        True if valid, raises ValueError if not
    """
    if data.empty:
        raise ValueError("Methylation data is empty")
    
    # Check if values are in valid range (0-1 for beta, or reasonable for M-values)
    min_val = data.min().min()
    max_val = data.max().max()
    
    if min_val < -10 or max_val > 10:
        # Likely M-values, which is fine
        pass
    elif min_val < 0 or max_val > 1:
        raise ValueError(f"Methylation values out of range: [{min_val}, {max_val}]. "
                        "Expected beta values (0-1) or M-values.")
    
    return True


def format_chromosome(chrom: str) -> str:
    """
    Format chromosome string consistently
    
    Args:
        chrom: Chromosome string (e.g., '1', 'chr1', 'Chr1', '23', 'X')
        
    Returns:
        Normalized chromosome string
    """
    chrom = str(chrom).strip()
    
    # Remove 'chr' prefix if present
    if chrom.lower().startswith('chr'):
        chrom = chrom[3:]
    
    # Handle special chromosomes
    if chrom == '23':
        return 'X'
    elif chrom == '24':
        return 'Y'
    elif chrom.upper() == 'MT':
        return 'M'
    
    return chrom


def calculate_distance(pos1: int, pos2: int) -> int:
    """Calculate absolute distance between two positions"""
    return abs(pos1 - pos2)


def filter_by_distance(df: pd.DataFrame, max_distance: int,
                      pos1_col: str, pos2_col: str) -> pd.DataFrame:
    """
    Filter DataFrame by distance between two position columns
    
    Args:
        df: DataFrame to filter
        max_distance: Maximum allowed distance
        pos1_col: Name of first position column
        pos2_col: Name of second position column
        
    Returns:
        Filtered DataFrame
    """
    df = df.copy()
    df['distance'] = df.apply(
        lambda row: calculate_distance(row[pos1_col], row[pos2_col]),
        axis=1
    )
    return df[df['distance'] <= max_distance]


def merge_snp_cpg_data(snp_data: pd.DataFrame, 
                       cpg_data: pd.DataFrame,
                       merge_key: str = 'cpg_id') -> pd.DataFrame:
    """
    Merge SNP and CpG data
    
    Args:
        snp_data: DataFrame with SNP information
        cpg_data: DataFrame with CpG information
        merge_key: Column name to merge on
        
    Returns:
        Merged DataFrame
    """
    return snp_data.merge(cpg_data, on=merge_key, how='inner')


