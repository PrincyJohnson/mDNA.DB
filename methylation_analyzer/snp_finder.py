"""
Module for finding SNPs near CpG sites and assessing disease associations
"""

import pandas as pd
import numpy as np
from typing import List, Dict, Optional, Tuple
import warnings
from pathlib import Path
import time
import pysam
import os

# Optional import for API calls (only needed if VCF file is not available)
try:
    import requests
    REQUESTS_AVAILABLE = True
except (ImportError, PermissionError, OSError):
    REQUESTS_AVAILABLE = False
    requests = None


class SNPFinder:
    """
    Finds SNPs near CpG sites and retrieves disease association information
    """
    
    # dbSNP API endpoints
    DBSNP_API_BASE = "https://api.ncbi.nlm.nih.gov/variation/v0"
    ENSEMBL_API_BASE = "https://rest.ensembl.org"
    
    def __init__(self, snp_db_path: Optional[str] = None, max_distance: int = 10000,
                 vcf_type: Optional[str] = None):
        """
        Initialize SNP finder
        
        Args:
            snp_db_path: Path to local SNP database (VCF file, can be bgzipped with .tbi index)
            max_distance: Maximum distance (bp) to search for SNPs around CpG sites
            vcf_type: Type of VCF file - 'dbsnp', '1000genomes', or None (auto-detect)
        """
        self.snp_db_path = snp_db_path
        self.max_distance = max_distance
        self.snp_cache = {}
        self.vcf_type = vcf_type
        self.vcf_file = None
        self.vcf_has_chr_prefix = True  # Cache for chromosome prefix detection
        self._open_vcf_if_available()
    
    def find_nearby_snps(self, cpg_coords: pd.DataFrame, 
                        chromosome: str, position: int, 
                        distance: Optional[int] = None) -> pd.DataFrame:
        """
        Find SNPs near a specific genomic position
        
        Args:
            cpg_coords: DataFrame with CpG coordinates
            chromosome: Chromosome (e.g., 'chr1', '1')
            position: Genomic position
            distance: Search distance (defaults to self.max_distance)
            
        Returns:
            DataFrame with nearby SNPs and their distances
        """
        distance = distance or self.max_distance
        
        # Normalize chromosome format
        chrom = self._normalize_chromosome(chromosome)
        
        # Search in local database if available
        if self.vcf_file is not None:
            snps = self._search_local_db(chrom, position, distance)
        else:
            # Use API search (slower but no local DB required)
            snps = self._search_via_api(chrom, position, distance)
        
        if len(snps) > 0:
            # Ensure distance column exists (may already be calculated in _parse_vcf_record)
            if 'distance' not in snps.columns:
                snps['distance'] = abs(snps['position'] - position)
            snps = snps.sort_values('distance')
        
        return snps
    
    def _normalize_chromosome(self, chrom: str) -> str:
        """Normalize chromosome format"""
        chrom = str(chrom).replace('chr', '').replace('Chr', '')
        if chrom == '23':
            return 'X'
        elif chrom == '24':
            return 'Y'
        return chrom
    
    def _normalize_chromosome_for_vcf(self, chrom: str, vcf_has_chr_prefix: bool = True) -> str:
        """
        Normalize chromosome format for VCF file
        
        Args:
            chrom: Chromosome string
            vcf_has_chr_prefix: Whether VCF uses 'chr' prefix
            
        Returns:
            Normalized chromosome string for VCF
        """
        chrom = str(chrom).replace('chr', '').replace('Chr', '')
        if chrom == '23':
            chrom = 'X'
        elif chrom == '24':
            chrom = 'Y'
        elif chrom.upper() == 'MT':
            chrom = 'M'
        
        if vcf_has_chr_prefix:
            return f'chr{chrom}'
        else:
            return chrom
    
    def _open_vcf_if_available(self):
        """
        Open VCF file if path is provided and file exists.
        
        IMPORTANT: VCF files are opened in READ-ONLY mode.
        The original file is NEVER modified - only read from.
        """
        if self.snp_db_path and Path(self.snp_db_path).exists():
            try:
                # Ensure file is readable (not checking write permissions - we don't need them)
                if not os.access(self.snp_db_path, os.R_OK):
                    raise PermissionError(f"Cannot read VCF file: {self.snp_db_path}")
                
                # Check if file is bgzipped (has .gz extension)
                if str(self.snp_db_path).endswith('.gz'):
                    # Check for tabix index
                    tbi_path = f"{self.snp_db_path}.tbi"
                    if Path(tbi_path).exists():
                        # Open in read-only mode (default for pysam.VariantFile)
                        self.vcf_file = pysam.VariantFile(self.snp_db_path, index_filename=tbi_path)
                        print(f"Opened indexed VCF file (read-only): {self.snp_db_path}")
                    else:
                        warnings.warn(f"VCF file is bgzipped but no .tbi index found at {tbi_path}. "
                                    "Indexing recommended for faster queries. Opening without index...")
                        # Open in read-only mode
                        self.vcf_file = pysam.VariantFile(self.snp_db_path)
                        print(f"Opened VCF file (read-only, unindexed): {self.snp_db_path}")
                else:
                    # Uncompressed VCF - open in read-only mode
                    self.vcf_file = pysam.VariantFile(self.snp_db_path)
                    print(f"Opened VCF file (read-only): {self.snp_db_path}")
                
                # Auto-detect VCF type if not specified
                if self.vcf_type is None:
                    self.vcf_type = self._detect_vcf_type()
                    print(f"Detected VCF type: {self.vcf_type}")
                
                # Cache chromosome prefix format
                self.vcf_has_chr_prefix = self._get_vcf_chr_prefix()
                
            except Exception as e:
                warnings.warn(f"Failed to open VCF file {self.snp_db_path}: {e}")
                self.vcf_file = None
        else:
            self.vcf_file = None
    
    def _detect_vcf_type(self) -> str:
        """
        Detect VCF type (dbSNP or 1000 Genomes) based on header/format
        
        Returns:
            'dbsnp', '1000genomes', or 'unknown'
        """
        if self.vcf_file is None:
            return 'unknown'
        
        # Check header for clues
        header = str(self.vcf_file.header)
        header_lower = header.lower()
        
        if 'dbsnp' in header_lower or 'db snp' in header_lower:
            return 'dbsnp'
        elif '1000genomes' in header_lower or '1000 genomes' in header_lower:
            return '1000genomes'
        else:
            # Try to detect from sample names or other metadata
            # dbSNP typically has no samples, 1000 Genomes has sample columns
            if len(list(self.vcf_file.header.samples)) == 0:
                return 'dbsnp'  # Likely dbSNP (no sample data)
            else:
                return '1000genomes'  # Likely 1000 Genomes (has sample data)
    
    def _get_vcf_chr_prefix(self) -> bool:
        """Check if VCF file uses 'chr' prefix in chromosome names"""
        if self.vcf_file is None:
            return True  # Default assumption
        
        # Check header first (doesn't consume records)
        try:
            header = str(self.vcf_file.header)
            # Check contig lines in header
            if '##contig=<ID=chr1' in header or '##contig=<ID=chr2' in header:
                return True
            elif '##contig=<ID=1,' in header or '##contig=<ID=2,' in header:
                # Check if both formats exist, prefer chr format
                has_chr = '##contig=<ID=chr' in header
                has_nochr = '##contig=<ID=1,' in header or '##contig=<ID=2,' in header
                if has_chr:
                    return True
                elif has_nochr and not has_chr:
                    return False
        except:
            pass
        
        # If header check didn't work, try to peek at contigs
        try:
            contigs = list(self.vcf_file.header.contigs.keys())
            if contigs:
                first_contig = contigs[0]
                return first_contig.startswith('chr')
        except:
            pass
        
        # Default assumption
        return True
    
    def _apply_qc_filters(self, snps_df: pd.DataFrame, 
                         min_call_rate: float = 0.95,
                         min_maf: float = 0.01) -> pd.DataFrame:
        """
        Apply quality control filters to SNP data
        
        Args:
            snps_df: DataFrame with SNP data
            min_call_rate: Minimum call rate (proportion of samples with called genotypes)
            min_maf: Minimum minor allele frequency
            
        Returns:
            Filtered DataFrame
        """
        if len(snps_df) == 0:
            return snps_df
        
        filtered = snps_df.copy()
        
        # 1. Ensure bi-allelic SNPs only (already filtered in _parse_vcf_record, but double-check)
        # Check that ref and alt are single nucleotides
        if 'ref_allele' in filtered.columns and 'alt_allele' in filtered.columns:
            mask = (
                (filtered['ref_allele'].str.len() == 1) &
                (filtered['alt_allele'].str.len() == 1) &
                (filtered['ref_allele'].isin(['A', 'T', 'G', 'C'])) &
                (filtered['alt_allele'].isin(['A', 'T', 'G', 'C']))
            )
            filtered = filtered[mask].copy()
        
        # 2. Filter by call rate (if available in VCF)
        # Note: 1000 Genomes VCF files typically have high call rates
        # This would require parsing sample genotypes, which is computationally expensive
        # For now, we rely on the VCF FILTER field
        if 'filter' in filtered.columns:
            # Keep only PASS variants or variants without filter flags
            filtered = filtered[
                (filtered['filter'] == 'PASS') | 
                (filtered['filter'].isna()) |
                (filtered['filter'] == '')
            ].copy()
        
        # 3. Filter by minor allele frequency
        if 'allele_frequency' in filtered.columns:
            # Calculate MAF (minor allele frequency)
            # MAF = min(AF, 1-AF)
            filtered['maf'] = filtered['allele_frequency'].apply(
                lambda x: min(x, 1-x) if pd.notna(x) and 0 <= x <= 1 else np.nan
            )
            # Filter by minimum MAF
            filtered = filtered[
                (filtered['maf'] >= min_maf) | 
                (filtered['maf'].isna())
            ].copy()
        
        return filtered
    
    def _normalize_chromosome_names(self, chrom: str, target_format: str = 'numeric') -> str:
        """
        Normalize chromosome names to ensure consistency
        
        Args:
            chrom: Chromosome string (e.g., '1', 'chr1', 'X', 'chrX')
            target_format: Target format - 'numeric' (1, 2, ..., X, Y) or 'chr' (chr1, chr2, ..., chrX, chrY)
            
        Returns:
            Normalized chromosome string
        """
        chrom_str = str(chrom).strip()
        
        # Remove 'chr' prefix if present
        if chrom_str.lower().startswith('chr'):
            chrom_str = chrom_str[3:]
        
        # Handle special chromosomes
        if chrom_str == '23' or chrom_str.upper() == 'X':
            chrom_str = 'X'
        elif chrom_str == '24' or chrom_str.upper() == 'Y':
            chrom_str = 'Y'
        elif chrom_str.upper() == 'MT' or chrom_str.upper() == 'M':
            chrom_str = 'MT'
        
        # Apply target format
        if target_format == 'chr':
            return f'chr{chrom_str}'
        else:
            return chrom_str
    
    def _validate_genome_build(self, cpg_chrom: str, cpg_pos: int, 
                               vcf_chrom: str, vcf_pos: int) -> bool:
        """
        Validate genome build consistency between CpG coordinates and VCF
        
        Args:
            cpg_chrom: CpG chromosome
            cpg_pos: CpG position
            vcf_chrom: VCF chromosome
            vcf_pos: VCF position
            
        Returns:
            True if coordinates are consistent (same chromosome, reasonable position)
        """
        # Normalize chromosome names
        cpg_chrom_norm = self._normalize_chromosome_names(cpg_chrom, 'numeric')
        vcf_chrom_norm = self._normalize_chromosome_names(vcf_chrom, 'numeric')
        
        # Check chromosome match
        if cpg_chrom_norm != vcf_chrom_norm:
            return False
        
        # Check that positions are reasonable (within chromosome bounds)
        # Approximate chromosome lengths (GRCh37/hg19)
        chr_lengths = {
            '1': 249250621, '2': 243199373, '3': 198022430, '4': 191154276,
            '5': 180915260, '6': 171115067, '7': 159138663, '8': 146364022,
            '9': 141213431, '10': 135534747, '11': 135006516, '12': 133851895,
            '13': 115169878, '14': 107349540, '15': 102531392, '16': 90354753,
            '17': 81195210, '18': 78077248, '19': 59128983, '20': 63025520,
            '21': 48129895, '22': 51304566, 'X': 155270560, 'Y': 59373566, 'MT': 16569
        }
        
        max_pos = chr_lengths.get(cpg_chrom_norm, 300000000)  # Default to large value
        
        if cpg_pos < 1 or cpg_pos > max_pos:
            return False
        if vcf_pos < 1 or vcf_pos > max_pos:
            return False
        
        return True
    
    def _search_local_db(self, chrom: str, position: int, distance: int) -> pd.DataFrame:
        """
        Search local SNP database (VCF format)
        
        Args:
            chrom: Chromosome number
            position: Genomic position
            distance: Search distance
            
        Returns:
            DataFrame with SNP information
        """
        if self.vcf_file is None:
            warnings.warn("VCF file not available. Falling back to API search.")
            return self._search_via_api(chrom, position, distance)
        
        try:
            # Determine chromosome format for VCF (use cached value)
            vcf_chrom = self._normalize_chromosome_for_vcf(chrom, self.vcf_has_chr_prefix)
            
            # Calculate search region
            start_pos = max(1, position - distance)
            end_pos = position + distance
            
            snp_data = []
            
            # Query VCF file by region
            try:
                # Try to fetch variants in the region
                # pysam.VariantFile.fetch() works for indexed VCF files
                if str(self.snp_db_path).endswith('.gz') and Path(f"{self.snp_db_path}.tbi").exists():
                    # Indexed VCF - fast region query
                    for record in self.vcf_file.fetch(vcf_chrom, start_pos, end_pos):
                        snp_info = self._parse_vcf_record(record, chrom, position)
                        if snp_info:
                            snp_data.append(snp_info)
                else:
                    # Unindexed VCF - need to iterate (slower)
                    # Note: For unindexed files, we need to scan through
                    # This is slow for large files - indexing is strongly recommended
                    for record in self.vcf_file:
                        if record.chrom == vcf_chrom:
                            if start_pos <= record.pos <= end_pos:
                                snp_info = self._parse_vcf_record(record, chrom, position)
                                if snp_info:
                                    snp_data.append(snp_info)
                            elif record.pos > end_pos:
                                # Past the region, can break if sorted
                                break
                
            except Exception as e:
                warnings.warn(f"Error querying VCF region {vcf_chrom}:{start_pos}-{end_pos}: {e}")
                # Fallback to API
                return self._search_via_api(chrom, position, distance)
            
            if snp_data:
                snps_df = pd.DataFrame(snp_data)
                # Apply QC filters
                snps_df = self._apply_qc_filters(snps_df, min_call_rate=0.95, min_maf=0.01)
                return snps_df
            else:
                return pd.DataFrame(columns=['snp_id', 'chromosome', 'position', 'alleles', 
                                            'ref_allele', 'alt_allele', 'quality', 'filter', 'info', 'allele_frequency'])
        
        except Exception as e:
            warnings.warn(f"Error searching local VCF database: {e}. Falling back to API.")
            return self._search_via_api(chrom, position, distance)
    
    def _parse_vcf_record(self, record, original_chrom: str, target_position: int) -> Optional[Dict]:
        """
        Parse a VCF record into a dictionary with QC checks
        
        Args:
            record: pysam VariantRecord object
            original_chrom: Original chromosome string (for output)
            target_position: Target CpG position (for distance calculation)
            
        Returns:
            Dictionary with SNP information or None if not a valid bi-allelic SNP
        """
        try:
            # QC Step 3: Only include bi-allelic SNPs (single nucleotide variants)
            # Exclude indels and multi-allelic variants
            if not (len(record.ref) == 1 and len(record.alts) == 1 and len(record.alts[0]) == 1):
                return None
            
            # Ensure alleles are valid nucleotides
            ref_allele = record.ref.upper()
            alt_allele = record.alts[0].upper() if record.alts else 'N'
            
            if ref_allele not in ['A', 'T', 'G', 'C'] or alt_allele not in ['A', 'T', 'G', 'C']:
                return None
            
            # QC Step 2: Normalize chromosome naming
            vcf_chrom = record.chrom
            normalized_chrom = self._normalize_chromosome_names(vcf_chrom, 'numeric')
            
            # QC Step 1: Validate genome build consistency
            if not self._validate_genome_build(original_chrom, target_position, vcf_chrom, record.pos):
                return None
            
            # Extract SNP ID (rs number)
            snp_id = record.id if record.id and record.id != '.' else f"chr{record.chrom}:{record.pos}"
            
            # Handle different VCF formats
            if self.vcf_type == 'dbsnp':
                # dbSNP format - ID field typically has rs number
                if record.id and record.id.startswith('rs'):
                    snp_id = record.id
            elif self.vcf_type == '1000genomes':
                # 1000 Genomes format - may have rs numbers in ID or INFO
                if record.id and record.id.startswith('rs'):
                    snp_id = record.id
                elif 'RS' in record.info:
                    # Sometimes rs number is in INFO field
                    rs_info = record.info.get('RS', [])
                    if rs_info and len(rs_info) > 0:
                        snp_id = f"rs{rs_info[0]}" if not str(rs_info[0]).startswith('rs') else str(rs_info[0])
            
            # Get alleles (already validated above)
            alleles = [ref_allele, alt_allele]
            
            # Get quality and filter info
            quality = record.qual if record.qual else np.nan
            filter_status = ','.join(record.filter.keys()) if record.filter else 'PASS'
            
            # Extract additional info
            info_dict = {}
            allele_frequency = np.nan
            maf_global = np.nan
            maf_eur = np.nan
            maf_afr = np.nan
            maf_eas = np.nan
            maf_sas = np.nan
            maf_amr = np.nan
            variant_type = 'SNP'
            gene = ''
            region = ''
            
            # Helper function to extract AF and calculate MAF
            def extract_af_and_maf(af_value):
                """Extract allele frequency and calculate MAF from VCF INFO field"""
                af = np.nan
                maf = np.nan
                if isinstance(af_value, (list, tuple)) and len(af_value) > 0:
                    try:
                        af = float(af_value[0]) if pd.notna(af_value[0]) else np.nan
                        if pd.notna(af) and 0 <= af <= 1:
                            maf = min(af, 1 - af)
                    except (ValueError, TypeError):
                        pass
                elif pd.notna(af_value) and not isinstance(af_value, (list, tuple)):
                    try:
                        af = float(af_value)
                        if pd.notna(af) and 0 <= af <= 1:
                            maf = min(af, 1 - af)
                    except (ValueError, TypeError):
                        pass
                return af, maf
            
            if record.info:
                # Common INFO fields
                # Global allele frequency (AF)
                if 'AF' in record.info:
                    af_value = record.info.get('AF', [np.nan])
                    allele_frequency, maf_global = extract_af_and_maf(af_value)
                    info_dict['allele_frequency'] = allele_frequency
                    info_dict['maf_global'] = maf_global
                
                # Population-specific allele frequencies (1000 Genomes super-populations)
                # These are calculated from AC (Allele Count) and AN (Allele Number) for each super-population
                # EUR (European)
                if 'EUR_AF' in record.info:
                    eur_af = record.info.get('EUR_AF', [np.nan])
                    _, maf_eur = extract_af_and_maf(eur_af)
                
                # AFR (African)
                if 'AFR_AF' in record.info:
                    afr_af = record.info.get('AFR_AF', [np.nan])
                    _, maf_afr = extract_af_and_maf(afr_af)
                
                # EAS (East Asian)
                if 'EAS_AF' in record.info:
                    eas_af = record.info.get('EAS_AF', [np.nan])
                    _, maf_eas = extract_af_and_maf(eas_af)
                
                # SAS (South Asian)
                if 'SAS_AF' in record.info:
                    sas_af = record.info.get('SAS_AF', [np.nan])
                    _, maf_sas = extract_af_and_maf(sas_af)
                
                # AMR (American)
                if 'AMR_AF' in record.info:
                    amr_af = record.info.get('AMR_AF', [np.nan])
                    _, maf_amr = extract_af_and_maf(amr_af)
                
                # Variant type
                if 'VT' in record.info:
                    variant_type = record.info.get('VT', ['SNP'])[0] if isinstance(record.info.get('VT'), list) else record.info.get('VT', 'SNP')
                elif 'VARCLASS' in record.info:
                    variant_type = record.info.get('VARCLASS', ['SNP'])[0] if isinstance(record.info.get('VARCLASS'), list) else record.info.get('VARCLASS', 'SNP')
                
                # Gene information
                if 'GENE' in record.info:
                    gene = record.info.get('GENE', [''])[0] if isinstance(record.info.get('GENE'), list) else record.info.get('GENE', '')
                elif 'GENEINFO' in record.info:
                    gene_info = record.info.get('GENEINFO', [''])
                    if isinstance(gene_info, list) and len(gene_info) > 0:
                        gene = str(gene_info[0]).split(':')[0] if ':' in str(gene_info[0]) else str(gene_info[0])
                    else:
                        gene = str(gene_info).split(':')[0] if ':' in str(gene_info) else str(gene_info)
                
                # Region information (e.g., exonic, intronic, intergenic)
                if 'REGION' in record.info:
                    region = record.info.get('REGION', [''])[0] if isinstance(record.info.get('REGION'), list) else record.info.get('REGION', '')
                elif 'FUNCTIONAL_CLASS' in record.info:
                    region = record.info.get('FUNCTIONAL_CLASS', [''])[0] if isinstance(record.info.get('FUNCTIONAL_CLASS'), list) else record.info.get('FUNCTIONAL_CLASS', '')
                
                if 'MAF' in record.info:
                    maf_value = record.info.get('MAF', [np.nan])
                    if isinstance(maf_value, list) and len(maf_value) > 0:
                        info_dict['minor_allele_freq'] = maf_value[0]
                    else:
                        info_dict['minor_allele_freq'] = maf_value
            
            return {
                'snp_id': snp_id,
                'chromosome': original_chrom,
                'position': record.pos,
                'alleles': alleles,
                'ref_allele': ref_allele,
                'alt_allele': alt_allele,
                'allele_frequency': allele_frequency,  # Direct column for easier access
                'maf_global': maf_global,
                'maf_eur': maf_eur,
                'maf_afr': maf_afr,
                'maf_eas': maf_eas,
                'maf_sas': maf_sas,
                'maf_amr': maf_amr,
                'variant_type': variant_type,
                'gene': gene,
                'region': region,
                'quality': quality,
                'filter': filter_status,
                'info': info_dict,
                'distance': abs(record.pos - target_position)
            }
                
        except Exception as e:
            warnings.warn(f"Error parsing VCF record: {e}")
            return None
    
    def _search_via_api(self, chrom: str, position: int, distance: int) -> pd.DataFrame:
        """
        Search for SNPs via Ensembl REST API
        
        Args:
            chrom: Chromosome number
            position: Genomic position
            distance: Search distance
            
        Returns:
            DataFrame with SNP information
        """
        if not REQUESTS_AVAILABLE:
            warnings.warn("requests library not available. API search disabled. Please use a local VCF file.")
            return pd.DataFrame(columns=['snp_id', 'chromosome', 'position', 'alleles', 'consequence'])
        
        try:
            # Use Ensembl REST API to find variants
            url = f"{self.ENSEMBL_API_BASE}/overlap/region/human/{chrom}:{position-distance}-{position+distance}"
            params = {'feature': 'variation', 'content-type': 'application/json'}
            
            response = requests.get(url, params=params, timeout=30)
            response.raise_for_status()
            
            variants = response.json()
            
            if not variants:
                return pd.DataFrame(columns=['snp_id', 'chromosome', 'position', 'alleles', 'consequence'])
            
            # Parse variant data
            snp_data = []
            for var in variants:
                if 'id' in var and 'start' in var:
                    snp_data.append({
                        'snp_id': var.get('id', ''),
                        'chromosome': chrom,
                        'position': var.get('start', position),
                        'alleles': var.get('alleles', []),
                        'consequence': var.get('consequence_type', 'unknown')
                    })
            
            return pd.DataFrame(snp_data)
            
        except Exception as e:
            warnings.warn(f"API search failed: {e}. Returning empty results.")
            return pd.DataFrame(columns=['snp_id', 'chromosome', 'position', 'alleles', 'consequence'])
    
    def find_snps_for_cpgs(self, cpg_coords: pd.DataFrame, 
                           distance: Optional[int] = None) -> pd.DataFrame:
        """
        Find SNPs for multiple CpG sites
        
        Args:
            cpg_coords: DataFrame with columns: IlmnID, CHR, MAPINFO
            distance: Search distance (defaults to self.max_distance)
            
        Returns:
            DataFrame with CpG-SNP pairs and distances
        """
        distance = distance or self.max_distance
        results = []
        
        for idx, row in cpg_coords.iterrows():
            cpg_id = row['IlmnID']
            chrom = row['CHR']
            pos = int(row['MAPINFO'])
            
            snps = self.find_nearby_snps(cpg_coords, chrom, pos, distance)
            
            if len(snps) > 0:
                snps['cpg_id'] = cpg_id
                snps['cpg_chrom'] = chrom
                snps['cpg_position'] = pos
                results.append(snps)
            
            # Rate limiting only for API calls (not needed for local VCF)
            if self.vcf_file is None:
                time.sleep(0.1)
        
        if results:
            return pd.concat(results, ignore_index=True)
        else:
            return pd.DataFrame(columns=['cpg_id', 'snp_id', 'chromosome', 'position', 
                                        'distance', 'alleles', 'consequence'])
    
    def get_disease_associations(self, snp_ids: List[str]) -> pd.DataFrame:
        """
        Retrieve disease associations for SNPs from public databases
        
        Args:
            snp_ids: List of SNP identifiers (rs IDs)
            
        Returns:
            DataFrame with SNP-disease associations
        """
        associations = []
        
        for snp_id in snp_ids:
            if snp_id in self.snp_cache:
                associations.append(self.snp_cache[snp_id])
                continue
            
            try:
                # Query dbSNP/ClinVar via API
                # Note: This is a simplified version
                # In production, use proper API endpoints or local databases
                assoc_data = self._query_disease_db(snp_id)
                
                if assoc_data:
                    associations.extend(assoc_data)
                    self.snp_cache[snp_id] = assoc_data
                
                # Rate limiting
                time.sleep(0.2)
                
            except Exception as e:
                warnings.warn(f"Failed to get associations for {snp_id}: {e}")
        
        if associations:
            return pd.DataFrame(associations)
        else:
            return pd.DataFrame(columns=['snp_id', 'disease', 'association_type', 
                                        'evidence_level', 'p_value', 'odds_ratio'])
    
    def _query_disease_db(self, snp_id: str) -> List[Dict]:
        """
        Query disease association databases
        
        Args:
            snp_id: SNP identifier (rs ID)
            
        Returns:
            List of association dictionaries
        """
        # Placeholder for disease association queries
        # In production, integrate with:
        # - ClinVar API
        # - GWAS Catalog API
        # - dbSNP
        # - Local curated databases
        
        # For now, return empty (user can add their own database)
        return []
    
    def prioritize_causal_snps(self, snp_cpg_pairs: pd.DataFrame, 
                               disease_associations: pd.DataFrame,
                               distance_weight: float = 0.3,
                               evidence_weight: float = 0.7) -> pd.DataFrame:
        """
        Prioritize SNPs based on distance and disease evidence
        
        Args:
            snp_cpg_pairs: DataFrame with CpG-SNP pairs
            disease_associations: DataFrame with disease associations
            distance_weight: Weight for distance score (0-1)
            evidence_weight: Weight for evidence score (0-1)
            
        Returns:
            Prioritized DataFrame with causal scores
        """
        # Merge SNP-CpG pairs with disease associations
        merged = snp_cpg_pairs.merge(
            disease_associations,
            on='snp_id',
            how='left'
        )
        
        # Calculate distance score (closer = higher score)
        max_dist = merged['distance'].max() if len(merged) > 0 else self.max_distance
        merged['distance_score'] = 1 - (merged['distance'] / max_dist)
        
        # Calculate evidence score (simplified)
        merged['evidence_score'] = 0.5  # Default
        if 'p_value' in merged.columns:
            merged.loc[merged['p_value'].notna(), 'evidence_score'] = \
                1 - np.log10(merged.loc[merged['p_value'].notna(), 'p_value'].clip(lower=1e-10)) / 10
        
        # Calculate causal score
        merged['causal_score'] = (
            distance_weight * merged['distance_score'] +
            evidence_weight * merged['evidence_score']
        )
        
        # Sort by causal score
        merged = merged.sort_values('causal_score', ascending=False)
        
        return merged
    
    def close(self):
        """
        Close VCF file if open.
        
        Note: This only closes the file handle. The original VCF file
        is never modified - it remains unchanged on disk.
        """
        if self.vcf_file is not None:
            self.vcf_file.close()
            self.vcf_file = None
            print("VCF file closed (original file unchanged)")
    
    def __enter__(self):
        """Context manager entry"""
        return self
    
    def __exit__(self, exc_type, exc_val, exc_tb):
        """Context manager exit"""
        self.close()

