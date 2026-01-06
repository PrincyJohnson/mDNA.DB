"""
Module for analyzing disease associations with methylation and SNPs
"""

import pandas as pd
import numpy as np
from typing import List, Dict, Optional
import requests
import warnings


class DiseaseAnalyzer:
    """
    Analyzes disease associations for methylation sites and nearby SNPs
    """
    
    GWAS_CATALOG_API = "https://www.ebi.ac.uk/gwas/rest/api"
    CLINVAR_API = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    
    def __init__(self):
        """Initialize disease analyzer"""
        self.association_cache = {}
    
    def query_gwas_catalog(self, snp_id: str, trait: Optional[str] = None) -> pd.DataFrame:
        """
        Query GWAS Catalog for SNP-trait associations
        
        Args:
            snp_id: SNP identifier (rs ID)
            trait: Optional trait/disease name to filter
            
        Returns:
            DataFrame with GWAS associations
        """
        try:
            url = f"{self.GWAS_CATALOG_API}/singleNucleotidePolymorphisms/{snp_id}/associations"
            response = requests.get(url, timeout=30)
            response.raise_for_status()
            
            data = response.json()
            
            associations = []
            if '_embedded' in data and 'associations' in data['_embedded']:
                for assoc in data['_embedded']['associations']:
                    trait_info = assoc.get('_links', {}).get('trait', {})
                    trait_name = trait_info.get('href', '').split('/')[-1] if trait_info else 'unknown'
                    
                    if trait and trait.lower() not in trait_name.lower():
                        continue
                    
                    associations.append({
                        'snp_id': snp_id,
                        'trait': trait_name,
                        'p_value': assoc.get('pvalue', np.nan),
                        'beta': assoc.get('beta', np.nan),
                        'odds_ratio': assoc.get('orPerCopy', np.nan),
                        'study': assoc.get('study', {}).get('publicationId', 'unknown'),
                        'evidence_level': 'GWAS'
                    })
            
            return pd.DataFrame(associations)
            
        except Exception as e:
            warnings.warn(f"GWAS Catalog query failed for {snp_id}: {e}")
            return pd.DataFrame(columns=['snp_id', 'trait', 'p_value', 'beta', 
                                        'odds_ratio', 'study', 'evidence_level'])
    
    def query_clinvar(self, snp_id: str) -> pd.DataFrame:
        """
        Query ClinVar for clinical significance
        
        Args:
            snp_id: SNP identifier (rs ID)
            
        Returns:
            DataFrame with ClinVar associations
        """
        # Note: ClinVar API requires proper setup
        # This is a placeholder structure
        warnings.warn("ClinVar integration requires additional API setup")
        return pd.DataFrame(columns=['snp_id', 'clinical_significance', 'condition', 
                                   'evidence_level', 'review_status'])
    
    def analyze_methylation_disease_association(self, 
                                               methylation_data: pd.DataFrame,
                                               cpg_coords: pd.DataFrame,
                                               disease_name: Optional[str] = None) -> pd.DataFrame:
        """
        Analyze associations between methylation levels and disease
        
        Args:
            methylation_data: DataFrame with methylation beta values
            cpg_coords: DataFrame with CpG coordinates
            disease_name: Optional disease name for filtering
            
        Returns:
            DataFrame with methylation-disease associations
        """
        # This would typically require case-control data
        # Placeholder for statistical analysis
        results = []
        
        for cpg_id in methylation_data.index:
            if cpg_id in cpg_coords['IlmnID'].values:
                coord = cpg_coords[cpg_coords['IlmnID'] == cpg_id].iloc[0]
                results.append({
                    'cpg_id': cpg_id,
                    'chromosome': coord['CHR'],
                    'position': coord['MAPINFO'],
                    'mean_beta': methylation_data.loc[cpg_id].mean(),
                    'disease': disease_name or 'unknown'
                })
        
        return pd.DataFrame(results)
    
    def integrate_snp_methylation_associations(self,
                                              snp_associations: pd.DataFrame,
                                              methylation_associations: pd.DataFrame,
                                              snp_cpg_pairs: pd.DataFrame) -> pd.DataFrame:
        """
        Integrate SNP and methylation disease associations
        
        Args:
            snp_associations: DataFrame with SNP-disease associations
            methylation_associations: DataFrame with methylation-disease associations
            snp_cpg_pairs: DataFrame linking SNPs to CpG sites
            
        Returns:
            Integrated DataFrame with combined evidence
        """
        # Merge all data sources
        integrated = snp_cpg_pairs.merge(
            snp_associations,
            on='snp_id',
            how='left',
            suffixes=('', '_snp')
        ).merge(
            methylation_associations,
            left_on='cpg_id',
            right_on='cpg_id',
            how='left',
            suffixes=('', '_meth')
        )
        
        # Calculate combined evidence score
        integrated['combined_evidence'] = 0.0
        
        # SNP evidence
        if 'p_value' in integrated.columns:
            snp_evidence = 1 - np.log10(integrated['p_value'].fillna(1).clip(lower=1e-10)) / 10
            integrated['combined_evidence'] += snp_evidence * 0.6
        
        # Methylation evidence (placeholder - would need actual statistical tests)
        if 'mean_beta' in integrated.columns:
            # Simplified: assume differential methylation is evidence
            integrated['combined_evidence'] += 0.4
        
        integrated = integrated.sort_values('combined_evidence', ascending=False)
        
        return integrated


