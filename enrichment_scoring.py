"""
Literature Enrichment Scoring Module
Quantifies biological relevance of protein targets
"""

import requests
import json
import time
import logging
from collections import defaultdict

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def query_pubmed_count(protein_name, disease_name):
    """
    Count PubMed articles mentioning both protein and disease.
    
    Args:
        protein_name: Name of protein (e.g., "CD19")
        disease_name: Name of disease (e.g., "multiple sclerosis")
    
    Returns:
        int: Number of PubMed articles
    """
    base_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    
    # Query: (protein AND disease)
    query = f'({protein_name}[Title/Abstract]) AND ({disease_name}[Title/Abstract])'
    
    params = {
        'db': 'pubmed',
        'term': query,
        'retmode': 'json',
        'retmax': 0  # We only want count
    }
    
    try:
        response = requests.get(base_url, params=params, timeout=10)
        response.raise_for_status()
        data = response.json()
        
        count = int(data['esearchresult']['count'])
        logger.info(f"  {protein_name} + {disease_name}: {count} articles")
        return count
        
    except Exception as e:
        logger.warning(f"  Failed to query PubMed for {protein_name}: {e}")
        return 0
    
    finally:
        time.sleep(0.4)  # NCBI rate limit: 3 requests/second


def check_clinical_trials(protein_name, disease_name):
    """
    Check ClinicalTrials.gov for trials involving protein and disease.
    
    Returns:
        dict: {
            'total_trials': int,
            'active_trials': int,
            'completed_trials': int
        }
    """
    base_url = "https://clinicaltrials.gov/api/v2/studies"
    
    # Query: protein AND disease
    query = f"{protein_name} AND {disease_name}"
    
    params = {
        'query.term': query,
        'format': 'json',
        'countTotal': 'true',
        'pageSize': 100
    }
    
    try:
        response = requests.get(base_url, params=params, timeout=10)
        response.raise_for_status()
        data = response.json()
        
        total = data.get('totalCount', 0)
        
        # Count by status
        studies = data.get('studies', [])
        active = sum(1 for s in studies if 'ACTIVE' in str(s.get('protocolSection', {}).get('statusModule', {}).get('overallStatus', '')).upper())
        completed = sum(1 for s in studies if 'COMPLETED' in str(s.get('protocolSection', {}).get('statusModule', {}).get('overallStatus', '')).upper())
        
        logger.info(f"  {protein_name} trials: {total} total ({active} active, {completed} completed)")
        
        return {
            'total_trials': total,
            'active_trials': active,
            'completed_trials': completed
        }
        
    except Exception as e:
        logger.warning(f"  Failed to query ClinicalTrials.gov for {protein_name}: {e}")
        return {'total_trials': 0, 'active_trials': 0, 'completed_trials': 0}
    
    finally:
        time.sleep(0.5)


def calculate_enrichment_score(protein_name, disease_name, literature_mentions=None, clinical_trials=None):
    """
    Calculate enrichment score combining literature and clinical evidence.
    
    Score components:
    - Literature mentions (normalized): 60%
    - Clinical trials: 40%
      - Active trials: 10 points each
      - Completed trials: 5 points each
      - Other trials: 2 points each
    
    Returns:
        dict: {
            'protein': str,
            'disease': str,
            'pubmed_count': int,
            'clinical_trials': dict,
            'enrichment_score': float,
            'validation_level': str ('High', 'Medium', 'Low', 'None')
        }
    """
    
    # Query PubMed if not provided
    if literature_mentions is None:
        literature_mentions = query_pubmed_count(protein_name, disease_name)
    
    # Query ClinicalTrials.gov if not provided
    if clinical_trials is None:
        clinical_trials = check_clinical_trials(protein_name, disease_name)
    
    # Calculate literature score (normalized to 0-60 scale)
    # log10 normalization: 1 article = 0, 10 = 20, 100 = 40, 1000+ = 60
    import math
    if literature_mentions > 0:
        literature_score = min(60, 20 * math.log10(literature_mentions + 1))
    else:
        literature_score = 0
    
    # Calculate clinical trial score (0-40 scale)
    trial_score = (
        clinical_trials['active_trials'] * 10 +
        clinical_trials['completed_trials'] * 5 +
        (clinical_trials['total_trials'] - clinical_trials['active_trials'] - clinical_trials['completed_trials']) * 2
    )
    trial_score = min(40, trial_score)  # Cap at 40
    
    # Total enrichment score (0-100)
    enrichment_score = literature_score + trial_score
    
    # Assign validation level
    if enrichment_score >= 60:
        validation_level = 'High'
    elif enrichment_score >= 30:
        validation_level = 'Medium'
    elif enrichment_score >= 10:
        validation_level = 'Low'
    else:
        validation_level = 'None'
    
    return {
        'protein': protein_name,
        'disease': disease_name,
        'pubmed_count': literature_mentions,
        'clinical_trials': clinical_trials,
        'literature_score': round(literature_score, 2),
        'trial_score': round(trial_score, 2),
        'enrichment_score': round(enrichment_score, 2),
        'validation_level': validation_level
    }


def enrich_predictions_with_scores(predictions_file, disease_name, output_file):
    """
    Add enrichment scores to ligand predictions JSON.
    
    Args:
        predictions_file: Path to ligand_predictions.json
        disease_name: Disease name (e.g., "multiple sclerosis")
        output_file: Path to save enriched predictions
    """
    logger.info(f"🔍 Calculating enrichment scores for {disease_name}")
    
    # Load predictions
    with open(predictions_file, 'r') as f:
        predictions = json.load(f)
    
    enriched_results = {}
    
    for protein_name, drug_predictions in predictions.items():
        logger.info(f"\n📊 Processing {protein_name}...")
        
        # Calculate enrichment score
        enrichment = calculate_enrichment_score(protein_name, disease_name)
        
        # Add to results
        enriched_results[protein_name] = {
            'enrichment': enrichment,
            'predictions': drug_predictions
        }
    
    # Save enriched results
    with open(output_file, 'w') as f:
        json.dump(enriched_results, f, indent=2)
    
    logger.info(f"\n✅ Enrichment scores saved to {output_file}")
    
    # Print summary
    print("\n" + "="*70)
    print(" 📊 ENRICHMENT SCORE SUMMARY")
    print("="*70)
    
    for protein, data in enriched_results.items():
        enrich = data['enrichment']
        print(f"\n🎯 {protein}")
        print(f"   Enrichment Score: {enrich['enrichment_score']:.2f}/100")
        print(f"   Validation Level: {enrich['validation_level']}")
        print(f"   PubMed Articles: {enrich['pubmed_count']}")
        print(f"   Clinical Trials: {enrich['clinical_trials']['total_trials']} " +
              f"({enrich['clinical_trials']['active_trials']} active)")
    
    print("\n" + "="*70)
    
    return enriched_results


if __name__ == "__main__":
    # Example usage
    disease = "multiple sclerosis"
    predictions_file = "validated/multiple_sclerosis_ligand_predictions.json"
    output_file = "validated/multiple_sclerosis_enriched_predictions.json"
    
    enrich_predictions_with_scores(predictions_file, disease, output_file)
