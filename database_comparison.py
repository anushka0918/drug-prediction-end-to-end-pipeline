"""
Database Comparison Module
Compare predictions with DrugBank and Therapeutic Target Database
"""

import requests
import json
import pandas as pd
import logging
from collections import defaultdict

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def query_drugbank_targets(disease_name):
    """
    Query DrugBank for known drug-disease associations.
    Uses OpenTargets API as proxy (DrugBank requires license).
    
    Returns:
        dict: {protein_name: [list of approved drugs]}
    """
    logger.info(f"🔍 Querying OpenTargets for {disease_name} therapeutics...")
    
    # OpenTargets GraphQL API
    url = "https://api.platform.opentargets.org/api/v4/graphql"
    
    # Query for disease associations
    query = """
    query DiseaseTargets($diseaseId: String!) {
      disease(efoId: $diseaseId) {
        id
        name
        associatedTargets(page: {index: 0, size: 50}) {
          rows {
            target {
              id
              approvedSymbol
              approvedName
            }
            score
          }
        }
      }
    }
    """
    
    # Map disease name to EFO ID (you'd need to search first)
    # For MS: EFO_0003885
    disease_mapping = {
        "multiple sclerosis": "EFO_0003885",
        "alzheimer disease": "EFO_0000249",
        "parkinson disease": "EFO_0002508"
    }
    
    disease_id = disease_mapping.get(disease_name.lower())
    if not disease_id:
        logger.warning(f"Disease {disease_name} not in mapping")
        return {}
    
    variables = {"diseaseId": disease_id}
    
    try:
        response = requests.post(url, json={'query': query, 'variables': variables}, timeout=30)
        response.raise_for_status()
        data = response.json()
        
        targets = {}
        rows = data['data']['disease']['associatedTargets']['rows']
        
        for row in rows:
            target_symbol = row['target']['approvedSymbol']
            score = row['score']
            targets[target_symbol] = {
                'name': row['target']['approvedName'],
                'association_score': score
            }
        
        logger.info(f"✅ Found {len(targets)} known targets for {disease_name}")
        return targets
        
    except Exception as e:
        logger.error(f"Failed to query OpenTargets: {e}")
        return {}


def compare_with_known_targets(your_predictions_file, disease_name, output_file):
    """
    Compare your predictions with known therapeutic targets.
    
    Args:
        your_predictions_file: Path to your ligand_predictions.json
        disease_name: Disease name
        output_file: Path to save comparison results
    """
    logger.info(f"\n📊 Comparing predictions with known targets for {disease_name}")
    
    # Load your predictions
    with open(your_predictions_file, 'r') as f:
        your_predictions = json.load(f)
    
    your_targets = set(your_predictions.keys())
    logger.info(f"Your predictions: {len(your_targets)} targets")
    
    # Get known targets from databases
    known_targets_data = query_drugbank_targets(disease_name)
    known_targets = set(known_targets_data.keys())
    logger.info(f"Known targets: {len(known_targets)} targets")
    
    # Calculate overlap
    overlap = your_targets.intersection(known_targets)
    novel = your_targets - known_targets
    missed = known_targets - your_targets
    
    # Prepare comparison results
    comparison = {
        'disease': disease_name,
        'your_targets_count': len(your_targets),
        'known_targets_count': len(known_targets),
        'overlap_count': len(overlap),
        'novel_count': len(novel),
        'overlap_percentage': round(len(overlap) / len(your_targets) * 100, 2) if your_targets else 0,
        'overlap_targets': list(overlap),
        'novel_targets': list(novel),
        'missed_known_targets': list(missed),
        'detailed_comparison': {}
    }
    
    # Add details for overlapping targets
    for target in overlap:
        comparison['detailed_comparison'][target] = {
            'status': 'Known target (validated)',
            'association_score': known_targets_data[target]['association_score'],
            'your_top_drug': your_predictions[target][0] if your_predictions[target] else None
        }
    
    # Add details for novel targets
    for target in novel:
        comparison['detailed_comparison'][target] = {
            'status': 'Novel prediction',
            'association_score': 0.0,
            'your_top_drug': your_predictions[target][0] if your_predictions[target] else None
        }
    
    # Save results
    with open(output_file, 'w') as f:
        json.dump(comparison, f, indent=2)
    
    # Print summary
    print("\n" + "="*70)
    print(" 🔍 DATABASE COMPARISON SUMMARY")
    print("="*70)
    print(f"\nDisease: {disease_name}")
    print(f"\n📊 Statistics:")
    print(f"   Your Predictions: {len(your_targets)} targets")
    print(f"   Known Targets: {len(known_targets)} targets")
    print(f"   Overlap: {len(overlap)} targets ({comparison['overlap_percentage']}%)")
    print(f"   Novel Predictions: {len(novel)} targets")
    
    if overlap:
        print(f"\n✅ Validated Predictions (found in databases):")
        for target in sorted(overlap):
            score = known_targets_data[target]['association_score']
            print(f"   • {target} (association score: {score:.3f})")
    
    if novel:
        print(f"\n🆕 Novel Predictions (not in databases):")
        for target in sorted(list(novel)[:10]):  # Show top 10
            print(f"   • {target}")
        if len(novel) > 10:
            print(f"   ... and {len(novel) - 10} more")
    
    print("\n" + "="*70)
    logger.info(f"✅ Comparison saved to {output_file}")
    
    return comparison


if __name__ == "__main__":
    # Example usage
    disease = "multiple sclerosis"
    predictions_file = "validated/multiple_sclerosis_ligand_predictions.json"
    output_file = "validated/multiple_sclerosis_database_comparison.json"
    
    compare_with_known_targets(predictions_file, disease, output_file)
