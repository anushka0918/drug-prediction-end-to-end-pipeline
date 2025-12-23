import logging
from config import LOG_LEVEL
import retrieval
import nlp_pipeline
import target_extraction
import validation
import ligand_prediction
import enrichment_scoring  # ✅ NEW: Import enrichment module
import database_comparison  # ✅ NEW: Import comparison module
from utils import validate_disease_name

# Configure logging
logging.basicConfig(level=LOG_LEVEL, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger(__name__)

# MeSH Term Mapping for PubMed
DISEASE_MAPPING = {
    "heart attack": "myocardial infarction",
    "covid-19": "sars-cov-2 infection",
}


def run_basic_analysis(disease_name):
    """Runs the complete literature-based analysis pipeline (Phases 1-4)."""
    logger.info(f"📚 Starting BASIC analysis for '{disease_name}'...")
    clean_disease_name = validate_disease_name(disease_name)
    
    if not clean_disease_name:
        return False, "Invalid disease name provided."
    
    query_term = DISEASE_MAPPING.get(disease_name.lower(), disease_name)
    
    try:
        # Phase 1: Retrieve abstracts
        if not retrieval.fetch_pubmed_abstracts(query_term, clean_disease_name):
            return False, "Failed to retrieve abstracts."
        
        # Phase 2: Extract entities
        if not nlp_pipeline.extract_entities_from_abstracts(clean_disease_name):
            return False, "Failed to extract entities."
        
        # Phase 3: Extract targets
        targets = target_extraction.extract_target_proteins(clean_disease_name)
        if not targets:
            return False, "Failed to aggregate targets."
        
        # Phase 4: Validate targets
        target_mentions = [t["name"] for t in targets["top_targets"]]
        if not validation.validate_protein_mentions(target_mentions, clean_disease_name):
            return False, "Failed to validate targets."
            
    except Exception as e:
        logger.error(f"An unexpected error occurred during basic analysis: {e}", exc_info=True)
        return False, f"An unexpected error occurred: {e}"
    
    logger.info("✅ Literature analysis completed successfully!")
    return True, "Literature analysis completed successfully."


def run_enhanced_pipeline(disease_name):
    """Runs the full hybrid pipeline with literature analysis, drug prediction, enrichment, and comparison."""
    logger.info(f"🚀 Starting ENHANCED analysis for '{disease_name}'...")
    
    # Phase 1-4: Run basic analysis first
    success, message = run_basic_analysis(disease_name)
    if not success:
        return False, f"Literature analysis failed: {message}"
    
    clean_disease_name = validate_disease_name(disease_name)
    
    logger.info("--- Phase 5: Predicting Drug-Target Interactions ---")
    try:
        # Phase 5: Ligand predictions
        predictions = ligand_prediction.integrate_ligand_predictions(clean_disease_name)
        if predictions is None:
            return False, "Ligand prediction failed due to a critical error."
    except Exception as e:
        logger.error(f"An unexpected error occurred during ligand prediction: {e}", exc_info=True)
        return False, f"An unexpected error in ligand prediction: {e}"
    
    # ✅ NEW: Phase 6: Enrichment Scoring
    logger.info("--- Phase 6: Calculating Enrichment Scores ---")
    try:
        predictions_file = f"validated/{clean_disease_name}_ligand_predictions.json"
        enriched_file = f"validated/{clean_disease_name}_enriched_predictions.json"
        
        enrichment_results = enrichment_scoring.enrich_predictions_with_scores(
            predictions_file, 
            disease_name,  # Original disease name for queries
            enriched_file
        )
        logger.info(f"✅ Enrichment scores calculated and saved to {enriched_file}")
        
    except Exception as e:
        logger.warning(f"Enrichment scoring failed: {e}")
        logger.info("Continuing without enrichment scores...")
    
    # ✅ NEW: Phase 7: Database Comparison
    logger.info("--- Phase 7: Comparing with Known Targets ---")
    try:
        comparison_file = f"validated/{clean_disease_name}_database_comparison.json"
        
        comparison_results = database_comparison.compare_with_known_targets(
            predictions_file,
            disease_name,  # Original disease name
            comparison_file
        )
        logger.info(f"✅ Database comparison completed and saved to {comparison_file}")
        
    except Exception as e:
        logger.warning(f"Database comparison failed: {e}")
        logger.info("Continuing without database comparison...")
    
    logger.info("✅ Full hybrid analysis completed successfully!")
    return True, "Full hybrid analysis completed with enrichment and comparison."


def run_super_enhanced_pipeline(disease_name):
    """
    Runs enhanced pipeline + generates publication summary table.
    """
    logger.info(f"🔬 Starting SUPER ENHANCED analysis for '{disease_name}'...")
    
    # Run enhanced pipeline first
    success, message = run_enhanced_pipeline(disease_name)
    if not success:
        return False, message
    
    clean_disease_name = validate_disease_name(disease_name)
    
    # ✅ NEW: Phase 8: Generate Publication Summary
    logger.info("--- Phase 8: Generating Publication Summary ---")
    try:
        import json
        import pandas as pd
        
        enriched_file = f"validated/{clean_disease_name}_enriched_predictions.json"
        comparison_file = f"validated/{clean_disease_name}_database_comparison.json"
        
        # Load data
        with open(enriched_file, 'r') as f:
            enriched = json.load(f)
        
        with open(comparison_file, 'r') as f:
            comparison = json.load(f)
        
        # Create summary table
        rows = []
        for protein, data in enriched.items():
            enrich = data['enrichment']
            top_drug = data['predictions'][0] if data['predictions'] else {}
            
            # Check if validated in databases
            validated = 'Yes' if protein in comparison['overlap_targets'] else 'Novel'
            
            rows.append({
                'Protein': protein,
                'Top Drug': top_drug.get('drug_name', 'N/A')[:30],
                'Binding Affinity': f"{top_drug.get('binding_affinity', 0):.2f}",
                'PubMed Count': enrich['pubmed_count'],
                'Clinical Trials': enrich['clinical_trials']['total_trials'],
                'Enrichment Score': f"{enrich['enrichment_score']:.1f}",
                'Validation Level': enrich['validation_level'],
                'Database Status': validated
            })
        
        df = pd.DataFrame(rows)
        df = df.sort_values('Enrichment Score', ascending=False)
        
        # Save summary table
        output_file = f"validated/{clean_disease_name}_paper_summary.csv"
        df.to_csv(output_file, index=False)
        
        logger.info(f"✅ Publication summary table saved to {output_file}")
        
        # Print summary
        print("\n" + "="*100)
        print(" 📊 PUBLICATION SUMMARY TABLE")
        print("="*100)
        print(df.to_string(index=False))
        print("="*100)
        
    except Exception as e:
        logger.warning(f"Publication summary generation failed: {e}")
        logger.info("Results saved in individual files...")
    
    logger.info("🎉 SUPER ENHANCED analysis completed successfully!")
    return True, "Super enhanced analysis completed with publication summary."


if __name__ == "__main__":
    print("\n" + "="*60)
    print(" 🔬 DRUG DISCOVERY PIPELINE")
    print("="*60)
    print("\nAnalysis Options:")
    print("  1: Basic Analysis (Literature Mining + Validation)")
    print("  2: Enhanced Analysis (Basic + Drug Prediction)")
    print("  3: Super Enhanced (Enhanced + Enrichment + Comparison + Summary)")
    print("="*60)
    
    choice = input("\n👉 Choose analysis (1/2/3): ").strip()
    disease = input("👉 Enter disease name: ").strip()
    
    if not disease:
        print("❌ No disease name entered. Exiting.")
    else:
        success, message = False, "Invalid choice."
        
        if choice == '1':
            success, message = run_basic_analysis(disease)
        elif choice == '2':
            success, message = run_enhanced_pipeline(disease)
        elif choice == '3':
            success, message = run_super_enhanced_pipeline(disease)
        
        print("\n" + "="*60)
        if success:
            print(f"✅ SUCCESS: {message}")
        else:
            print(f"❌ FAILED: {message}")
        print("="*60 + "\n")



 