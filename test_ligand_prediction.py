import logging
from ligand_prediction import LigandTargetPredictor

# Configure detailed logging
logging.basicConfig(level=logging.DEBUG, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger()

def test_predictor():
    logger.info("Starting ligand prediction test...")

    # Initialize ligand predictor
    predictor = LigandTargetPredictor()
    if not predictor.model:
        logger.error("Model initialization failed. Exiting test.")
        return

    # Dummy validated proteins - use known protein symbols from your pipeline
    validated_proteins = [
        {"mention": "TP53", "count": 5, "valid": True},
        {"mention": "ESR1", "count": 3, "valid": True},
        {"mention": "EGFR", "count": 4, "valid": True},
    ]

    for protein_data in validated_proteins:
        protein_name = protein_data["mention"]
        # Log retrieved protein sequence
        seq = predictor.get_protein_sequence(protein_name)
        logger.debug(f"Protein '{protein_name}' sequence length: {len(seq)}")
        logger.debug(f"Sequence snippet: {seq[:60]}...")

    # Run predictions for these dummy proteins
    predictions = predictor.predict_drug_targets(validated_proteins, top_k=3)

    # Log results
    for protein, preds in predictions.items():
        logger.info(f"Predictions for protein: {protein}")
        for pred in preds:
            logger.info(f"  Drug: {pred['drug_name']}, Binding Affinity: {pred['binding_affinity']:.5f}, SMILES: {pred['smiles']}")

if __name__ == "__main__":
    test_predictor()