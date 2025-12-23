import json
import logging
from collections import Counter
from config import ENTITIES_DIR, TARGETS_DIR, HGNC_FILE
from utils import clean_entity

# Configure logging
logger = logging.getLogger(__name__)

def load_protein_dictionary(hgnc_file=HGNC_FILE):
    """Load HGNC protein dictionary."""
    try:
        with open(hgnc_file, "r", encoding="utf-8") as f:
            return set(line.strip().upper() for line in f if line.strip())
    except FileNotFoundError:
        logger.error(f"HGNC file '{hgnc_file}' not found.")
        return set()

def extract_target_proteins(disease_name_clean):
    """
    Reads extracted entities, counts them, and saves the ranked list of targets.
    This is the function that main.py expects to call.
    """
    # First, try to read from entities file
    entities_file = ENTITIES_DIR / f"{disease_name_clean}_entities.json"
    
    try:
        with open(entities_file, "r", encoding="utf-8") as f:
            entity_data = json.load(f)
    except (FileNotFoundError, json.JSONDecodeError) as e:
        logger.error(f"Could not read or parse entities file {entities_file}: {e}")
        return None

    if not entity_data:
        logger.warning(f"Entity file for '{disease_name_clean}' is empty.")
        return None

    # Load protein dictionary for validation
    protein_dict = load_protein_dictionary()
    
    # Flatten the list of all entities from all abstracts
    all_entities = []
    for abstract in entity_data:
        raw_entities = abstract.get("entities", [])
        logger.debug(f"Raw entities in abstract: {raw_entities}")
        for ent in raw_entities:
            cleaned = clean_entity(ent, protein_dict)
            if cleaned:
                all_entities.append(cleaned)

    if not all_entities:
        logger.warning(f"No valid protein entities found after flattening for {disease_name_clean}")
        return None

    # Count the occurrences of each unique protein
    entity_counter = Counter(all_entities)
    
    # Get the most common targets (e.g., top 40)
    most_common_targets = entity_counter.most_common(40)
    
    logger.info(f"Found {len(entity_counter)} unique protein targets for {disease_name_clean}. Top 5 are:")
    for name, count in most_common_targets[:5]:
        logger.info(f"  - {name} (Count: {count})")

    # Structure the data for saving
    result = {
        "disease": disease_name_clean,
        "total_unique_targets": len(entity_counter),
        "top_targets": [{"name": name, "count": count} for name, count in most_common_targets]
    }

    # Save the ranked list
    TARGETS_DIR.mkdir(exist_ok=True)
    output_path = TARGETS_DIR / f"{disease_name_clean}_targets.json"
    try:
        with open(output_path, "w", encoding="utf-8") as f:
            json.dump(result, f, indent=2)
        logger.info(f"Ranked target proteins saved to {output_path}")
        return result
    except IOError as e:
        logger.error(f"Error saving targets: {e}")
        return None

if __name__ == "__main__":
    # Test the function
    from utils import validate_disease_name
    test_disease = input("Enter disease name for target extraction: ").strip()
    clean_name = validate_disease_name(test_disease)
    if clean_name:
        result = extract_target_proteins(clean_name)
        if result:
            print(f"Successfully extracted {len(result['top_targets'])} targets")
        else:
            print("Failed to extract targets")


 