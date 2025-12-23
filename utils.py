import re
import logging

logger = logging.getLogger(__name__)

def validate_disease_name(disease_name):
    """
    Sanitizes a disease name to create a valid, consistent filename.
    """
    if not isinstance(disease_name, str) or not disease_name.strip():
        logger.error("Invalid input: disease_name must be a non-empty string.")
        return None
    
    name = disease_name.lower().strip()
    name = re.sub(r'[\s-]+', '_', name)
    name = re.sub(r'[^a-z0-9_]', '', name)
    return name

def clean_entity(entity_text, protein_dict=None):
    """
    Cleans a potential protein entity text.
    """
    if not isinstance(entity_text, str) or not entity_text.strip():
        return None

    text = re.sub(r'\s*\[.*?\]|\s*\(.*?\)', '', entity_text).strip()
    text = re.sub(r'[.,;:]$', '', text).strip()
    cleaned_text = text.upper()

    if protein_dict and cleaned_text not in protein_dict:
        return None

    if cleaned_text.isdigit() or len(cleaned_text) < 2 or len(cleaned_text) > 15:
        return None

    return cleaned_text

if __name__ == "__main__":
    # This block is for testing the functions in this file directly.
    # It has been simplified to be compatible with older Python versions.
    print("--- Testing utility functions ---")
    test_disease = "Alzheimer's Disease"
    print(f"Input: '{test_disease}' -> Sanitized: '{validate_disease_name(test_disease)}'")
    
    test_entity = "tp53 [1]"
    print(f"Input: '{test_entity}' -> Cleaned: '{clean_entity(test_entity)}'")

# def validate_disease_name(disease_name):
#     """Validate disease name input."""
#     if not disease_name or not isinstance(disease_name, str):
#         return None
#     disease_name = disease_name.strip()
#     if not re.match(r'^[a-zA-Z0-9\s-]+$', disease_name):
#         return None
#     return disease_name.lower().replace(" ", "_")

# def clean_entity(entity, protein_dict, synonyms=None):
#     """Clean and normalize entity names."""
#     if not entity or not isinstance(entity, str):
#         return ""
#     entity = entity.strip().upper()
#     if entity.startswith("DOI") or "GFP" in entity or "TAGGED" in entity:
#         return ""
#     synonyms = synonyms or {
#         "P53": "TP53",
#         "ER": "ESR1",
#         "PR": "PGR",
#         "HER2": "ERBB2",
#         "PROGESTERONE RECEPTOR": "PGR",
#         "ESTROGEN RECEPTOR": "ESR1"
#     }
#     cleaned = synonyms.get(entity, entity)
#     return cleaned if cleaned in protein_dict else entity