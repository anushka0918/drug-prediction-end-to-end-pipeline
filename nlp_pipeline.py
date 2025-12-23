import json
import logging
import spacy
from config import ABSTRACTS_DIR, ENTITIES_DIR, HGNC_FILE
from utils import clean_entity, validate_disease_name
from retrieval import fetch_pubmed_abstracts  # ✅ FIX: Add missing import

# Configure logging
logger = logging.getLogger(__name__)

# --- Helper Function ---
def load_protein_dictionary():
    """Load HGNC protein dictionary for validation."""
    try:
        with open(HGNC_FILE, "r", encoding="utf-8") as f:
            return set(line.strip().upper() for line in f if line.strip())
    except FileNotFoundError:
        logger.warning(f"HGNC file '{HGNC_FILE}' not found. Proceeding without validation.")
        return set()

# --- Model Loading ---
try:
    NLP_BIONLP = spacy.load("en_ner_bionlp13cg_md")
    logger.info("Loaded 'en_ner_bionlp13cg_md' model.")
except OSError:
    logger.error("Could not load 'en_ner_bionlp13cg_md'. Please install it via pip.")
    NLP_BIONLP = None

try:
    NLP_BC5CDR = spacy.load("en_ner_bc5cdr_md")
    logger.info("Loaded 'en_ner_bc5cdr_md' model.")
except OSError:
    logger.warning("Could not load 'en_ner_bc5cdr_md'. Proceeding with one model only.")
    NLP_BC5CDR = None

def extract_entities_from_abstracts(disease_name_clean):
    """
    Extracts protein/gene entities from abstracts using SciSpacy models efficiently.
    """
    if not NLP_BIONLP:
        logger.error("Cannot proceed without the primary NLP model.")
        return False

    abstracts_file = ABSTRACTS_DIR / f"{disease_name_clean}_abstracts.json"
    try:
        with open(abstracts_file, "r", encoding="utf-8") as f:
            abstracts = json.load(f)
    except (FileNotFoundError, json.JSONDecodeError) as e:
        logger.error(f"Could not read or parse abstracts file {abstracts_file}: {e}")
        return False

    if not abstracts:
        logger.warning(f"Abstracts file for '{disease_name_clean}' is empty. Nothing to process.")
        return True  # Not a failure

    logger.info(f"Processing {len(abstracts)} abstracts using NLP pipeline...")
    
    # ✅ FIX: Load protein dictionary
    protein_dict = load_protein_dictionary()
    
    all_results = []
    total_entities_found = 0

    # Use nlp.pipe for efficient batch processing
    docs_bionlp = NLP_BIONLP.pipe(abstracts, disable=["tok2vec", "tagger", "parser", "attribute_ruler", "lemmatizer"])
    
    # Process docs from both models if available
    if NLP_BC5CDR:
        docs_bc5cdr = NLP_BC5CDR.pipe(abstracts, disable=["tok2vec", "tagger", "parser", "attribute_ruler", "lemmatizer"])
        doc_pairs = zip(docs_bionlp, docs_bc5cdr)
    else:
        doc_pairs = zip(docs_bionlp, [None] * len(abstracts))

    for i, (doc1, doc2) in enumerate(doc_pairs):
        found_entities = set()  # Use a set to automatically handle duplicates
        
        # Process entities from the first model
        for ent in doc1.ents:
            if ent.label_ == "GENE_OR_GENE_PRODUCT":
                cleaned = clean_entity(ent.text, protein_dict)  # ✅ FIX: Pass protein_dict
                if cleaned:
                    found_entities.add(cleaned)

        # Process entities from the second model (if loaded)
        if doc2:
            for ent in doc2.ents:
                if ent.label_ == "CHEMICAL":  # ✅ FIX: BC5CDR only has CHEMICAL label
                    cleaned = clean_entity(ent.text, protein_dict)  # ✅ FIX: Pass protein_dict
                    if cleaned:
                        found_entities.add(cleaned)
        
        if found_entities:
            all_results.append({
                "abstract_index": i,
                "entities": sorted(list(found_entities))  # Convert set to sorted list
            })
            total_entities_found += len(found_entities)

    logger.info(f"NLP processing complete. Found {total_entities_found} total entity mentions.")

    # ✅ FIX: Create directory before saving
    ENTITIES_DIR.mkdir(exist_ok=True)
    output_path = ENTITIES_DIR / f"{disease_name_clean}_entities.json"
    try:
        with open(output_path, "w", encoding="utf-8") as f:
            json.dump(all_results, f, indent=2)
        logger.info(f"Entity results saved to {output_path}")
        return True
    except IOError as e:
        logger.error(f"Failed to write entities to file: {e}")
        return False

if __name__ == "__main__":
    test_disease = "glioblastoma"
    clean_name = validate_disease_name(test_disease)
    if clean_name:
        # First, ensure abstracts exist by running retrieval
        if fetch_pubmed_abstracts(test_disease, clean_name):  # ✅ Now works!
            extract_entities_from_abstracts(clean_name)


 