import requests
import json
import logging
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor, as_completed
from config import HTTP_USER_AGENT, DISGENET_API_KEY, VALIDATED_DIR
from utils import validate_disease_name

# Configure logging
logger = logging.getLogger(__name__)

# --- API Helper Functions with Robust Error Handling ---

def _fetch_hgnc_data(symbol):
    """Fetches official gene data from HGNC."""
    url = f"https://rest.genenames.org/fetch/symbol/{quote(symbol)}"
    headers = {"Accept": "application/json", "User-Agent": HTTP_USER_AGENT}
    
    try:
        response = requests.get(url, headers=headers, timeout=10)
        response.raise_for_status()
        data = response.json()
        
        if data["response"]["numFound"] > 0:
            doc = data["response"]["docs"][0]
            return {
                "HGNC_ID": doc.get("hgnc_id"),
                "UniProt_ID": doc.get("uniprot_ids", [None])[0]
            }
    except (requests.exceptions.RequestException, json.JSONDecodeError) as e:
        logger.debug(f"HGNC API call failed for {symbol}: {e}")
    return None

def _fetch_uniprot_id(symbol):
    """Fetches a UniProt ID as a fallback if HGNC fails."""
    url = f"https://rest.uniprot.org/uniprotkb/search?query=gene:{quote(symbol)}%20AND%20reviewed:true&fields=id"
    headers = {"Accept": "application/json", "User-Agent": HTTP_USER_AGENT}
    
    try:
        response = requests.get(url, headers=headers, timeout=10)
        response.raise_for_status()
        data = response.json()
        
        if data.get("results"):
            return data["results"][0]["primaryAccession"]
    except (requests.exceptions.RequestException, json.JSONDecodeError) as e:
        logger.debug(f"Fallback UniProt search failed for {symbol}: {e}")
    return None

def _fetch_disgenet_score(symbol, disease):
    """Fetches the gene-disease association score from DisGeNET."""
    # ✅ FIX: Use DISGENET_API_KEY from config, not hardcoded
    url = "https://www.disgenet.org/api/gda/gene"
    params = {"gene": symbol, "disease": disease, "source": "ALL"}
    headers = {"Authorization": f"Bearer {DISGENET_API_KEY}", "User-Agent": HTTP_USER_AGENT}
    
    try:
        response = requests.get(url, params=params, headers=headers, timeout=15)
        response.raise_for_status()
        data = response.json()
        
        if data and isinstance(data, list):
            # Prefer curated sources for the highest quality score
            for record in data:
                if record.get('source') == 'CURATED':
                    return record.get('score', 0.0)
            return data[0].get('score', 0.0)
    except (requests.exceptions.RequestException, json.JSONDecodeError) as e:
        logger.warning(f"DisGeNET API call failed for {symbol}/{disease}. Score defaulted to 0.0. Reason: {e}")
    return 0.0

# --- Main Worker and Orchestrator Functions ---

def _validate_one_protein(mention, disease_name):
    """
    Runs the full validation process for a single protein.
    This function is designed to be run in a separate thread.
    """
    symbol = mention
    logger.info(f"Validating '{symbol}'...")
    
    hgnc_data = _fetch_hgnc_data(symbol)
    uniprot_id = hgnc_data.get("UniProt_ID") if hgnc_data else None
    
    if not uniprot_id:
        uniprot_id = _fetch_uniprot_id(symbol)
    
    disgenet_score = _fetch_disgenet_score(symbol, disease_name)
    
    return {
        "mention": symbol,
        "valid": bool(uniprot_id),
        "HGNC_ID": hgnc_data.get("HGNC_ID") if hgnc_data else "N/A",
        "UniProt_ID": uniprot_id or "N/A",
        "DisGeNET_score": disgenet_score,
        "count": 1  # ✅ FIX: Add missing count field
    }

def validate_protein_mentions(mentions, disease_name):
    """
    Validates a list of protein mentions in parallel for high performance.
    """
    logger.info(f"Starting parallel validation for {len(mentions)} proteins...")
    validated_results = []
    
    # Use ThreadPoolExecutor to run validations concurrently
    with ThreadPoolExecutor(max_workers=10) as executor:
        future_to_mention = {
            executor.submit(_validate_one_protein, mention, disease_name): mention
            for mention in mentions
        }
        
        for future in as_completed(future_to_mention):
            try:
                result = future.result()
                if result:
                    validated_results.append(result)
                    if result['valid']:
                        logger.info(f"✅ {result['mention']} | UniProt: {result['UniProt_ID']} | Score: {result['DisGeNET_score']}")
                    else:
                        logger.warning(f"❌ {result['mention']} could not be validated (No UniProt ID).")
            except Exception as e:
                mention_name = future_to_mention[future]
                logger.error(f"An error occurred while processing '{mention_name}': {e}")
    
    # ✅ FIX: Save results to validated directory
    if validated_results:
        VALIDATED_DIR.mkdir(exist_ok=True)
        clean_disease = validate_disease_name(disease_name)
        output_file = VALIDATED_DIR / f"{clean_disease}_validated_targets.json"
        
        try:
            with open(output_file, "w", encoding="utf-8") as f:
                json.dump(validated_results, f, indent=2)
            logger.info(f"✅ Validated targets saved to {output_file}")
        except IOError as e:
            logger.error(f"Failed to save validated targets: {e}")
    
    return validated_results

if __name__ == "__main__":
    test_mentions = ["ESR1", "PGR", "EGFR", "TP53", "FAKEPROTEIN123"]
    test_disease = "endometriosis"
    results = validate_protein_mentions(test_mentions, test_disease)
    
    print("\n--- Final Validation Results ---")
    results.sort(key=lambda x: x['valid'], reverse=True)
    for r in results:
        print(r)

 