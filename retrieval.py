import json
import logging
import time
from Bio import Entrez
from config import ABSTRACTS_DIR, ENTREZ_EMAIL, PUBMED_MAX_RESULTS, HTTP_USER_AGENT
from utils import validate_disease_name

# Configure logging
logger = logging.getLogger(__name__)

# Configure Entrez
Entrez.email = ENTREZ_EMAIL
Entrez.tool = "DrugDiscoveryPipeline"

def fetch_pubmed_abstracts(query, disease_name_clean, retries=3, delay=5):
    """
    Fetches and saves abstracts from PubMed for a given query with robust parsing.
    """
    logger.info(f"Fetching up to {PUBMED_MAX_RESULTS} abstracts for query: '{query}'")
    
    pmids = []
    for attempt in range(retries):
        try:
            # Step 1: Search PubMed to get a list of article IDs (PMIDs)
            handle = Entrez.esearch(db="pubmed", term=query, retmax=PUBMED_MAX_RESULTS)
            record = Entrez.read(handle)
            handle.close()
            pmids = record.get("IdList", [])
            if pmids:
                logger.info(f"Found {len(pmids)} article IDs.")
                break # Success, exit retry loop
        except Exception as e:
            logger.warning(f"Entrez search failed on attempt {attempt + 1}/{retries}: {e}")
            if attempt < retries - 1:
                time.sleep(delay * (2 ** attempt)) # Exponential backoff
            else:
                logger.error("Could not retrieve article IDs from PubMed after multiple retries.")
                return False

    if not pmids:
        logger.warning(f"No PubMed articles found for query: '{query}'")
        return True # Not a failure, just no results

    abstracts = []
    for attempt in range(retries):
        try:
            # Step 2: Fetch the actual records for the found IDs
            handle = Entrez.efetch(db="pubmed", id=pmids, rettype="medline", retmode="xml")
            records = Entrez.read(handle)
            handle.close()

            # Step 3: Reliably parse the XML to extract abstracts
            for paper in records.get('PubmedArticle', []):
                article = paper.get('MedlineCitation', {}).get('Article', {})
                abstract_text_list = article.get('Abstract', {}).get('AbstractText', [])
                if abstract_text_list:
                    # Join list items for structured abstracts
                    full_abstract = " ".join(str(item) for item in abstract_text_list)
                    abstracts.append(full_abstract)
            
            logger.info(f"Successfully parsed {len(abstracts)} abstracts.")
            break # Success, exit retry loop
        except Exception as e:
            logger.warning(f"Entrez fetch/parse failed on attempt {attempt + 1}/{retries}: {e}")
            if attempt < retries - 1:
                time.sleep(delay * (2 ** attempt))
            else:
                logger.error("Could not fetch abstracts from PubMed after multiple retries.")
                return False

    # Step 4: Save the abstracts to a file
    output_path = ABSTRACTS_DIR / f"{disease_name_clean}_abstracts.json"
    try:
        with open(output_path, "w", encoding="utf-8") as f:
            json.dump(abstracts, f, indent=2)
        logger.info(f"Abstracts saved successfully to {output_path}")
        return True
    except IOError as e:
        logger.error(f"Failed to write abstracts to file: {e}")
        return False

if __name__ == "__main__":
    test_disease = "pancreatic cancer"
    clean_name = validate_disease_name(test_disease)
    if clean_name:
        fetch_pubmed_abstracts(test_disease, clean_name)


 