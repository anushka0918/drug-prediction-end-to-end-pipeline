import pandas as pd
from rdkit import Chem
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger(__name__)

def is_valid_smiles(smi):
    """Check if a SMILES string is valid using RDKit."""
    if not isinstance(smi, str) or not smi:
        return False
    mol = Chem.MolFromSmiles(smi, sanitize=False)
    if mol is None:
        return False
    try:
        Chem.SanitizeMol(mol)
        return True
    except Exception:
        logger.warning(f"Invalid SMILES detected: {smi}")
        return False

# Load the dataset in chunks to handle large file size
file_path = 'IC50_bind.tsv'
chunk_size = 100000
valid_rows = []

logger.info(f"Starting to process {file_path} for valid SMILES subset")
try:
    for chunk in pd.read_csv(file_path, sep='\t', chunksize=chunk_size, low_memory=False):
        if not {'drug_id', 'target_id', 'smiles', 'target_seq', 'origin_affinity', 'affinity'}.issubset(chunk.columns):
            logger.error("Invalid column structure in chunk")
            break
        
        # Filter valid SMILES
        chunk['valid_smiles'] = chunk['smiles'].apply(is_valid_smiles)
        valid_chunk = chunk[chunk['valid_smiles']].drop(columns=['valid_smiles'])
        
        valid_rows.append(valid_chunk)
        logger.info(f"Processed chunk with {len(valid_chunk)} valid rows, total valid so far: {sum(len(df) for df in valid_rows)}")
        
        # Stop if we have 5,000 valid rows
        if sum(len(df) for df in valid_rows) >= 5000:
            break

    # Concatenate all valid rows
    if valid_rows:
        combined = pd.concat(valid_rows, ignore_index=True)
        # Trim to exactly 5,000 rows if more, or use all if less
        if len(combined) > 5000:
            combined = combined.sample(n=5000, random_state=42)
        elif len(combined) == 0:
            logger.error("No valid SMILES found in the dataset")
            exit(1)
        
        # Save the subset
        output_path = 'IC50_bind_valid_subset.tsv'
        combined.to_csv(output_path, sep='\t', index=False)
        logger.info(f"Saved {len(combined)} valid rows to {output_path}")
    else:
        logger.error("No valid data processed")
        exit(1)

except Exception as e:
    logger.error(f"Error processing dataset: {e}")
    exit(1)