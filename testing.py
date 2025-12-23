import pandas as pd
from rdkit import Chem, RDLogger
import logging
import os

# Configure logging
logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger(__name__)

# Suppress RDKit warnings
RDLogger.DisableLog('rdApp.*')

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
        return False

def create_datasets(
    original_file='IC50_bind.tsv',
    train_file='IC50_bind_valid_newsubset.tsv',
    test_file='test_set.tsv',
    train_size=5000,
    test_size=200
):
    """
    Splits the original dataset into a training subset and a held-out test set.
    """
    if not os.path.exists(original_file):
        logger.error(f"Original dataset file not found: {original_file}")
        logger.error("Please make sure 'IC50_bind.tsv' is in the same directory.")
        return

    logger.info(f"Reading original dataset from {original_file}...")
    # Use chunking for memory efficiency if the file is very large
    df = pd.read_csv(original_file, sep='\t', on_bad_lines='skip', low_memory=False)

    logger.info("Cleaning and validating data...")
    # Ensure required columns exist and drop rows with missing essential data
    required_cols = ['smiles', 'target_seq', 'affinity']
    df.dropna(subset=required_cols, inplace=True)

    # Validate SMILES strings
    df = df[df['smiles'].apply(is_valid_smiles)]
    logger.info(f"Found {len(df)} rows with valid SMILES.")

    if len(df) < (train_size + test_size):
        logger.error("Not enough valid data to create datasets of the specified sizes.")
        return

    logger.info(f"Creating a test set with {test_size} samples...")
    # Take a random sample for the test set
    test_df = df.sample(n=test_size, random_state=42)

    logger.info(f"Creating a training/prediction subset with {train_size} samples...")
    # Get the remaining data by dropping the test set indices
    remaining_df = df.drop(test_df.index)
    # Take a sample from the remainder for the training set
    train_df = remaining_df.sample(n=train_size, random_state=42)

    # Save the files
    test_df.to_csv(test_file, sep='\t', index=False)
    logger.info(f"✅ Test set saved successfully to {test_file}")

    train_df.to_csv(train_file, sep='\t', index=False)
    logger.info(f"✅ Training/Prediction subset saved successfully to {train_file}")
    logger.info("You can now use 'IC50_bind_valid_subset.tsv' in your main pipeline.")

if __name__ == "__main__":
    create_datasets()
