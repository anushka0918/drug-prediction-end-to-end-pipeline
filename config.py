import os
from pathlib import Path
import logging

# --- Core Paths ---
# Use Path() for robust, cross-platform path management
BASE_DIR = Path(__file__).resolve().parent
ABSTRACTS_DIR = BASE_DIR / "abstracts"
ENTITIES_DIR = BASE_DIR / "entities"
TARGETS_DIR = BASE_DIR / "targets"
VALIDATED_DIR = BASE_DIR / "validated"

# --- Data and Model File Names ---
# Centralizing file names makes them easy to change later
HGNC_FILE = BASE_DIR / "hgnc_proteins.txt"
TRAIN_DATA_FILE = BASE_DIR / "IC50_bind_valid_newsubset.tsv" # Your prediction subset
TEST_DATA_FILE = BASE_DIR / "test_set.tsv" # Your evaluation test set
DTI_MODEL_NAME = 'MPNN_CNN_Davis'

# --- API Settings ---
# Load secrets and settings from environment variables with safe defaults
ENTREZ_EMAIL = os.getenv("ENTREZ_EMAIL", "your email id ")
# FIX: Load API key from environment variable, not hardcoded
DISGENET_API_KEY = os.getenv("DISGENET_API_KEY", "your key ")
PUBMED_MAX_RESULTS = int(os.getenv("PUBMED_MAX_RESULTS", 50))
# IMPROVEMENT: Add a User-Agent for respectful API calls
HTTP_USER_AGENT = "DrugDiscoveryPipeline/1.0 (Student Project; Contact: {})".format(ENTREZ_EMAIL)

# --- Logging Configuration ---
# IMPROVEMENT: Make logging level configurable
LOG_LEVEL = os.getenv("LOG_LEVEL", "INFO").upper()

# --- Directory Creation ---
# Ensure all necessary directories exist when the program starts
for directory in [ABSTRACTS_DIR, ENTITIES_DIR, TARGETS_DIR, VALIDATED_DIR]:
    directory.mkdir(exist_ok=True)

# --- Sanity Checks ---
# Warn the user if they are using default placeholder values
if ENTREZ_EMAIL == "your email id .com":
    logging.warning("Using default NCBI email. Please set the ENTREZ_EMAIL environment variable.")
if DISGENET_API_KEY == "your key ":
    logging.warning("DisGeNET API key is not set. The DISGENET_API_KEY environment variable is recommended.")
