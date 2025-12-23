import os
from pathlib import Path

# Paths
BASE_DIR = Path(__file__).resolve().parent
ABSTRACTS_DIR = BASE_DIR / "abstracts"
ENTITIES_DIR = BASE_DIR / "entities"
TARGETS_DIR = BASE_DIR / "targets"
VALIDATED_DIR = BASE_DIR / "validated"
HGNC_FILE = BASE_DIR / "hgnc_proteins.txt"

# API Settings
ENTREZ_EMAIL = os.getenv("ENTREZ_EMAIL", "your_email@example.com")
PUBMED_MAX_RESULTS = int(os.getenv("PUBMED_MAX_RESULTS", 50))  # Reduced for Streamlit Cloud
DISGENET_API_KEY = os.getenv("DISGENET_API_KEY", "498f8ced-b4d3-4160-a804-c5f32d966d26")

# Create directories
for directory in [ABSTRACTS_DIR, ENTITIES_DIR, TARGETS_DIR, VALIDATED_DIR]:
    directory.mkdir(exist_ok=True)

