import logging
import requests
from urllib.parse import quote
import json
import os
import pandas as pd
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from concurrent.futures import ThreadPoolExecutor, as_completed

try:
    from DeepPurpose import DTI as models
    from DeepPurpose import utils
except ImportError as e:
    logging.error(f"Failed to import DTI from DeepPurpose: {e}. Please ensure DeepPurpose is installed correctly.")
    raise

# Suppress RDKit warnings for cleaner logs
RDLogger.DisableLog('rdApp.*')

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger(__name__)

# ===== HELPER FUNCTIONS =====

def clean_symbol(symbol):
    """Clean protein symbol by stripping suffixes."""
    if not isinstance(symbol, str):
        symbol = str(symbol)
    return symbol.split('_')[0].strip().upper()

def analyze_drug_properties(smiles):
    """Analyze key chemical properties from a SMILES string."""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None: return {}
        
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        
        violations = 0
        if mw > 500: violations += 1
        if logp > 5: violations += 1
        if hbd > 5: violations += 1
        if hba > 10: violations += 1
        
        return {
            'molecular_weight': round(mw, 2),
            'logP': round(logp, 2),
            'lipinski_violations': violations
        }
    except Exception:
        return {}

def get_enhanced_drug_name(drug_id, smiles):
    """Fetch a more descriptive drug name from PubChem if available."""
    try:
        pubchem_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{quote(smiles)}/property/IUPACName/JSON"
        response = requests.get(pubchem_url, timeout=5)
        if response.status_code == 200:
            data = response.json()
            name = data['PropertyTable']['Properties'][0].get('IUPACName')
            if name:
                return name
    except Exception:
        pass # Fallback to default name if API fails
    return f"Compound_{drug_id}"

# ===== MAIN PREDICTOR CLASS =====

class LigandTargetPredictor:
    def __init__(self):
        self.model = None
        try:
            path = utils.download_pretrained_model('MPNN_CNN_Davis')
            self.model = models.model_pretrained(path_dir=path)
            logger.info("DeepPurpose model initialized successfully.")
        except Exception as e:
            logger.error(f"Failed to initialize model: {e}")

    def get_protein_sequences_parallel(self, proteins_to_fetch):
        """Fetch protein sequences in parallel to save time."""
        sequences = {}
        with ThreadPoolExecutor(max_workers=10) as executor:
            future_to_protein = {executor.submit(self._fetch_one_sequence, p['mention']): p for p in proteins_to_fetch}
            for future in as_completed(future_to_protein):
                protein_data = future_to_protein[future]
                try:
                    seq = future.result()
                    if seq:
                        sequences[protein_data['mention']] = seq
                except Exception as e:
                    logger.error(f"Error fetching sequence for {protein_data['mention']}: {e}")
        return sequences

    def _fetch_one_sequence(self, protein_name):
        """Worker function to fetch a single protein sequence."""
        cleaned_name = clean_symbol(protein_name)
        url = f"https://rest.uniprot.org/uniprotkb/search?query=gene:{quote(cleaned_name)}%20AND%20reviewed:true&fields=sequence"
        try:
            response = requests.get(url, timeout=10)
            response.raise_for_status()
            data = response.json()
            if data and data.get("results"):
                return data["results"][0]["sequence"]["value"]
        except Exception as e:
            logger.warning(f"Failed to fetch sequence for {protein_name}: {e}")
        return None

    def _fetch_drugs(self, file_path='IC50_bind_valid_subset.tsv', max_drugs=5000):
        """Load and validate drugs from the specified TSV file."""
        try:
            df = pd.read_csv(file_path, sep='\t', low_memory=False)
            df.dropna(subset=['smiles', 'drug_id'], inplace=True)

            def is_valid_smiles(smi):
                return isinstance(smi, str) and Chem.MolFromSmiles(smi) is not None
            
            df = df[df['smiles'].apply(is_valid_smiles)].copy()

            if len(df) > max_drugs:
                df = df.sample(n=max_drugs, random_state=42)
            
            logger.info(f"Loaded and validated {len(df)} drugs from {file_path}.")
            return df
        except Exception as e:
            logger.error(f"Error loading {file_path}: {e}. Using a small default drug list.")
            return pd.DataFrame([
                {'drug_id': 'DB00945', 'smiles': 'CC(=O)OC1=CC=CC=C1C(=O)O'},
                {'drug_id': 'DB00316', 'smiles': 'CC(=O)NC1=CC=C(C=C1)O'}
            ])

    # 
    # def predict_drug_targets_batched(self, validated_proteins, top_k=5):
    #     """Predict drug-target interactions for a BATCH of proteins."""
    #     if not self.model:
    #         return {}
        
    #     drug_df = self._fetch_drugs()
    #     if drug_df.empty:
    #         return {}
        
    #     drug_smiles = drug_df['smiles'].tolist()
    #     drug_ids = drug_df['drug_id'].astype(str).tolist()
        
    #     # Fetch sequences in parallel
    #     protein_sequences_map = self.get_protein_sequences_parallel(validated_proteins)
    #     protein_info_for_pred = [p for p in validated_proteins if p['mention'] in protein_sequences_map]
        
    #     if not protein_info_for_pred:
    #         logger.warning("No valid protein sequences found to predict.")
    #         return {}
        
    #     protein_names = [p['mention'] for p in protein_info_for_pred]
    #     protein_sequences = [protein_sequences_map[name] for name in protein_names]
        
    #     logger.info(f"Running batch prediction for {len(protein_names)} proteins against {len(drug_smiles)} drugs...")
        
    #     # This returns a LIST, not a DataFrame!
    #     results = models.virtual_screening(drug_smiles, protein_sequences, self.model, drug_names=drug_ids)
        
    #     # FIX: Convert list to DataFrame if needed
    #     if isinstance(results, list):
    #         results_df = pd.DataFrame(results)
    #     else:
    #         results_df = results
        
    #     final_results = {}
        
    #     for protein_idx, p_info in enumerate(protein_info_for_pred):
    #         protein_name = p_info['mention']
    #         target_label = f'Target {protein_idx}'  # Note the space, not underscore
            
    #         # Filter results for this protein
    #         protein_results = results_df[results_df['Target Name'] == target_label].sort_values(by='Binding Score', ascending=False)
    #         top_k_df = protein_results.head(top_k)
            
    #         enhanced_predictions = []
    #         for _, row in top_k_df.iterrows():
    #             drug_id = row['Drug Name']
    #             smiles = row['SMILES']
    #             props = analyze_drug_properties(smiles)
    #             enhanced_name = get_enhanced_drug_name(drug_id, smiles)
                
    #             enhanced_predictions.append({
    #                 'drug_id': drug_id,
    #                 'drug_name': enhanced_name,
    #                 'binding_affinity': float(row['Binding Score']),
    #                 'smiles': smiles,
    #                 'protein': protein_name,
    #                 'literature_mentions': p_info['count'],
    #                 **props
    #             })
            
    #         final_results[protein_name] = enhanced_predictions
    #         log_enhanced_drug_info(protein_name, enhanced_predictions)
        
    #     return final_results

    def predict_drug_targets_batched(self, validated_proteins, top_k=5):
        """Predict drug-target interactions for a BATCH of proteins."""
        if not self.model:
            return {}
        
        drug_df = self._fetch_drugs()
        if drug_df.empty:
            return {}
        
        drug_smiles = drug_df['smiles'].tolist()
        drug_ids = drug_df['drug_id'].astype(str).tolist()
        
        # Fetch sequences in parallel
        protein_sequences_map = self.get_protein_sequences_parallel(validated_proteins)
        protein_info_for_pred = [p for p in validated_proteins if p['mention'] in protein_sequences_map]
        
        if not protein_info_for_pred:
            logger.warning("No valid protein sequences found to predict.")
            return {}
        
        protein_names = [p['mention'] for p in protein_info_for_pred]
        protein_sequences = [protein_sequences_map[name] for name in protein_names]
        
        logger.info(f"Running batch prediction for {len(protein_names)} proteins against {len(drug_smiles)} drugs...")
        
        # Call virtual screening (prints to console and writes to ./result/virtual_screening.txt)
        models.virtual_screening(drug_smiles, protein_sequences, self.model, drug_names=drug_ids)
        
        # Read results from the file DeepPurpose creates
        results_file = './result/virtual_screening.txt'
        results_data = []
        
        try:
            with open(results_file, 'r') as f:
                for line in f:
                    # Skip header and separator lines
                    if line.strip() and '|' in line and 'Rank' not in line and '---' not in line and 'checkout' not in line:
                        parts = [p.strip() for p in line.split('|') if p.strip()]
                        if len(parts) >= 4:
                            try:
                                results_data.append({
                                    'rank': int(parts[0]),
                                    'drug_id': parts[1],
                                    'target': parts[2],
                                    'binding_score': float(parts[3])
                                })
                            except (ValueError, IndexError):
                                continue
        except FileNotFoundError:
            logger.error(f"Results file {results_file} not found")
            return {}
        
        # Group by target and map to protein names
        final_results = {}
        
        for protein_idx, p_info in enumerate(protein_info_for_pred):
            protein_name = p_info['mention']
            target_label = f'Target {protein_idx}'
            
            # Filter for this protein's predictions
            protein_results = [r for r in results_data if r['target'] == target_label]
            protein_results.sort(key=lambda x: x['binding_score'], reverse=True)
            top_results = protein_results[:top_k]
            
            enhanced_predictions = []
            for result in top_results:
                drug_id = result['drug_id']
                
                # Find SMILES for this drug
                drug_match = drug_df[drug_df['drug_id'].astype(str) == drug_id]
                if drug_match.empty:
                    continue
                    
                smiles = drug_match['smiles'].values[0]
                
                props = analyze_drug_properties(smiles)
                enhanced_name = get_enhanced_drug_name(drug_id, smiles)
                
                enhanced_predictions.append({
                    'drug_id': drug_id,
                    'drug_name': enhanced_name,
                    'binding_affinity': result['binding_score'],
                    'smiles': smiles,
                    'protein': protein_name,
                    'literature_mentions': p_info['count'],
                    **props
                })
            
            if enhanced_predictions:
                final_results[protein_name] = enhanced_predictions
                log_enhanced_drug_info(protein_name, enhanced_predictions)
        
        return final_results



def log_enhanced_drug_info(protein_name, drug_scores):
    """Log formatted information for the top drug prediction."""
    if not drug_scores: return
    top_drug = drug_scores[0]
    logger.info(f"🏆 TOP PREDICTION for {protein_name}: {top_drug['drug_name']}")
    logger.info(f"  🎯 Binding Affinity: {top_drug['binding_affinity']:.3f} pIC50")
    if 'molecular_weight' in top_drug:
        logger.info(f"  ⚖️  MW: {top_drug['molecular_weight']} | LogP: {top_drug.get('logP', 'N/A')}")

# ===== MAIN INTEGRATION FUNCTION =====

def integrate_ligand_predictions(disease_name):
    """Main function to run the full ligand prediction pipeline."""
    logger.info(f"Starting ligand prediction integration for {disease_name}")
    try:
        validated_file = f"validated/{disease_name.replace(' ', '_')}_validated_targets.json"
        with open(validated_file, "r", encoding="utf-8") as f:
            validated_targets = json.load(f)

        valid_proteins = [t for t in validated_targets if t.get('valid', False)]
        if not valid_proteins:
            logger.warning(f"No valid proteins found for {disease_name}")
            return None

        predictor = LigandTargetPredictor()
        if not predictor.model:
            return None

        predictions = predictor.predict_drug_targets_batched(valid_proteins, top_k=5)
        
        if predictions:
            output_file = f"validated/{disease_name.replace(' ', '_')}_ligand_predictions.json"
            with open(output_file, "w", encoding="utf-8") as f:
                json.dump(predictions, f, indent=2)
            logger.info(f"Ligand predictions saved to {output_file}")
            return predictions
            
        logger.warning("No predictions generated")
        return None
    except Exception as e:
        logger.error(f"Error in ligand prediction integration: {e}")
        import traceback
        traceback.print_exc()
        return None

if __name__ == "__main__":
    # Prompt the user to enter a disease name and clean up any extra spaces
    disease_name = input("Enter disease name: ").strip()

    # Make sure the user entered something before running
    if disease_name:
        integrate_ligand_predictions(disease_name)
    else:
        print("No disease name entered. Exiting.")



