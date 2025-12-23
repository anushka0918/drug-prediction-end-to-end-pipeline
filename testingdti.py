import pandas as pd
import numpy as np
import logging
import os
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
import matplotlib.pyplot as plt

try:
    from DeepPurpose import DTI as models
    from DeepPurpose import utils
except ImportError:
    logging.error("DeepPurpose is not installed. Please install it.")
    exit()

# Configure logging
logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger(__name__)

def evaluate_model(test_file='test_set.tsv', output_dir='evaluation_results'):
    """
    Comprehensive evaluation of the pre-trained DeepPurpose model.
    """
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    if not os.path.exists(test_file):
        logger.error(f"Test set file not found: {test_file}")
        logger.error("Please run 'testing.py' first to generate the test set.")
        return
    
    logger.info("Loading pre-trained DeepPurpose model (MPNN_CNN_Davis)...")
    try:
        path = utils.download_pretrained_model('MPNN_CNN_Davis')
        model = models.model_pretrained(path_dir=path)
        logger.info("✅ Model loaded successfully.")
    except Exception as e:
        logger.error(f"Failed to load model: {e}")
        return
    
    logger.info(f"Loading test data from {test_file}...")
    test_df = pd.read_csv(test_file, sep='\t')
    
    # Prepare data
    drug_smiles = test_df['smiles'].tolist()
    protein_sequences = test_df['target_seq'].tolist()
    real_affinities = test_df['affinity'].values
    
    logger.info(f"Making predictions on {len(test_df)} test samples...")
    # predicted_affinities = model.predict(drug=drug_smiles, target=protein_sequences)
    # predicted_affinities = model.predict(drug_smiles, protein_sequences)
    # Create X_pred (combined input)
    X_pred = utils.data_process(
        X_drug=drug_smiles,
        X_target=protein_sequences,
        y=real_affinities,  # Just for formatting, not used in prediction
        drug_encoding='MPNN',
        target_encoding='CNN',
        split_method='no_split'
    )

    # Make predictions
    predicted_affinities = model.predict(X_pred)

    
    # Convert to numpy arrays
    real_affinities = np.array(real_affinities)
    predicted_affinities = np.array(predicted_affinities)
    
    # Calculate comprehensive metrics
    pearson_corr, pearson_pval = pearsonr(real_affinities, predicted_affinities)
    spearman_corr, spearman_pval = spearmanr(real_affinities, predicted_affinities)
    rmse = mean_squared_error(real_affinities, predicted_affinities, squared=False)
    mse = mean_squared_error(real_affinities, predicted_affinities)
    mae = mean_absolute_error(real_affinities, predicted_affinities)
    r2 = r2_score(real_affinities, predicted_affinities)
    
    # Calculate additional metrics
    residuals = real_affinities - predicted_affinities
    mean_residual = np.mean(residuals)
    std_residual = np.std(residuals)
    
    # Print comprehensive report
    print("\n" + "="*60)
    print(" 🎯 DTI Model Performance Evaluation Report")
    print("="*60)
    print(f"\n📊 Dataset: {test_file}")
    print(f"📈 Test Samples: {len(test_df)} drug-target pairs")
    print(f"🧪 Model: MPNN_CNN_Davis (pre-trained)")
    print("\n" + "-"*60)
    
    print("\n🔹 CORRELATION METRICS (Ranking Quality)")
    print(f"   Pearson Correlation (r):  {pearson_corr:.4f} (p-value: {pearson_pval:.2e})")
    print(f"   Spearman Correlation (ρ): {spearman_corr:.4f} (p-value: {spearman_pval:.2e})")
    print(f"   R² Score:                 {r2:.4f}")
    print("\n   📝 Interpretation:")
    print(f"      • Pearson r > 0.6: Good linear correlation")
    print(f"      • Spearman ρ > 0.6: Good ranking ability")
    
    print("\n🔹 ERROR METRICS (Prediction Accuracy)")
    print(f"   RMSE (Root Mean Squared Error): {rmse:.4f} pIC50")
    print(f"   MSE (Mean Squared Error):       {mse:.4f}")
    print(f"   MAE (Mean Absolute Error):      {mae:.4f} pIC50")
    print("\n   📝 Interpretation:")
    print(f"      • RMSE < 1.0: Strong prediction accuracy")
    print(f"      • MAE represents typical prediction error")
    
    print("\n🔹 RESIDUAL ANALYSIS")
    print(f"   Mean Residual:     {mean_residual:.4f}")
    print(f"   Std Residual:      {std_residual:.4f}")
    print(f"   Min Residual:      {np.min(residuals):.4f}")
    print(f"   Max Residual:      {np.max(residuals):.4f}")
    
    print("\n" + "="*60)
    
    # Save detailed results
    results_df = pd.DataFrame({
        'Real_Affinity': real_affinities,
        'Predicted_Affinity': predicted_affinities,
        'Residual': residuals,
        'SMILES': drug_smiles[:len(real_affinities)]
    })
    results_csv = os.path.join(output_dir, 'prediction_results.csv')
    results_df.to_csv(results_csv, index=False)
    logger.info(f"✅ Detailed results saved to {results_csv}")
    
    # Create visualization
    plt.figure(figsize=(12, 5))
    
    # Scatter plot: Real vs Predicted
    plt.subplot(1, 2, 1)
    plt.scatter(real_affinities, predicted_affinities, alpha=0.6, edgecolors='k', s=50)
    plt.plot([real_affinities.min(), real_affinities.max()], 
             [real_affinities.min(), real_affinities.max()], 
             'r--', lw=2, label='Perfect Prediction')
    plt.xlabel('Real Affinity (pIC50)', fontsize=12)
    plt.ylabel('Predicted Affinity (pIC50)', fontsize=12)
    plt.title(f'Model Predictions (r={pearson_corr:.3f}, RMSE={rmse:.3f})', fontsize=13)
    plt.legend()
    plt.grid(alpha=0.3)
    
    # Residual plot
    plt.subplot(1, 2, 2)
    plt.scatter(predicted_affinities, residuals, alpha=0.6, edgecolors='k', s=50)
    plt.axhline(y=0, color='r', linestyle='--', lw=2)
    plt.xlabel('Predicted Affinity (pIC50)', fontsize=12)
    plt.ylabel('Residuals (Real - Predicted)', fontsize=12)
    plt.title('Residual Plot', fontsize=13)
    plt.grid(alpha=0.3)
    
    plt.tight_layout()
    plot_path = os.path.join(output_dir, 'evaluation_plots.png')
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    logger.info(f"✅ Plots saved to {plot_path}")
    
    # Save metrics summary
    metrics_summary = {
        'Metric': ['Pearson Correlation', 'Spearman Correlation', 'R² Score', 'RMSE', 'MSE', 'MAE'],
        'Value': [pearson_corr, spearman_corr, r2, rmse, mse, mae]
    }
    metrics_df = pd.DataFrame(metrics_summary)
    metrics_path = os.path.join(output_dir, 'metrics_summary.csv')
    metrics_df.to_csv(metrics_path, index=False)
    logger.info(f"✅ Metrics summary saved to {metrics_path}")
    
    print(f"\n📁 All results saved to '{output_dir}/' directory\n")
    
    return {
        'pearson': pearson_corr,
        'spearman': spearman_corr,
        'rmse': rmse,
        'mae': mae,
        'r2': r2
    }

if __name__ == "__main__":
    evaluate_model()



# import pandas as pd
# import numpy as np
# import logging
# import os
# from scipy.stats import pearsonr
# from sklearn.metrics import mean_squared_error

# try:
#     from DeepPurpose import DTI as models
#     from DeepPurpose import utils
# except ImportError:
#     logging.error("DeepPurpose is not installed. Please install it.")
#     exit()

# # Configure logging
# logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
# logger = logging.getLogger(__name__)


# def evaluate_model(test_file='test_set.tsv'):
#     """
#     Evaluates the pre-trained DeepPurpose model on a held-out test set.
#     """
#     if not os.path.exists(test_file):
#         logger.error(f"Test set file not found: {test_file}")
#         logger.error("Please run 'create_datasets.py' first to generate the test set.")
#         return

#     logger.info("Loading pre-trained DeepPurpose model...")
#     try:
#         path = utils.download_pretrained_model('MPNN_CNN_Davis')
#         model = models.model_pretrained(path_dir=path)
#         logger.info("Model loaded successfully.")
#     except Exception as e:
#         logger.error(f"Failed to load model: {e}")
#         return

#     logger.info(f"Loading test data from {test_file}...")
#     test_df = pd.read_csv(test_file, sep='\t')

#     # Prepare data from the test set
#     drug_smiles = test_df['smiles'].tolist()
#     protein_sequences = test_df['target_seq'].tolist()
#     real_affinities = test_df['affinity'].tolist()

#     logger.info(f"Making predictions on {len(test_df)} test samples...")
    
#     # --- THIS IS THE FINAL FIX ---
#     # The model's core prediction function expects separate lists for drugs and targets,
#     # not a complex DataFrame. We will call it directly.
#     predicted_affinities = model.predict(drug=drug_smiles, target=protein_sequences)
#     # --- END OF FIX ---

#     # --- Calculate Performance Metrics ---
#     # Ensure both lists are NumPy arrays for calculation
#     real_affinities = np.array(real_affinities)
#     predicted_affinities = np.array(predicted_affinities)

#     correlation, _ = pearsonr(real_affinities, predicted_affinities)
#     rmse = mean_squared_error(real_affinities, predicted_affinities, squared=False)

#     # --- Print the Performance Report ---
#     print("\n" + "="*50)
#     print(" DTI Model Performance Report")
#     print("="*50)
#     logger.info(f"Evaluated on: {len(test_df)} drug-target pairs from '{test_file}'")
#     print("-" * 50)
#     logger.info(f"Pearson Correlation (r): {correlation:.4f}")
#     print(
#         "  - Interpretation: This measures the ranking ability of the model.\n"
#         "    A value > 0.6 is generally considered a good correlation for this task.\n"
#         "    Closer to 1.0 is better."
#     )
#     print("-" * 50)
#     logger.info(f"Root Mean Squared Error (RMSE): {rmse:.4f}")
#     print(
#         "  - Interpretation: This is the average prediction error in pIC50 units.\n"
#         "    A value < 1.0 is generally considered a strong result.\n"
#         "    Lower is better."
#     )
#     print("=" * 50)

# if __name__ == "__main__":
#     evaluate_model()
