"""
Complete DTI Model Evaluation on Davis Dataset
Fixed version that downloads Davis dataset directly
"""

import pandas as pd
import numpy as np
import logging
import os
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import mean_squared_error, mean_absolute_error, r2_score
from sklearn.model_selection import train_test_split
import matplotlib.pyplot as plt
import urllib.request
import zipfile

try:
    from DeepPurpose import DTI as models
    from DeepPurpose import utils
except ImportError:
    logging.error("DeepPurpose is not installed. Please install it.")
    exit()

# Configure logging
logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger(__name__)


def download_davis_dataset():
    """Download Davis dataset from DeepPurpose GitHub"""
    data_dir = './data'
    os.makedirs(data_dir, exist_ok=True)
    
    davis_file = os.path.join(data_dir, 'davis.zip')
    
    if not os.path.exists(davis_file):
        logger.info("📥 Downloading Davis dataset from GitHub...")
        url = "https://github.com/kexinhuang12345/DeepPurpose/raw/master/DATASET/davis.zip"
        try:
            urllib.request.urlretrieve(url, davis_file)
            logger.info("✅ Davis dataset downloaded successfully")
        except Exception as e:
            logger.error(f"Failed to download Davis dataset: {e}")
            return None
    
    # Extract if needed
    extracted_dir = os.path.join(data_dir, 'davis')
    if not os.path.exists(extracted_dir):
        logger.info("📂 Extracting Davis dataset...")
        with zipfile.ZipFile(davis_file, 'r') as zip_ref:
            zip_ref.extractall(data_dir)
        logger.info("✅ Dataset extracted successfully")
    
    return extracted_dir


def load_davis_from_files():
    """Load Davis dataset from extracted files"""
    data_dir = download_davis_dataset()
    if data_dir is None:
        return None, None, None
    
    logger.info("📂 Loading Davis dataset files...")
    
    try:
        # Load data files
        Y = pd.read_csv(os.path.join(data_dir, 'Y'), header=None, sep='\s+').values
        folds = pd.read_csv(os.path.join(data_dir, 'folds0.txt'), header=None).values.flatten()
        
        with open(os.path.join(data_dir, 'ligands_can.txt'), 'r') as f:
            drugs = [line.strip() for line in f.readlines()]
        
        with open(os.path.join(data_dir, 'proteins.txt'), 'r') as f:
            targets = [line.strip() for line in f.readlines()]
        
        # Create drug-target pairs
        X_drug, X_target, y = [], [], []
        
        for i in range(len(drugs)):
            for j in range(len(targets)):
                X_drug.append(drugs[i])
                X_target.append(targets[j])
                y.append(Y[i, j])
        
        logger.info(f"✅ Davis dataset loaded successfully")
        logger.info(f"   Total samples: {len(X_drug)}")
        logger.info(f"   Unique drugs: {len(set(X_drug))}")
        logger.info(f"   Unique targets: {len(set(X_target))}")
        
        return X_drug, X_target, y
        
    except Exception as e:
        logger.error(f"Failed to load Davis dataset files: {e}")
        return None, None, None


def evaluate_on_davis_dataset(output_dir='evaluation_results_davis'):
    """
    Evaluate MPNN_CNN_Davis model on the Davis kinase dataset.
    """
    os.makedirs(output_dir, exist_ok=True)
    
    logger.info("="*60)
    logger.info("🎯 Evaluating MPNN_CNN_Davis Model on Davis Dataset")
    logger.info("="*60)
    
    # Step 1: Load Davis dataset
    logger.info("\n📂 Loading Davis kinase dataset...")
    X_drug, X_target, y = load_davis_from_files()
    
    if X_drug is None:
        logger.error("Failed to load Davis dataset")
        return None
    
    # Step 2: Create train/test split (80/20)
    logger.info("\n📊 Creating train/test split (80/20)...")
    X_drug_train, X_drug_test, X_target_train, X_target_test, y_train, y_test = train_test_split(
        X_drug, X_target, y, 
        test_size=0.2, 
        random_state=42
    )
    logger.info(f"   Training samples: {len(X_drug_train)}")
    logger.info(f"   Test samples: {len(X_drug_test)}")
    
    # Step 3: Load pre-trained model
    logger.info("\n🤖 Loading pre-trained MPNN_CNN_Davis model...")
    try:
        path = utils.download_pretrained_model('MPNN_CNN_Davis')
        model = models.model_pretrained(path_dir=path)
        logger.info("✅ Model loaded successfully")
    except Exception as e:
        logger.error(f"Failed to load model: {e}")
        return None
    
    # Step 4: Process test data
    logger.info("\n⚙️  Processing test data...")
    X_pred = utils.data_process(
        X_drug=X_drug_test,
        X_target=X_target_test,
        y=y_test,
        drug_encoding='MPNN',
        target_encoding='CNN',
        split_method='no_split'
    )
    
    # Step 5: Make predictions
    logger.info("\n🔮 Making predictions on test set...")
    y_pred = model.predict(X_pred)
    
    # Convert to numpy arrays
    y_test = np.array(y_test)
    y_pred = np.array(y_pred)
    
    # Step 6: Calculate metrics
    logger.info("\n📈 Calculating performance metrics...")
    pearson_corr, pearson_pval = pearsonr(y_test, y_pred)
    spearman_corr, spearman_pval = spearmanr(y_test, y_pred)
    rmse = mean_squared_error(y_test, y_pred, squared=False)
    mse = mean_squared_error(y_test, y_pred)
    mae = mean_absolute_error(y_test, y_pred)
    r2 = r2_score(y_test, y_pred)
    
    residuals = y_test - y_pred
    mean_residual = np.mean(residuals)
    std_residual = np.std(residuals)
    
    # Step 7: Print comprehensive report
    print("\n" + "="*70)
    print(" 🎯 DTI Model Performance Evaluation Report")
    print("="*70)
    print(f"\n📊 Dataset: Davis Kinase Benchmark")
    print(f"📈 Test Samples: {len(y_test)} drug-target pairs")
    print(f"🧪 Model: MPNN_CNN_Davis (pre-trained)")
    print("\n" + "-"*70)
    
    print("\n🔹 CORRELATION METRICS (Ranking Quality)")
    print(f"   Pearson Correlation (r):  {pearson_corr:.4f} (p-value: {pearson_pval:.2e})")
    print(f"   Spearman Correlation (ρ): {spearman_corr:.4f} (p-value: {spearman_pval:.2e})")
    print(f"   R² Score:                 {r2:.4f}")
    print("\n   📝 Interpretation:")
    if pearson_corr > 0.80:
        print(f"      ✅ EXCELLENT correlation (r > 0.80)")
        print(f"      ✅ Model shows strong predictive ability for kinase-drug interactions")
    elif pearson_corr > 0.70:
        print(f"      ✅ GOOD correlation (r > 0.70)")
        print(f"      ✅ Model demonstrates reliable ranking of binding affinities")
    elif pearson_corr > 0.60:
        print(f"      ⚠️  MODERATE correlation (r > 0.60)")
    else:
        print(f"      ❌ POOR correlation (r < 0.60)")
    
    print("\n🔹 ERROR METRICS (Prediction Accuracy)")
    print(f"   RMSE (Root Mean Squared Error): {rmse:.4f} pKd")
    print(f"   MSE (Mean Squared Error):       {mse:.4f}")
    print(f"   MAE (Mean Absolute Error):      {mae:.4f} pKd")
    print("\n   📝 Interpretation:")
    if rmse < 0.70:
        print(f"      ✅ EXCELLENT prediction accuracy (RMSE < 0.70)")
        print(f"      ✅ Average error ~{rmse:.2f} log units (≈{10**rmse:.1f}x difference)")
    elif rmse < 1.0:
        print(f"      ✅ GOOD prediction accuracy (RMSE < 1.0)")
        print(f"      ✅ Average error ~{rmse:.2f} log units (≈{10**rmse:.1f}x difference)")
    elif rmse < 1.5:
        print(f"      ⚠️  MODERATE accuracy (RMSE < 1.5)")
    else:
        print(f"      ❌ POOR accuracy (RMSE > 1.5)")
    
    print("\n🔹 RESIDUAL ANALYSIS")
    print(f"   Mean Residual:     {mean_residual:.4f}")
    print(f"   Std Residual:      {std_residual:.4f}")
    print(f"   Min Residual:      {np.min(residuals):.4f}")
    print(f"   Max Residual:      {np.max(residuals):.4f}")
    
    print("\n🔹 COMPARISON WITH PUBLISHED BENCHMARKS")
    print(f"   Expected Performance (DeepPurpose Paper):")
    print(f"      • Pearson r: 0.85-0.90")
    print(f"      • RMSE: 0.60-0.70")
    print(f"\n   Your Results:")
    print(f"      • Pearson r: {pearson_corr:.4f}")
    print(f"      • RMSE: {rmse:.4f}")
    
    if pearson_corr > 0.80 and rmse < 0.80:
        print(f"\n   ✅ Your results are CONSISTENT with published benchmarks!")
    elif pearson_corr > 0.70 and rmse < 1.0:
        print(f"\n   ✅ Your results are ACCEPTABLE and within reasonable range!")
    else:
        print(f"\n   ⚠️  Your results differ from expected benchmarks")
    
    print("\n" + "="*70)
    
    # Save results
    results_df = pd.DataFrame({
        'Real_Affinity': y_test,
        'Predicted_Affinity': y_pred,
        'Residual': residuals
    })
    results_csv = os.path.join(output_dir, 'davis_prediction_results.csv')
    results_df.to_csv(results_csv, index=False)
    logger.info(f"\n✅ Detailed results saved to {results_csv}")
    
    # Create visualizations
    logger.info("📊 Generating visualization plots...")
    try:
        fig, axes = plt.subplots(1, 2, figsize=(14, 6))
        
        ax1 = axes[0]
        ax1.scatter(y_test, y_pred, alpha=0.5, edgecolors='k', s=40)
        min_val, max_val = min(y_test.min(), y_pred.min()), max(y_test.max(), y_pred.max())
        ax1.plot([min_val, max_val], [min_val, max_val], 'r--', lw=2, label='Perfect Prediction')
        ax1.set_xlabel('Real Affinity (pKd)', fontsize=13)
        ax1.set_ylabel('Predicted Affinity (pKd)', fontsize=13)
        ax1.set_title(f'Davis Dataset: r={pearson_corr:.3f}, RMSE={rmse:.3f}', fontsize=14, fontweight='bold')
        ax1.legend(fontsize=11)
        ax1.grid(alpha=0.3)
        
        ax2 = axes[1]
        ax2.scatter(y_pred, residuals, alpha=0.5, edgecolors='k', s=40)
        ax2.axhline(y=0, color='r', linestyle='--', lw=2)
        ax2.set_xlabel('Predicted Affinity (pKd)', fontsize=13)
        ax2.set_ylabel('Residuals (Real - Predicted)', fontsize=13)
        ax2.set_title('Residual Distribution', fontsize=14, fontweight='bold')
        ax2.grid(alpha=0.3)
        
        plt.tight_layout()
        plot_path = os.path.join(output_dir, 'davis_evaluation_plots.png')
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')
        logger.info(f"✅ Plots saved to {plot_path}")
        plt.close()
    except Exception as e:
        logger.warning(f"Could not generate plots: {e}")
    
    # Save metrics summary
    metrics_summary = pd.DataFrame({
        'Metric': ['Pearson r', 'Spearman ρ', 'R²', 'RMSE', 'MAE', 'Test Samples'],
        'Value': [f"{pearson_corr:.4f}", f"{spearman_corr:.4f}", f"{r2:.4f}", 
                  f"{rmse:.4f}", f"{mae:.4f}", f"{len(y_test)}"]
    })
    metrics_path = os.path.join(output_dir, 'davis_metrics_summary.csv')
    metrics_summary.to_csv(metrics_path, index=False)
    logger.info(f"✅ Metrics summary saved to {metrics_path}")
    
    print(f"\n📁 All results saved to '{output_dir}/' directory")
    print("\n✅ Evaluation complete! Use these results in your research paper.")
    print("="*70 + "\n")
    
    return {
        'pearson': pearson_corr,
        'rmse': rmse,
        'test_samples': len(y_test)
    }


if __name__ == "__main__":
    print("\n" + "="*70)
    print(" 🚀 Starting MPNN_CNN_Davis Model Evaluation on Davis Dataset")
    print("="*70 + "\n")
    
    metrics = evaluate_on_davis_dataset()
    
    if metrics:
        print(f"\n✅ SUCCESS! Pearson r: {metrics['pearson']:.4f}, RMSE: {metrics['rmse']:.4f}")
    else:
        print("\n❌ Evaluation failed. Please check error messages above.")

