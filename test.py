import pandas as pd

df = pd.read_csv('IC50_bind.tsv', sep='\t', nrows=10)
print(df.columns)
print(f"Rows: {len(df)}, Unique drugs: {df['drug_id'].nunique()}, Unique targets: {df['target_id'].nunique()}")