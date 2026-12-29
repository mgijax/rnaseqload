import pandas as pd
import numpy as np

input_file = "/data/loads/liangh/rnaseqload/gene_group/2_merged/merged_tpm.csv"
output_file = "/data/loads/liangh/rnaseqload/gene_group/2_merged/gene_grouped.csv"

df = pd.read_csv(input_file)

# Get expression columns
tpm = df.drop(columns=["gene"]).apply(pd.to_numeric, errors="raise")

# Validate TPM values
if tpm.isna().any().any():
    raise ValueError("Missing TPM values found.")

if (tpm < 0).any().any():
    raise ValueError("Negative TPM values found.")

# Extract tissue names from column names
# Example: heart_E-GEOD-65775 -> heart
tpm.columns = tpm.columns.str.split("_E-", n=1).str[0]

# Average experiments within each tissue
tissue_tpm = tpm.T.groupby(level=0).mean().T

print(f"Number of experiments: {tpm.shape[1]}")
print(f"Number of tissues: {tissue_tpm.shape[1]}")
print(f"Tissues: {tissue_tpm.columns.tolist()}")

# Method 1: Average TPM across tissues
average_tpm = tissue_tpm.mean(axis=1)

# Method 2: Average log-transformed TPM across tissues
average_log_tpm = np.log2(tissue_tpm + 1).mean(axis=1)

# Classify genes using quantile thresholds
def classify_expression(values):
    q1 = values.quantile(1 / 3)
    q2 = values.quantile(2 / 3)

    print(f"Lower threshold: {q1:.4f}")
    print(f"Upper threshold: {q2:.4f}")

    return np.select(
        [values <= q1, values <= q2],
        ["low", "medium"],
        default="high"
    )

# Generate output
result = pd.DataFrame({"gene": df["gene"]})

print("\nAverage TPM:")
result["average"] = classify_expression(average_tpm)

print("\nAverage log-transformed TPM:")
result["log-transformed"] = classify_expression(average_log_tpm)

# Save output
result.to_csv(output_file, index=False)

# Print summary
print(f"\nTotal genes: {len(result)}")

print("\nAverage TPM groups:")
print(result["average"].value_counts())

print("\nLog-transformed TPM groups:")
print(result["log-transformed"].value_counts())

print("\nComparison:")
print(pd.crosstab(result["average"], result["log-transformed"]))

print(f"\nOutput saved to: {output_file}")