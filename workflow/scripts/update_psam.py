"""Write the PSAM with the PCA ancestry of every array the ancestry check
marked UPDATE.

Rule update_psam of the QC workflow runs this script. Both tables are read
with every column as text, so each value is written back as PLINK wrote it.
Read as numbers, the ids 007 and 010 of a cohort whose ids are all digits
would be written back as 7 and 10, and would then name other arrays in every
later step. A SEX column with one missing value would be written as 1.0 and
2.0.
"""

import pandas as pd


def update_ancestry(psam_path, ancestry_path, out_path):
    """Copy the PSAM at psam_path to out_path, with Provided_Ancestry set to
    PCA_Assignment for each IID that ancestry_path marks UPDATE."""
    ancestry_check = pd.read_csv(ancestry_path, sep="\t", dtype=str)
    psam = pd.read_csv(psam_path, sep="\t", dtype=str)
    updates = ancestry_check[ancestry_check["UPDATE/REMOVE/KEEP"] == "UPDATE"]
    updated = psam.merge(updates[["IID", "PCA_Assignment"]], on="IID", how="left")
    updated["Provided_Ancestry"] = updated["PCA_Assignment"].combine_first(
        updated["Provided_Ancestry"]
    )
    updated = updated.drop(columns=["PCA_Assignment"])
    updated.to_csv(out_path, sep="\t", na_rep="NA", index=False)


# Snakemake's script directive defines the snakemake object
if __name__ == "__main__":
    update_ancestry(
        snakemake.input["psam"],
        snakemake.input["ancestry"],
        snakemake.output["anc_updated_psam"],
    )
