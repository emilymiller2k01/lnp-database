import pandas as pd
from pathlib import Path

base = Path("/home/em3g20/lnp/microfluidics_dataset")

formulations = pd.read_csv(base / "code/data/formulations.csv")
wet_lab      = pd.read_csv(base / "code/data/wet_lab_validation.csv")

formulations["source"] = "formulations"      # n=304, initial+new raw combined
wet_lab["source"]      = "wet_lab_validation"  # n=12, independent operator/lab

gn    = pd.read_csv(base / "data_extensions/formulations_extended_with_gn.csv")
smote = pd.read_csv(base / "data_extensions/formulations_extended_with_SMOTE.csv")

formulations["is_synthetic"] = False
wet_lab["is_synthetic"]      = False
gn["is_synthetic"]           = True
smote["is_synthetic"]        = True

gn["source"]    = "gn_augmented"
smote["source"] = "smote_augmented"

combined_all = pd.concat([formulations, wet_lab, gn, smote], ignore_index=True)
combined_all.to_csv(base / "combined_all_with_flags.csv", index=False)

print(combined_all.groupby(["source", "is_synthetic"]).size())