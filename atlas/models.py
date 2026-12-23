"""Use the fitted coefficients, or validate and use fresh R fits from the same counts."""
from pathlib import Path
import numpy as np
import pandas as pd

using_counts = Path("fits").is_dir()


def model(name):
    keys = ["group", "gene"] if name == "pseudobulk" else ["gene"]
    source = pd.read_csv(Path("inputs") / (name + ".csv.gz"), keep_default_na=False)
    if source.gene.eq("").any() or source.duplicated(keys).any():
        raise ValueError(f"Missing or duplicated gene labels in {name}")
    reference = source.set_index(keys)
    if not np.isfinite(reference.to_numpy(dtype=float)).all():
        raise ValueError(f"Missing or non-finite estimates in {name}")
    if not using_counts:
        return source
    fitted = pd.read_csv(Path("fits") / (name + ".csv"), keep_default_na=False)
    fitted = fitted.set_index(keys)
    if not fitted.index.is_unique:
        raise ValueError(f"Duplicate rows in {name}")
    if not fitted.index.sort_values().equals(reference.index.sort_values()):
        raise ValueError(f"Gene universe differs after refitting {name}")
    fitted = fitted.loc[reference.index,reference.columns]
    np.testing.assert_allclose(fitted.to_numpy(), reference.to_numpy(), atol=1e-6, rtol=1e-6,
                               err_msg=f"Discrepant estimates for {name}")
    print(name, len(fitted), "refitted rows, maximum absolute difference",
          float(np.max(np.abs(fitted.to_numpy()-reference.to_numpy()))), flush=True)
    return fitted.reset_index()
