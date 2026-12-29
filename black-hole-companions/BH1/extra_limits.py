import pandas as pd, numpy as np
from limits import limits

for key in ["any", "five"]:
    x = pd.read_csv("A.csv.gz")
    x["recovered"] = (
        (x.score > 22.839024)
        & (abs(x.peak / x.period - 1) < (0.05 if key == "five" else 100))
    ).astype(int)
    x.to_csv(key + ".csv.gz", index=False)
    limits([key + ".csv.gz"], key)
