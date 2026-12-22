"""Numerical validation only. These error scales are intentionally unrealistic."""
import numpy as np
import pandas as pd
from solar_recovery import simulate, summarize, OFFSETS


def main():
    d = np.load("solar_design.npz")
    out = []
    for factor in (100, 1000):
        cases = []
        for k in range(len(pd.read_csv("cadences.csv"))):
            for j in range(len(OFFSETS)):
                key = f"{k}_{j}_"
                df = simulate(
                    factor * d[key + "base"],
                    factor * d[key + "rv"],
                    5,
                    993300 + 31 * k + j,
                    n=128,
                    stress=False,
                )
                cases.append(df.assign(draw=np.arange(len(df))))
        result = summarize(pd.concat(cases))
        out.append(dict(error_divisor=factor, pc=5, **result))
        print(out[-1], flush=True)
    pd.DataFrame(out).to_csv("positive_control.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    main()
