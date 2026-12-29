import pandas as pd, sys

a = pd.read_parquet(sys.argv[1])
out = []
for k in "on":
    d = a[a[k + "_ok"] & (a[k + "m"] < 13) & a[k + "_P"].between(300, 450)]
    print(k, len(d), d.clean.sum(), d.o_ra.count())
    out.append(
        d[
            [
                "G",
                "M1",
                "clean",
                "o_ra",
                "o_dec",
                "o_flag_bits",
                "n_solution_type",
                k + "m",
            ]
            + [k + "_" + q for q in ["P", "e", "inc", "pi", "a"]]
        ]
        .set_axis(
            [
                "G",
                "M1",
                "clean",
                "ra",
                "dec",
                "flag",
                "n_solution",
                "mass",
                "P",
                "e",
                "inc",
                "plx",
                "a",
            ],
            axis=1,
        )
        .assign(cat=k)
    )
b = pd.concat(out)
print(b.index.nunique())
b.to_csv("targets.csv")
