import pandas as p

d = p.read_csv("grid.csv")
print(d.query("years==20 & peryr==100 & sigma==1").round(4).to_string(index=False))
print(
    p.read_csv("limits.csv")
    .query("projection==0.5 & peryr in [30,100,150]")
    .pivot(index=["bh", "years", "peryr"], columns="model", values="max_sigma")
)
print(
    p.read_csv("quadrupole.csv")
    .query('years==20 & peryr==100 & sigma==1 & model=="quiet"')
    .round(4)
    .to_string(index=False)
)
