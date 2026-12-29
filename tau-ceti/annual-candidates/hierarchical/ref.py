from model import *

df = pd.read_csv("refs.csv").query("not excluded")
val = ref_validation(df)
val.to_csv("valref.csv", index=False)
p = train_ref(df)
a = pd.DataFrame(
    [[k, *u[:3], np.exp(u[3]), *np.sqrt(np.diag(C))] for k, (u, C) in p.items()],
    columns="G b slope color tau se_b se_s se_c se_logtau".split(),
)
a.to_csv("refpost.csv", index=False)
print(a.round(5).to_string(index=False))
for name, d in [("all", val), ("field", val[~val.hip]), ("hip", val[val.hip])]:
    print(
        name,
        len(d),
        np.median(abs(d.b)),
        np.median(abs(d.b - d.pred)),
        np.mean(abs(d.b - d.pred) < 1.96 * np.hypot(d.se, d.sig)),
    )
