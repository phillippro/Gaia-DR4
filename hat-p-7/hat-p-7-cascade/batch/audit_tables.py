"""Check published counts and clustered inference without full histories."""
import pandas as pd
from analyse import paired

a = pd.read_csv("outcomes.csv").sort_values("j")
assert a.j.tolist() == list(range(192))
assert (a.j == 8*(a.id-50)+2*a.phase+a.B).all()
assert a.source.nunique() == 24
assert (a.hit == ((a.aend>0) & (a.aend<.1) & (a.eend<.1))).all()
expected = pd.read_csv("tests.csv")
rows = []
for key in expected.endpoint:
    sample = a
    if key == "cross10":
        sample = a[a.qc>10]
    if key == "excite40":
        sample = a[a.qc>=8]
    rows.append(paired(sample, key))
results = pd.DataFrame(rows)
pd.testing.assert_frame_equal(results, expected, check_dtype=False, atol=1e-10)
print(results.to_string(index=False))
