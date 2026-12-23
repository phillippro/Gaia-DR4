"""Offline crosschecks of Hipparcos scan and reference products."""
from pathlib import Path
import pandas as pd
import numpy as np

def verify():
    h=pd.read_parquet("ref.parquet").sort_values("hip")
    v=pd.read_parquet("scans.parquet")
    assert len(h)==h.hip.nunique()==h.source_id.nunique()==10307
    assert h.source_id.dtype==v.source_id.dtype==np.int64
    assert len(v)==1187675 and v.sig.gt(0).all() and np.isfinite(v.to_numpy()).all()
    if "row_geo" not in v.columns:
        # GitHub carries just the fit columns. Compare each star to its archived scan count.
        counts = pd.read_csv("../results/Hipparcos_DR4_10307.csv",
                             usecols=["source_id", "nh"]).set_index("source_id").nh
        assert h.iad_strict.sum() == 10284 and h.source_id.isin(counts.index).all()
        assert v.groupby("source_id").size().reindex(counts.index).equals(counts)
        print("Hipparcos fit inputs verified", len(h), len(v), int(h.iad_strict.sum()))
        return
    assert np.array_equal(v.groupby("hip").size().values,h.n_ok.to_numpy())
    assert np.array_equal(np.repeat(h.source_id,h.n_ok).to_numpy(),v.source_id.to_numpy())
    assert h.iad_strict.sum()==10284 and h.iad_ok.all()
    java=h[h.method.ne("hip1_FN")].set_index("hip")
    assert len(java)==10295
    fine=h[h.iad_strict]
    assert (fine.offmax<.12).all() and (fine.errmax<.04).all() and (fine.nr==fine.nnegative_nob).all()
    w=v.loc[v.row_geo.ge(0)].reset_index(drop=True)
    if Path("raw.parquet").exists():
        raw=pd.read_parquet("raw.parquet")
        starts=raw.reset_index().groupby("hip")["index"].min()
        i=w.hip.map(starts).to_numpy()
        for k in ["iorb","t","pf","s","c","res","sres"]:
            j=w.row_res if k in ("res","sres") else w.row_geo
            assert np.array_equal(w[k].to_numpy(),raw[k].to_numpy()[i+j.to_numpy()]),k
    def param(key):return w.hip.map(java[key].fillna(0)).to_numpy()
    def along(field):return w.s*param(field+"ra")+w.c*param(field+"dec")
    y=w.res+w.pf*param("plx")+w.t*along("pm")+(w.t**2-.81)*along("dpm")/2+(w.t**3-1.69*w.t)*along("ddpm")/6
    np.testing.assert_allclose(w.y,y,rtol=1e-13,atol=2e-11)
    np.testing.assert_allclose(w.sig,w.sres*param("infl"),rtol=1e-13,atol=1e-12)
    if Path("hip2java.csv").exists():
        full=pd.read_csv("hip2java.csv").set_index("hip")
        assert len(full)==117950 and full.index.is_unique
        for k in ("ra","dec","plx"):
            np.testing.assert_allclose(full.loc[java.index,k],java[k],rtol=0,atol=1e-11)
    print("Hipparcos checks passed",len(h),len(v),int(fine.hip.size))

if __name__=="__main__":verify()
