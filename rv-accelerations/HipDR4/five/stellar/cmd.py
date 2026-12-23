"""Conditional colour-magnitude likelihoods for single-star light vs q in [0.8, 1].

Compute a quadrature in log(M1) and q. These diagnostics use some of the
information in the original mass prior; they are not independent orbit factors.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp

P = Path(__file__).resolve().parent
R = P.parent.parent
grid = pd.read_csv(R / "phot/eem_grid.csv")
def at(m, key):
    return np.interp(m, grid.M_sun, grid[key])

def flux(m):
    g = at(m, "G")
    rp = g - at(m, "G_RP")
    return 10**(-0.4*np.array([g, rp + at(m, "BP_RP"), rp]))

def quant(v, w):
    return np.interp([.16, .50, .84], np.cumsum(w)/np.sum(w), v)

def photometry():
    return pd.read_csv(R / "phot/hosts.csv").set_index('hip').loc[
        pd.read_csv(R / 'results/priority_rv.csv').hip].join(
        pd.read_csv(P / 'xref.csv').set_index('hip')[['TIC_Teff','TIC_s_Teff','TIC_E(B-V)']])

def run(nm=720, nq=100):
    data = photometry()
    m = np.exp(np.log(.55) + (np.arange(nm)+.5)/nm*np.log(1.61/.55))
    q = np.r_[0., .8 + (np.arange(nq)+.5)*.2/nq, np.linspace(.95, 1., 21)]
    f1 = flux(m)[:,None,:]
    f2 = flux(q[:,None]*m[None,:])
    f2[:,0,:] = 0.
    g,bp,rp = -2.5*np.log10(f1 + f2)
    t1 = at(m, "Teff")
    t2 = at(q[:,None]*m[None,:], "Teff")
    temp = (f1[0]*t1 + f2[0]*t2)/(f1[0]+f2[0])
    summary = []
    tracks = []
    for hip, b in data.iterrows():
        # Central correction follows the Gaia-derived host table. Extinction sensitivity uses raw colour.
        for mode, sg, sc, use_t, no_a in [
                ("cmd",.20,.045,False,False),("broad",.35,.08,False,False),
                ("raw",.20,.045,False,True),("spectral",.20,.045,True,False)]:
            if no_a:
                G = b.phot_g_mean_mag + 5*np.log10(b.plx_cmd) - 10
                C = b.bp_rp
            else:
                G,C = b.MG,b.C0
            loglike = -.5*((g-G)**2/sg**2 + (bp-rp-C)**2/sc**2)
            if use_t:
                loglike -= .5*(temp - b.TIC_Teff)**2/(b.TIC_s_Teff**2 + 125**2)
            weights = np.exp(loglike-loglike.max())
            m16,m50,m84 = quant(m,weights[0])
            m16b,m50b,m84b = quant(m, weights[1:nq+1].sum(axis=0))
            lz = logsumexp(loglike, axis=1) - np.log(nm)
            logratio = logsumexp(lz[1:nq+1]) - np.log(nq) - lz[0]
            summary.append(dict(hip=hip,mode=mode,sigma_G=sg,sigma_BP_RP=sc,
                G_abs=G,BP_RP=C,M1_p16=m16,M1_p50=m50,M1_p84=m84,
                M1_pair_p16=m16b,M1_pair_p50=m50b,M1_pair_p84=m84b,
                ln_Bpair_single=logratio,ln_Bequal_single=lz[-1]-lz[0]))
            for i in range(1,len(q)):
                tracks.append(dict(hip=hip,mode=mode,q=q[i],ln_Lratio=lz[i]-lz[0]))
    return pd.DataFrame(summary), pd.DataFrame(tracks)

if __name__ == '__main__':
    a,b = run()
    refined,_ = run(nm=1440,nq=200)
    assert np.max(abs(a.ln_Bpair_single-refined.ln_Bpair_single)) < .002
    a.to_csv(P/'cmd.csv',index=False,float_format='%.7g')
    b.to_csv(P/'cmd_ratio.csv',index=False,float_format='%.8g')
    print(a[['hip','mode','M1_p50','M1_pair_p50','ln_Bpair_single','ln_Bequal_single']].round(3).to_string(index=False))
