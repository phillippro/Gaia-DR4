"""Index and commentary on 18 dated examples, regenerated from the reduced data."""
import pandas as pd
from atlas import STARS,case_data
from tables import tab, texname, write, tr, num, ci, gain
from paths import R

NOTES = [
r"""The visit correction weakens the K26 displacement. The small common velocity amplitude is compatible with a nearly face-on fitted orbit. See the \hyperref[scan]{period scan} and \hyperref[late]{later ESPRESSO test}. The projection coefficient above differs from the measured instrumental offset.""",
r"""All six RVBank exposures on JD 2457641 are displaced by about 2.18~km~s$^{-1}$. Matching DACE exposures within 0.5~s show no comparable displacement. The plot retains the night. Omitting it gives $B=+0.12\pm0.14$~\RVe{} and joint $K=0.30$~\RVe. The large scale in (a,b) reflects that single night.""",
r"""K26 used a circular orbit. Its amplitude is much larger than supported by these velocities. Applying the correction at $G=2.66$ extrapolates beyond the bright edge. The \hyperref[case09]{catalog entry} for this star uses a different amplitude and orientation.""",
r"""Only 22 HARPS nights are available. The predicted velocity excursion greatly exceeds the measured scatter even when freeing phase over the quoted period range. The \hyperref[case16]{alternative fit} refers to the same star.""",
r"""A large fraction of this particular displacement projects onto parallax. The revised \hip{} file fails the consistency checks. The original correlated FAST and NDAC abscissae are shown instead.""",
r"""Every one of the 20 Hekker epochs enters the calculation. The fixed prediction for these dates has an rms above 300~\RVe. Allowing almost parabolic trajectories could hide periastron in an observing gap. See the \hyperref[rv]{phase test}.""",
r"""This star is a member of the calibration sample. We withhold it when estimating its correction. Its 16 historical velocities cover 1,688 days. The nominal dark-companion prediction has a large mismatch over this time span.""",
r"""The large eccentricity makes phase coverage particularly important. The smallest predicted rms within two quoted period errors is 48~\RVe{} at fixed $e$. Relaxing $e$ as well weakens the constraint. The calibration omits this star.""",
r"""The exoplanet catalog references this OA solution. K26's \hyperref[case03]{circular solution} predicts an even larger velocity amplitude. Neither matches the HARPS series at the nominal elements. The calibration is extrapolated in magnitude.""",
r"""A fitted 4.479-day modulation and its first harmonic absorb part of the rotational signal. Dense sequences yield 36 nightly bins. The selected Orbital solution resembles the \hyperref[case17]{alternate OA solution}. The visit correction is extrapolated in color.""",
r"""An actual giant companion gives a sizable signed response despite positive $C$. The 15 points are reconstructed from the published ELODIE figure. The \hyperref[known]{flexible analysis} includes RVS and permits a change in phase and eccentricity.""",
r"""This comparison retains acceleration and jerk in \gaia{} and era means alone in the velocities. The template diagnostic uses five sky columns. A quadratic velocity drift and a new ephemeris give a much smaller amplitude in the \hyperref[known]{flexible analysis}.""",
r"""The signed-amplitude uncertainty uses 45 groups of RVS epochs. The fixed phase is poorly supported by spectroscopy. Releasing the elements allows a large eccentricity. The existing data do not settle the interpretation of this case.""",
r"""This catalog entry falls in the lower shoulder. The uncertainty on $B$ uses 30 groups of RVS epochs. No independent ground-based series is used. Its very small projection on the AL constant illustrates how the scan response changes away from one year.""",
r"""This high-eccentricity orbit is distinct from the \hyperref[case02]{K26 fit}. The same anomalous night appears here. With JD 2457641 omitted the coefficient is $-0.51\pm0.20$~\RVe. These results are sensitive to the velocity reduction.""",
r"""The alternative eccentric model differs from the \hyperref[case04]{K26 orbit}. Both have the sign associated with a negative AL offset. A change in the assumed ephemeris can reverse the fitted velocity coefficient.""",
r"""The OA solution was not the one selected by the exoplanet catalog. Compare the \hyperref[case10]{Orbital fit}. The same rotational correction and ground-based data enter both fits. Color is outside the calibration interval.""",
r"""This circular solution gives a different signed velocity amplitude from the \hyperref[case11]{Orbital model}. The \hyperref[known]{combined ELODIE and RVS fit} favors an eccentric orbit. Both astrometric templates project positively on the negative AL constant."""
]
ORIGINS = {'Kervella A.8':'K26', 'OA supp':'OA supp.', 'Orbital supp':'Orbital supp.', 'OA Jerk main':'OA + jerk'}
def small(x):
    if abs(x)>999:return '$%+.2f\\times10^{%d}$'%(x/(10**(len(str(int(abs(x))))-1)),len(str(int(abs(x))))-1)
    return gain(x,2)
def main():
    rows=[]
    pages=[]
    a=tab('named_astrometry').query("mode=='frozen' and nuisance=='five' and method=='median' and model=='raw'").set_index('label')
    s=tab('projection_checks').query("sample=='case'").set_index('label')
    v=tab('velocity_test').query("series=='primary' and not slope").set_index('label')
    z=tab('rvs_fits').query("sample=='case' and noise=='profile' and selection=='keep'").set_index('label')
    assert len(STARS)==len(NOTES)==18 and set(STARS)==set(a.index)==set(s.index)
    for ix,(name,note) in enumerate(zip(STARS,NOTES),1):
        r,j,d=case_data(name)
        g=a.loc[name]
        c=s.loc[name]
        rv='R' if 'R' in j.blocks else 'V'
        assert j.blocks=='GH'+rv
        if rv=='R':b,se=z.loc[name,['b','se_group']]
        else:b,se=v.loc[name,['b','se']]
        lead='case%02d'%ix
        orig=ORIGINS[r.origin]
        star=texname(name).replace(' (OA)','')
        if name=='Tau Ceti':star=r'\tc'
        prefix=r'\hyperref[%s]{%s}'%(lead,star)
        nums=str(r.candidate_id)[-5:] if pd.notna(r.candidate_id) else r'\ldots'
        key='Hip 1997' if j.hipversion=='Hip1' else 'Hip 2007'
        tally=(int(j.G_n),int(j.H_n),int(getattr(j,rv+'_n')))
        assert len(d)==sum(tally)
        if ix in [6,9,14,15]:rows.append(r'\midrule')
        rows.append(tr('%02d'%ix,prefix,orig,nums,num(r.P,2),num(c.C,2),*tally, r'\pageref{'+lead+'}'))
        prev=r'\hyperref[case%02d]{Previous}'%(ix-1) if ix>1 else r'\hyperref[known]{Hosts}'
        nxt=r'\hyperref[case%02d]{Next}'%(ix+1) if ix<len(STARS) else r'\hyperref[links]{Sources}'
        tag=star+r'\hspace{8pt}{\fontsize{13}{15}\selectfont\color{steel}'+orig+r'\quad $P=%.2f$ days}'%r.P
        pages.append(r'\pageid{%s}{FIT %02d \quad HIP %d}{%s}'%(lead,ix,r.HIP,tag))
        pages.append(r'{\sffamily\small\color{steel}DR4 \texttt{%s}\quad HD %d\quad $G=%.2f$\quad $G_{\rm BP}-G_{\rm RP}=%.2f$'%(r.source_id,r.HD,g.G,g.color)+(r'\quad '+r.candidate_id if pd.notna(r.candidate_id) else '')+r'\par}')
        pages.append(r'\vspace{4pt}\includegraphics[width=.984\linewidth]{figures/'+lead+r'.pdf}\par')
        # Angles, transforms, signed amplitudes and gains are distinct tests.
        pages.append(r'\smalltxt{Five-column geometry\quad $C=%+.3f$\quad Equivalent AL offset $%+.1f$~\uas\quad Parallax loss $%.1f$\%%\quad $e=%.3f$}'%(c.C,c.equivalent_AL_offset,100.*c.parallax_loss,r.e))
        items=[]
        for desc,sz,inc,amp,mode in [('Published',r.alpha,r.inc,r.K,'fixed'),('Common',j.alpha_mas,j.inc,j.K,'common')]:
            gains=[getattr(j,k+'_'+mode) for k in j.blocks]
            assert abs(sum(gains)-getattr(j,mode+'_gain'))<1.e-5
            items.append(tr(desc,num(sz,3),num(inc,2),num(amp,2),*(small(t) for t in gains),small(sum(gains))))
        write(lead,items)
        pages.append(r'\grid{lrrrrrrr}{Orbit & $\alpha$ (mas) & $i$ ($^\circ$) & $K$ (\RVe) & \gaia & '+key+r' & '+('RVS' if rv=='R' else 'RV')+r' & Total}{'+lead+'}')
        pages.append(r'\smalltxt{Last four columns give weighted gains. The separate '+('RVS' if rv=='R' else 'ground-based')+r' velocity fit gives $B='+ci(b,se,2)[1:]+r'~\RVe.}')
        pages.append(r'\note{'+note+'}')
        pages.append(r'\vfill{\small\sffamily '+prev+r'\hfill\hyperref[atlas]{Fit index and conventions}\hfill '+nxt+r'\par}')
    write('atlas',rows)
    (R/'tables'/'atlas_pages.tex').write_text('\n'.join(pages)+'\n')
if __name__=='__main__':main()
