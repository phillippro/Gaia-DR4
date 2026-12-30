"""Prepare one ZIP of underlying data per figure and a delimited Table 1.

Use only the standard library so that the journal data products can be regenerated
and checked without a plotting backend. Additional comparisons to the Matplotlib
artists are in src/check_figures.py. Run after producing the result tables.
"""
from pathlib import Path
import math,io,csv,zipfile,os,textwrap
from limit import calculate
P=Path(__file__).resolve().parents[1]
OUT=P/'figure_data'
U=3631.e6*10**(-.4*19)

def read(stem,data=False):
    with (P/('data' if data else 'results')/(stem+'.csv')).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def select(rows,fields):
    return [{k:r[k] for k in fields.split()} for r in rows]

def table(rows,sep=','):
    out=io.StringIO()
    fields=list(rows[0])
    writer=csv.DictWriter(out,fields,lineterminator='\n',delimiter=sep)
    writer.writeheader()
    for r in rows:
        if set(r)!=set(fields):raise ValueError('Nonrectangular table')
        writer.writerow({k:(format(v,'.15g') if isinstance(v,float) else v) for k,v in r.items()})
    return out.getvalue()

def package(n,title,files,notes):
    if set(files)!=set(notes):raise ValueError('Missing file description')
    header=f'Figure {n}. {title}\nA Thermal Flux Limit on the Microlensing Interpretation of the Flare after GW190521'
    intro="""Public working draft, unrefereed. Source J1249+3449 (ZTF19abanrhr) at
192.42621868, +34.82472618 deg. The tables contain derived measurements or
model calculations as described below. No rows are simulated observations.

Files are ASCII, comma separated, with field names on the first line. Read
with a CSV reader such as csv.DictReader in Python 3. Treat identifiers as
text. Flux densities use microjanskys (uJy) on the AB system. Times in days
are barycentric TDB offsets from GW190521 for this direction, using trigger
GPS 1242442967.4 at the geocenter. Times in minutes are specified separately.
Column names are case sensitive. Numerical coordinates include the plotting
margin in some panels. See the manuscript for derivations and systematics."""
    parts=[header,intro]
    payload={}
    for name,values in files.items():
        parts+=[name+'  ('+str(len(values))+' rows)\n'+textwrap.fill(notes[name],77)]
        payload[name]=table(values)
    payload['ReadMe.txt']='\n\n'.join(parts)+'\n'
    target=OUT/f'fig{n}.zip'
    work=target.with_suffix('.tmp')
    with zipfile.ZipFile(work,'w') as z:
        for name,txt in sorted(payload.items()):
            info=zipfile.ZipInfo(name,date_time=(2026,12,30,0,0,0))
            info.external_attr=0o100644<<16
            z.writestr(info,txt.encode('ascii'),compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(work) as z:
        assert z.testzip() is None
        for k,v in payload.items():assert z.read(k).decode('ascii')==v
    os.replace(work,target)
    print(target.name,{k:len(r) for k,r in files.items()})

def flux():
    z=read('forced',True)
    weights={r['id']:float(r['weight']) for r in read('weights') if r['band']=='r'}
    samples=[dict(id=r['id'],field=r['field'],day=r['t'],flux=U*float(r['value']),
                  error=U*float(r['quoted_e']),weight=weights.get(r['id'],0.))
             for r in z if r['band']=='r' and -48<=float(r['t'])<93]
    m=read('contrasts')[0]
    pf=calculate(float(m['delta']))
    summary=[dict(reference=m['baseline_flux'],peak=m['peak'],observed=m['delta'],
                  error=m['sigma'],mass_distance=2.,bound48=pf['flux_bound_ujy'])]
    x=[.42*(399/.42)**(i/179.) for i in range(180)]
    levels=[dict(mass_distance=h,bound48=pf['flux_bound_ujy']*(h/2.)**.75,
               bound46=pf['flux_bound_ujy']*(h/2.)**.75/math.sqrt(10.)) for h in x]
    assert sum(r['weight']!=0 for r in samples)==63
    assert abs(sum(r['weight']*r['flux'] for r in samples)-float(m['delta']))<1.e-7
    package(1,'Absolute ZTF r contrast and thermal limit',
       {'photometry.csv':samples,'comparison.csv':summary,'limits.csv':levels},
       {'photometry.csv':"Panel a. PSF measurements from the ZTF science images at IRSA. id is the file fraction of day, field is the ZTF field number (both identifiers). day is the exposure midpoint in days. flux and error give r-band flux density and measurement standard error in uJy. weight is dimensionless. Positive weights select the peak, negative weights select the reference and zero gives the other plotted exposures. Each field has zero net weight.",
        'comparison.csv':"Both panels. reference and peak give the field-matched r means for days [-40,15) and [40,52) in uJy. observed is peak minus reference and error gives its total standard deviation in uJy with nightly and continuum covariance. mass_distance is M times D_ls in solar masses times kpc for the marked lens. bound48 is the one-star upper limit in uJy at 1e48 erg/s. The geometry follows Cazzolla et al. (2026), doi 10.3390/universe12020030.",
        'limits.csv':"Panel b. The mass_distance column gives M times D_ls in solar masses times kpc, assuming the lens is in the host. bound48 and bound46 give point-lens upper limits on the r increase in uJy at source luminosities of 1e48 and 1e46 erg/s. Calculated from Equation 7 with the ZTF r response and no extinction."})

def color():
    pairs=select([r for r in read('color_pairs') if r['dataset']=='base'],
                 'field r_id g_id r_day g_day minutes weight r g value se')
    pair=read('paired')[0]
    red=next(r for r in read('color_screen') if r['host']=='0.4' and r['dataset']=='base')
    line=[dict(eta=pair['eta'],eta_dust=red['eta'],cap=pair['cap_23p9'],delta_g=pair['g'],
          delta_r=pair['r'],var_g=pair['var_g'],var_r=pair['var_r'],cov_rg=pair['cov_rg'],
          residual=pair['residual'],sigma=pair['sigma'])]
    assert len(pairs)==24
    assert abs(sum(float(r['weight'])*float(r['value']) for r in pairs)-float(pair['residual']))<1.e-7
    package(2,'Paired g and r photometry',
      {'pairs.csv':pairs,'color.csv':line},
      {'pairs.csv':"Panel a. The ZTF PSF measurements in each pair are in the same field and within one hour, without reuse. field is the ZTF field number. r_id and g_id identify the ZTF files. r_day and g_day give days. minutes is signed r time minus g time in minutes. weight is the signed, dimensionless pair weight. Columns r and g give flux densities in uJy. value is r minus eta times g and se is the measurement uncertainty of this combination, including nightly covariance, both in uJy. Horizontal lines are means using absolute weights within the reference (negative) or peak (positive) subset.",
       'color.csv':"Panel b. eta and eta_dust are dimensionless thermal slopes with Galactic E(B-V) of 0.0115 mag, without and with a host screen of E(B-V) 0.4 mag. cap is the half-width in uJy of the illustrated strip at 1e48 erg/s and 23.9 days, using Appendix B. delta_g and delta_r give the two weighted increases in uJy. The ellipse uses var_g, var_r and cov_rg in squared uJy, including the continuum. Its squared Mahalanobis radius is -2 ln(1-p) for p=0.68 and 0.95. residual equals delta_r minus eta times delta_g and sigma is its total standard error, both in uJy."})

def rise():
    records=read('forced',True)
    selected={}
    for row in read('contrasts'):selected.setdefault(row['band'],float(row['baseline_flux']))
    visits={r['visit']:r for r in read('visits')}
    dots=[]
    for r in records:
        band=r['band']
        if band not in ('r','g') or not 20.<float(r['t'])<51:continue
        y=U*float(r['value'])
        e=U*float(r['quoted_e'])
        dots.append(dict(id=r['id'],band=band,day=r['t'],flux=y,error=e,level=selected[band],
                         change=y-selected[band],display_error=e))
    a,b=visits['34'],visits['35']
    y=float(b['flux']); ref=float(a['flux']); e=float(b['error'])
    dots.append(dict(id='35',band='G',day=b['day'],flux=y,error=e,level=ref,
                     change=y-ref,display_error=math.hypot(e,float(a['error']))))
    curves=[]
    for name,key,target in [('density_smooth','unrelated','flare'),('density_smooth','pspl','point'),
                            ('importance_density','base','binary')]:
        for r in read(name):
            if r['name']==key:curves.append(dict(model=target,G=r['G'],density=r['pdf'],cdf=r['cdf']))
    assert len(curves)==868 and len(dots)>10 and abs(y-89.19)<.01
    package(3,'The rising Gaia visit and the predictions made without it',
       {'rise.csv':dots,'predictions.csv':curves},
       {'rise.csv':"Panel a. Derived from ZTF fixed-position photometry and Gaia DR4 source 1516661563350890752. id is a ZTF exposure identifier or a local Gaia visit identifier. band is g or r for ZTF and G for Gaia. day is in days. flux, error, level, change and display_error use uJy. error is the measurement error including the adopted Gaia floor for G. level is each ZTF band reference mean or the preceding Gaia visit. change is flux minus level. display_error gives the plotted error bar. The G difference includes both visit errors. The horizontal bracket runs between the g exposures on either side of the G visit.",
        'predictions.csv':"Panel b. Each model is evaluated on its own grid of absolute G flux density in uJy. flare denotes the free-onset model, point the refitted point lens and binary the narrower binary prior. density is predictive density per uJy, and cdf is dimensionless lower cumulative probability. Both transits of visit 35 were withheld. The vertical line is the absolute Gaia G flux in rise.csv. Endpoints need not cover the tails. The analytic scores in Table 1 use the observation directly."})

def gap():
    trace=read('profile_window')
    sample=read('gap_example')[0]
    ref=read('binary_profiles',True)[0]
    region=select([sample],'left right t_peak peak_r_excess largest_epoch_excess')
    profile=select([ref],'s q u0 alpha rho tE t0 spectral_index')
    disks=[dict(model='gap',upper=sample['allowed_flux_v300'],fitted=float(ref['src_r'])*U)]
    for key in ('table_binary','table_finite'):
        r=next(r for r in read('reported_disks') if r['stage']=='train' and r['name']==key)
        disks.append(dict(model=key,upper=r['maxFlux1e48'],fitted=r['flux50']))
    assert len(disks)==3 and sum(int(r['ztf']) for r in trace)>0
    assert not any(float(sample['left'])<float(r['day'])<float(sample['right']) and int(r['ztf']) for r in trace)
    package(4,'A possible unsampled peak and the compact flux needed by lens fits',
       {'model.csv':trace,'gap.csv':region,'geometry.csv':profile,'sources.csv':disks},
       {'model.csv':"Panel a. All fluxes in this panel are calculated. day gives days and r_excess gives the modeled r increase in uJy. ztf is 1 at ZTF exposure times and 0 on the remaining grid. A 1 marks a model evaluation at the exposure midpoint regardless of observed band.",
        'gap.csv':"Panel a. left, right and t_peak give the two adjacent ZTF times and the selected model peak time in days. peak_r_excess and largest_epoch_excess give model increases in uJy at the peak and the largest value at any ZTF epoch.",
        'geometry.csv':"Panel a. A selected trajectory optimized including Gaia using VBMicrolensing. s, u0 and rho are separation, signed impact parameter and uniform source radius in total-mass Einstein units. q is the smaller-to-larger mass ratio. alpha is the trajectory angle in radians in the VBMicrolensing convention. tE is the Einstein time in days, and t0 is closest approach to the barycenter in days from GW190521. spectral_index is the dimensionless frequency exponent of the flux density. The model is an example, with no assigned frequency.",
        'sources.csv':"Panel b. model identifies the example in panel a (gap), or the binary (table_binary) or finite single lens (table_finite) of Cazzolla et al. (2026), doi 10.3390/universe12020030. upper and fitted give unlensed compact r flux densities in uJy. upper is the thermal bound at 1e48 erg/s for that source radius. fitted is the fitted compact flux of the example or the training median for the tabulated geometry. The first row uses a host speed of 300 km/s and the others assume a 20 kpc separation. See Appendix C for a separate bound on lensed excess over a range of binary parameters."})

def main():
    OUT.mkdir(exist_ok=True)
    flux();color();rise();gap()
    table1=select(read('forecasts'),'name label median q16 q84 tail dlog t4 color')
    (OUT/'tab1.txt').write_text(table(table1,'\t'),encoding='ascii')
    (OUT/'ReadMe.txt').write_text("""GW190521 and ZTF19abanrhr. Figure data for the working draft.

fig1.zip through fig4.zip each contain their own ReadMe.txt and the numerical
data for the two panels of the corresponding figure.

tab1.txt is Table 1 before typesetting, with tab-separated ASCII columns.
Read with a tab-delimited text reader. The name column is the model code
and label is the displayed model name. The code 'unrelated' denotes a flare
with free onset. This name carries no classification of the actual flare.
Forecasts withhold both transits of the Gaia visit near day +31.66.

median, q16 and q84 are predictive flux density quantiles (50th, 16th, 84th)
in microjanskys for the Gaia G band, including measurement uncertainty.
tail is dimensionless lower cumulative probability at the measured flux.
dlog, t4 and color are natural-log predictive density differences. Positive
values favor the free-onset flare over this row. dlog uses the nominal error,
t4 replaces the final conditional error with Student t with four degrees of
freedom and the same scale, and color allows an independent transient G
scale uniform on [0.5,1.5]. These diagnostics are conditional on the other
observations and the model choices. They are not odds for a GW association.
""",encoding='ascii')

if __name__=='__main__':main()
