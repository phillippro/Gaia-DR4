"""Optional audit of plots in Korzennik et al. (2000), arXiv:astro-ph/0003045.

python3 paired/afoe.py /path/to/astro-ph-0003045.pdf
Do not pass any of the Lick comparison marks into the scientific likelihood.
Use the plotted time scale as supplied, with an additional 2 m/s floor.
"""
import csv, hashlib, sys
from pathlib import Path
import fitz
import numpy as np
from scipy.optimize import least_squares

P = Path(__file__).resolve().parent
DIGEST = '1e4f38496ff6883d6bc30f6af47e2027ea615cdfbbde6fcdb01bd782bfc37cd9'

def parse(page, j):
    paths = [(q['type'],len(q['items']),*q['rect']) for q in page.get_drawings()]
    tx = sorted(a for _,n,a,b,c,d in paths if n==1 and abs(c-a)<.01 and 4<d-b<5 and b>350)
    ty = sorted((b for _,n,a,b,c,d in paths if n==1 and abs(a-120.529)<.02 and 6.9<c-a<7.1),reverse=True)
    txlab = [np.arange(400.,1601.,200.), np.arange(-1.,7.)*.2, np.arange(400.,1601.,200.)][j]
    tylab = [np.arange(-1000.,-399.,100.), np.arange(-400.,201.,200.), np.arange(-100.,101.,50.)][j]
    cx = np.polyfit(tx,txlab,1)
    cy = np.polyfit(ty,tylab,1)
    assert max(abs(np.polyval(cx,tx)-txlab))<(.0001 if j==1 else .09)
    assert max(abs(np.polyval(cy,ty)-tylab))<.06
    i = next(i for i,q in enumerate(paths) if q[:2]==('f',31) and paths[i+73][:2]==('f',31) and paths[i+74][:2]==('s',1))
    out=[]
    for m,mode in ((74,'f'),(14,'s')):
        marks,bars=paths[i:i+m], paths[i+m:i+2*m]
        for (tag,k,x0,y0,x1,y1),(s,n,a,b,c,d) in zip(marks,bars):
            assert tag==mode and k==31 and s=='s' and n==1 and a==c and d>b
            assert abs(a-(x0+x1)*.5)<.04 and abs((b+d)-(y0+y1))<.08
            out.append([np.polyval(cx,a),np.polyval(cy,(b+d)*.5),abs(cy[0])*(d-b)*.5])
        i+=2*m
    assert len(out)==88
    return np.array(out).T

def model(t,P,K,e,omega,t0,gamma):
    M=2*np.pi*(t-t0)/P
    E=M
    for _ in range(13):
        E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=np.arctan2(np.sqrt(1.-e*e)*np.sin(E),np.cos(E)-e)
    w=np.deg2rad(omega)
    return gamma+K*(np.cos(f+w)+e*np.cos(w))

def write(path,rows):
    with path.open('w',newline='') as g:
        w=csv.DictWriter(g,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def main(pdf):
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==DIGEST
    with fitz.open(str(pdf)) as doc:
        (t,v,s),(ph,vp,sp),(tr,res,sr)=[parse(doc[i+3],i) for i in range(3)]
    # The plot of the phase repeats the end points. Only its central copy checks Fig. 1.
    gamma=np.mean(v-vp)
    a=least_squares(lambda x:model(t,*x)-(v-res),[256.,257.,.70,195.,994.,gamma],x_scale='jac').x
    phase=(t-a[4])/a[0]-ph
    dr=(v-res)-model(t,*a)
    r=abs(res/s)
    keep=r<3.
    d=dict(nA=74,nLcheckOnly=14,mean_error_ms=s[:74].mean(),std_ms=v[:74].std(),
           max_time_diff_d=np.max(abs(t-tr)),max_figure2_velocity_diff_ms=max(abs((v-vp)-gamma)),
           max_error_difference_ms=max(np.ptp([s,sp,sr],axis=0)),max_phase_diff=max(abs(phase-np.rint(phase))),
           P_fit_d=a[0],K_fit_ms=a[1],e_fit=a[2],omega_fit_deg=a[3],T_fit=a[4]+2450000,
           gamma_fit_ms=a[5],rms_model_ms=np.mean(dr**2)**.5,max_model_diff_ms=max(abs(dr)),
           highest_standardized_resid=max(r),highest_index=np.argmax(r),n_over3=sum(~keep),
           rms_excl_one_ms=np.mean(np.delete(res,np.argmax(r))**2)**.5)
    print(d,flush=True)
    assert abs(d['std_ms']-129.1)<.1 and abs(d['mean_error_ms']-15.2)<.1
    assert d['max_time_diff_d']<.1 and d['max_error_difference_ms']<.14
    assert d['max_figure2_velocity_diff_ms']<.2 and d['max_phase_diff']<.001
    assert d['max_model_diff_ms']<2.0 and abs(a[0]-256.)<.7 and abs(a[2]-.7)<.02
    assert d['highest_index']<74
    write(P/'afoe_check.csv',[d])
    # Use only Fig. 1. Neither the phase nor the residual enters the velocity or quoted time.
    rows=[dict(key='hd89744',instrument='AFOE00',jd=f'{2450000+t[i]:.2f}',rv_ms=f'{v[i]:.2f}',
               sigma_ms=f'{np.hypot(s[i],2.):.3f}',plotted_sigma_ms=f'{s[i]:.3f}',
               omit_one=int(i==d['highest_index'])) for i in range(74)]
    write(P/'input'/'afoe.csv',rows)

if __name__=='__main__':
    main(Path(sys.argv[1]))

