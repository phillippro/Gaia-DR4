"""Plot the archived diagnostic. No parameters here enter the reduction."""
import json
from pathlib import Path
import argparse
import numpy as np
from scipy.ndimage import gaussian_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
from matplotlib.lines import Line2D

SOURCE=Path(__file__).resolve().parents[1]/'work/sphere/classical'
TEAL='#006965'
NAVY='#132f43'


def make(target):
    report=json.loads((SOURCE/'check.json').read_text())
    with np.load(SOURCE/'sky.npz') as f:
        a=gaussian_filter(f['image'],1.)
        grid=float(f['grid_mas'])
    p=report['results']['all']
    xc,yc=p['east_mas'],p['north_mas']
    pa0=np.deg2rad(41.3)
    old=(535*np.sin(pa0),535*np.cos(pa0))
    y,x=np.indices(a.shape)
    r=grid*np.hypot(y-a.shape[0]//2,x-a.shape[1]//2)
    peak=a[(r>470)&(r<600)].max()
    np.testing.assert_allclose(peak,p['peak'])
    a/=peak
    half=len(a)*grid/2
    fig,axes=plt.subplots(1,2,figsize=(10,6.25))
    fig.subplots_adjust(left=.085,right=.98,top=.81,bottom=.22,wspace=.245)
    fig.text(.055,.94,'HD 4113 C in the July 2016 SPHERE H2 images',fontsize=18,color=NAVY,weight='semibold')
    fig.text(.056,.888,'Classical angular differential imaging   /   64 integrations   /   28 calibration stars in 47 Tuc',
             color=TEAL,fontsize=11)
    ax,zoom=axes
    for aa,label in zip(axes,['Search at all position angles','Location of the strongest peak']):
        aa.set_title(label,fontsize=12,loc='left',color=NAVY,pad=9)
        aa.set_xlabel('East offset (mas)',fontsize=10,color=NAVY)
        aa.set_ylabel('North offset (mas)',fontsize=10,color=NAVY)
        aa.tick_params(labelsize=9,colors=NAVY)
        aa.set_facecolor('#17142b')
        aa.imshow(np.where((r>390)&(r<663),a,np.nan),origin='lower',extent=[-half,half,-half,half],
                  cmap='magma',interpolation='bilinear',vmin=-.32,vmax=1.)
    ax.set(xlim=(660,-660),ylim=(-660,660),xticks=[-600,-300,0,300,600],yticks=[-600,-300,0,300,600])
    for radius in (470,600):
        ax.add_patch(Circle((0,0),radius,edgecolor='white',lw=.85,fill=False,alpha=.75,ls='--'))
    ax.text(0,-4,'A',ha='center',va='center',color='white',fontsize=13)
    ax.add_patch(Rectangle((260,335),165,165,fill=False,edgecolor='#4bffff',lw=1.4))
    zoom.set(xlim=(425,260),ylim=(335,500),xticks=[280,320,360,400],yticks=[340,380,420,460,500])
    zoom.scatter(xc,yc,s=130,facecolors='none',edgecolors='white',linewidths=1.8)
    zoom.scatter(*old,s=140,marker='+',color='#4bffff',linewidths=1.8)
    specs=dict(fontsize=10.5,ha='center',va='center',weight='semibold')
    for label,pt,loc,color in [
        ('Classical ADI  %.2f°'%p['pa_deg'],(xc,yc),(331,481),'white'),
        ('Published  41.30°',old,(361,354),'#4bffff')]:
        zoom.annotate(label,xy=pt,xytext=loc,color=color,**specs,
                      bbox=dict(boxstyle='round,pad=.3',fc='#16132a',ec='none',alpha=.88),
                      arrowprops=dict(arrowstyle='-',lw=1.4,color=color,shrinkB=10))
    fig.text(.056,.095,'Dashed circles enclose the 470–600 mas search region. Both images show the same smoothed residuals.',fontsize=10,color=NAVY)
    fig.text(.056,.05,'East is left. The white circle is a position marker. The comparison uses the same exposures as Cheetham et al. (2018).',
             fontsize=9.6,color=NAVY)
    fig.savefig(target,dpi=175,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('angle_check.png'))
    make(p.parse_args().output)
