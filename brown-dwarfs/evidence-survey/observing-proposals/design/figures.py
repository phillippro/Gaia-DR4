"""Vector figures for three anonymous two-page science cases. Forecasts are labelled."""
from hd import *
from cd import K,P,g,norm
from robust import k2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as md
from matplotlib.patches import Ellipse
from datetime import datetime
ink,blue,amber,red,muted,light='#122f42','#007774','#c37818','#ac452e','#4a647a','#d9e6eb'
plt.rcParams.update({'font.size':9.1,'font.family':'DejaVu Sans','axes.edgecolor':'#7e989e',
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,
                     'xtick.labelsize':8,'ytick.labelsize':8,'axes.titlesize':10.4,'axes.titleweight':'bold',
                     'axes.titlelocation':'left','axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,
                     'axes.linewidth':.65,'legend.fontsize':8,'pdf.fonttype':42,'pdf.use14corefonts':False,
                     'axes.labelsize':8.7,'lines.solid_capstyle':'round'})
def ax(f,rec,title):
    a=f.add_axes(rec)
    a.set_title(title,loc='left',pad=9)
    a.set_axisbelow(True)
    a.tick_params(length=2.5,pad=4,width=.7)
    a.grid(axis='y',color=light,linewidth=.6)
    return a
def done(f,tag):
    f.savefig(S/(tag+'-fig.pdf'),metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    plt.close(f)
def xy(rows,k):return np.array([float(r[k])for r in rows])
def when(rr):return np.array([datetime.fromisoformat(r['mid_utc'])for r in rr])
def dot(a,x,y,color,marker='o',size=39,z=4):
    a.scatter(x,y,marker=marker,s=size,edgecolors='white',linewidths=.8,color=color,zorder=z)
def compact(a,**k):
    return a.legend(borderaxespad=.15,handletextpad=.52,labelspacing=.44,handlelength=1.8,**k)
def cd_fig():
    fig=plt.figure(figsize=(7.04,5.92))
    a=ax(fig,[.115,.576,.858,.338],'a   |   A prediction for eight new nights in 2028')
    rows=[r for r in read(O/'cd_visits.csv') if r['plan']=='late']
    ts=xy(rows,'bjd_tdb')
    tt=md.date2num(when(rows))
    start=np.mean(ts-tt)
    t=np.linspace(tt[0]-4.,tt[-1]+4.,501)
    for r in rows:
        a.axvspan(md.date2num(date.fromisoformat(r['window_start'])),md.date2num(date.fromisoformat(r['window_end']))+1,
                  color='#edf4f5',linewidth=0.,zorder=-1)
    a.axhline(0,c=muted,lw=.7)
    a.plot(t,K*g(t+start),color=blue,lw=2,label='171.11 d orbit')
    a.plot(t,k2(t+start),color=amber,lw=1.55,ls='--',label='Two-orbit alternative')
    dot(a,tt,g(ts)*K,blue)
    for i,x in enumerate(tt):
        a.annotate(str(i+1),(x,g(ts[i])*K),xytext=(0,8 if i not in (0,1,3,6,7) else -15),ha='center',textcoords='offset points',fontsize=8,color=ink)
    a.set_xlim(t.min()-1,t.max()+1)
    a.set_ylim(-515,409);a.set_yticks([-400,-200,0,200,400])
    a.set_ylabel('Forecast velocity (m/s)')
    a.xaxis.set_major_locator(md.DayLocator(bymonthday=[1,15]))
    a.xaxis.set_major_formatter(md.DateFormatter('%d %b'))
    compact(a,loc='upper left')
    a=ax(fig,[.168,.115,.283,.314],'b   |   H-band fits')
    data=read(I/'models.csv')
    for j,lab in enumerate(['d50_s075','standard','ext_wide','published']):
        v=only(data,extraction=lab)
        col=[red,blue,muted,ink][j]
        a.errorbar(float(v['K_one']),j,xerr=float(v['sd_one']),fmt='o',ms=5.4,capsize=3,lw=1.5,c=col)
    a.set_yticks(range(4),['Line shape','Rigid','External','Published'])
    a.set_xticks([0,100,200,300,400]);a.set_xlim(-5,416)
    a.set_ylim(-.6,3.6);a.set_xlabel('Fitted amplitude (m/s)')
    a=ax(fig,[.585,.115,.388,.314],'c   |   K-band recovery')
    l=float(only(read(O/'cd_power.csv'),plan='late',model='constant',sigma_ms=100,K_ms='222.00')['lever'])
    s=np.linspace(65.,230.,180)
    for amp,color,ls in [(K,ink,'-'),(222.,blue,'--'),(120.,red,'-.')]:
        a.plot(s,norm.cdf(amp*l/s-norm.ppf(.99))*100,c=color,ls=ls,lw=1.8,label='%d m/s'%round(amp))
    a.set_xlim(65.,230.);a.set_ylim(0,104)
    a.set_ylabel('Recovery (%)');a.set_yticks([0,25,50,75,100]);a.set_xlabel('Error per visit (m/s)')
    compact(a,loc='lower left',fontsize=7.5)
    done(fig,'cd')
def pilot_fig():
    rows=[r for r in read(O/'hd_visits.csv')if r['plan']=='short']
    t=times(rows)
    fig=plt.figure(figsize=(7.04,5.96))
    a=ax(fig,[.116,.569,.848,.343],'a   |   Predicted offsets from the star, May to August 2027')
    for k,c,l in [('B',blue,'B'),('c',red,'c')]:
        x=xy(rows,k+'_east');y=xy(rows,k+'_north')
        a.plot(x,y,color=c,lw=1.6)
        dot(a,x,y,c,size=35)
        a.annotate(l,(x[0],y[0]),xytext=(12,-2),textcoords='offset points',fontsize=11,color=c,weight='bold')
    a.scatter(0,0,marker='*',s=125,color=ink)
    a.annotate('A  /  fringe tracker',(0,0),xytext=(-5,12),ha='left',textcoords='offset points',fontsize=8.7)
    a.plot([0,float(rows[0]['B_east'])],[0,float(rows[0]['B_north'])],color=muted,ls=':',lw=.95)
    a.plot([0,float(rows[0]['c_east'])],[0,float(rows[0]['c_north'])],color=muted,ls=':',lw=.95)
    a.text(-122,19,'230 mas',fontsize=8.5,ha='center',color=muted)
    a.text(-38,-33,'114 mas',fontsize=8.5,ha='center',color=muted)
    a.set_xlim(43,-266);a.set_ylim(-73,40);a.set_aspect('equal',adjustable='box')
    a.set_xlabel('East (mas)');a.set_ylabel('North (mas)')
    a.set_yticks([-60,-30,0,30])
    a=ax(fig,[.117,.108,.353,.295],'b   |   Motion of B relative to c')
    x=xy(rows,'B_east')-xy(rows,'c_east')
    y=xy(rows,'B_north')-xy(rows,'c_north')
    a.plot(t-t[0],x-x[0],color=blue,lw=1.8,label='East')
    a.plot(t-t[0],y-y[0],color=amber,lw=1.6,ls='--',label='North')
    dot(a,t-t[0],x-x[0],blue);dot(a,t-t[0],y-y[0],amber,'s')
    a.set_ylim(-13.,2.);a.set_ylabel('Change since May (mas)');a.set_xlabel('Elapsed days')
    a.set_xticks([0,35,70,105]);a.set_yticks([-12,-9,-6,-3,0])
    compact(a,loc='lower left')
    a=ax(fig,[.606,.108,.364,.295],'c   |   Predicted slopes')
    obs=[r for r in read(O/'hd_pilot.csv')if r['series']=='Bc']
    p=xy(obs,'mu_e');q=xy(obs,'mu_n')
    dot(a,p[1:],q[1:],amber,'s',32);dot(a,p[:1],q[:1],blue,'o',61)
    sig=float(obs[0]['sigma_slope_masyr'])
    a.add_patch(Ellipse((p[0],q[0]),2.*sig,2.*sig,facecolor=blue,alpha=.11))
    a.add_patch(Ellipse((p[0],q[0]),2.*sig,2.*sig,fill=False,edgecolor=blue,lw=1.1))
    a.text(-43.19,3.34,'Reference',fontsize=8.2,color=blue,weight='bold')
    a.text(-41.75,.76,'Alternatives',fontsize=8.1,color='#9b5808',weight='bold')
    a.set_xlim(-43.45,-39.02);a.set_ylim(.43,3.79)
    a.set_ylabel('North (mas/yr)');a.set_xlabel('East (mas/yr)')
    a.set_xticks([-43,-42,-41,-40]);a.set_yticks([1,2,3])
    done(fig,'pilot')
def monitor_fig():
    rr=read(O/'hd_visits.csv')[4:]
    t=times(rr)
    sv,R,U,s=projector(t)
    fig=plt.figure(figsize=(7.04,5.96))
    a=ax(fig,[.116,.592,.85,.314],'a   |   A two-season test at a fixed trial period of 277.59 days')
    x=t-t[0];u=np.arange(-7,x.max()+10,.5)
    a.axvspan(x[5]+6,x[6]-6,color='#edf4f5',lw=0)
    a.plot(u,ref_wobble(.4)*np.cos(2*np.pi*u/period+.7),color=muted,lw=1.8,ls='--',label='Example signal')
    a.axhline(0,color=muted,lw=.6)
    y=ref_wobble(.4)*np.cos(2*np.pi*x/period+.7)
    a.vlines(x,0,R@y,color=blue,lw=1.5);dot(a,x,R@y,blue)
    a.plot([],[],'o',color=blue,ms=4.8,label='After a quadratic fit')
    a.set_xlim(-14,564);a.set_ylim(-204,210)
    a.set_yticks([-150,-75,0,75,150]);a.set_ylabel('Displacement (µas)')
    a.set_xticks(x[[0,2,4,5,6,8,10,11]],['May 2028','Jul','Sep','Nov','May 2029','Jul','Sep','Nov'])
    a.text((x[5]+x[6])/2,-177,'Seasonal gap',color=muted,fontsize=8,ha='center')
    compact(a,loc='upper center',ncol=2)
    a=ax(fig,[.115,.115,.356,.336],'b   |   Historical precision')
    obs=read(I/'published_positions.csv')
    for key,col,marker in [('B',blue,'o'),('c',amber,'s')]:
        d=[r for r in obs if r['body']==key]
        x=2019.+(xy(d,'mjd')-58484)/365.25
        s=(xy(d,'err_e')**2+xy(d,'err_n')**2)**.5*1000./2**.5
        dot(a,x,s,col,marker,size=29)
        a.plot([],[],marker=marker,ls='none',c=col,label=key+' relative to A',ms=5.)
    a.axhline(60,color=blue,lw=.95,ls='--');a.axhline(100,color=amber,lw=.95,ls=':')
    a.set_xticks([2019,2021,2023,2025])
    a.set_xlim(2019,2025.85);a.set_ylim(0.,282.)
    a.set_yticks([0,60,120,180,240]);a.set_ylabel('Formal RMS error (µas)');a.set_xlabel('Year of GRAVITY data')
    compact(a,loc='upper right',fontsize=7.4)
    a=ax(fig,[.606,.115,.365,.336],'c   |   Edge-on recovery')
    for name,color,ls,lab in [('paired',blue,'-','B relative to A'),('paired',amber,'--','B relative to c')]:
        dof,Sig,W=scale(t,'quad','edge')
        noise=np.linspace(30.,140.,111)
        err=noise if color==blue else np.hypot(noise,100.)
        y=ncx2.sf(chi2.isf(.01,dof),dof,Sig*(ref_wobble(.4)/err[:,None])**2)@W
        a.plot(noise,y*100,color=color,lw=1.9,ls=ls,label=lab)
        j=np.argmin(abs(noise-60))
        dot(a,noise[j],y[j]*100,color,size=41)
    a.set_xlabel('Error on B per axis (µas)');a.set_ylabel('Recovery (%)')
    a.set_xlim(28,141);a.set_yticks([0,25,50,75,100]);a.set_ylim(0.,104)
    compact(a,loc='upper right',fontsize=7.3)
    done(fig,'monitor')
if __name__=='__main__':
    cd_fig();pilot_fig();monitor_fig()
