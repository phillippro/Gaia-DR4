exec(open('fit.py').read().split('def test')[0])
B=A[:,:5];D=np.c_[B,orb(np.deg2rad(320.68162183))]
m,u,a,q,h=.982008816,-.0515617012,1.429896,.000458685261,.316446217
U=np.array([np.cos(u),np.sin(u)]);V=np.array([np.cos(a),np.sin(a)])
C=np.hypot(.0845,q)*np.outer(U,V)+q*np.outer([-U[1],U[0]],[-V[1],V[0]])
T=B.copy();T[:,4]+=orb(m)@C.ravel()
f=pd.DataFrame(dict(transit_id=d.transit_id.to_numpy()[ix],ccd_index=j,year=t+2017.5,AL_mas=y,error_mas=err,M0=y-B@fit(B)[2],M1=y-D@fit(D)[2],Timing=y-T@ls(T,h)[1]))
f.sort_values('year').to_csv('residuals.csv',index=False)
