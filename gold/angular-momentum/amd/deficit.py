import numpy as np
# JPL approximate J2000 mean elements, table 1. DE440 system GM.
GM=np.array([22031.868551,324858.592,398600.435507+4902.800118,42828.375816,126712764.1,37940584.8418,5794556.4,6836527.10058])
a=np.array([.38709927,.72333566,1.00000261,1.52371034,5.202887,9.53667594,19.18916464,30.06992276])
e=np.array([.20563593,.00677672,.01671123,.09339410,.04838624,.05386179,.04725744,.00859048])
i,O=np.deg2rad([[7.00497902,3.39467605,-.00001531,1.84969142,1.30439695,2.48599187,.77263783,1.77004347],[48.33076593,76.67984255,0,49.55953891,100.47390909,113.66242448,74.01692503,131.78422574]])
poles=np.c_[np.sin(i)*np.sin(O),-np.sin(i)*np.cos(O),np.cos(i)]
def solar(s):
    w=GM[s]*np.sqrt(a[s]);h=w*np.sqrt(1-e[s]**2)
    return 1-h.sum()/w.sum(),1-np.linalg.norm(h@poles[s])/w.sum()
def amd(w,u,e,g,angle=0):
    h=w*np.sqrt(1-e*e);k=u*np.sqrt(1-g*g)
    return 1-np.hypot(h+k*np.cos(np.deg2rad(angle)),k*np.sin(np.deg2rad(angle)))/(w+u)
T=solar(slice(4,6))[1]
def group(x):return np.searchsorted([T,.005,.03],x)
if __name__=='__main__':
    for s in [slice(4,6),slice(4,8),slice(0,8)]:print(s,solar(s))
    I=np.rad2deg(np.arccos(poles[4]@poles[5]))
    print(I,amd(np.sqrt(5.204),.2994*np.sqrt(9.583),.0489,.0565,1.25))
    assert abs(amd(*(GM[4:6]*np.sqrt(a[4:6])),*e[4:6],I)-T)<1e-12
