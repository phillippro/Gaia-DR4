from estimate import *
if __name__=='__main__':
    keep=z['solar'];A=z['base'][keep];y=z['y'][keep]
    v=[]
    for i,label in enumerate(('nominal','move','omit')):
        m=z['names'][keep]=='141399'
        use=~m if i==2 else np.ones_like(m)
        b=y.copy()
        if i==1:b[m]=6
        r=posterior(A[use],b[use],seed=764+i,steps=2200)
        w=r[:,:,18:]@z['basecdf'][0,4:,grid.searchsorted(T)]/r[:,:,1]
        v.append([label,*np.quantile(w,[.025,.5,.975])])
    print(v)
    pd.DataFrame(v,columns=['case','lo','median','hi']).to_csv('leverage.csv',index=False)
