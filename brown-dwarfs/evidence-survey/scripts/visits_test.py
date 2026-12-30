"""Independent simulation set for the date-selection comparison."""
import recovery as r
import sys
i=int(sys.argv[1])
r.SCHEDULES=[('current',None,None,'two'),('dense100',.1,100.,'one'),('pair100',.1,100.,'two')]+[
    (name,.1,100.,name) for name in ['w6_1','w6_2','w9_2','w12_2','w12_3','w16_3']]+[
    ('w12_3_sky',.1,None,'w12_3'),('w12_3_rv',None,100.,'w12_3'),('w12_3_coarse',.30,300.,'w12_3')]
r.PERIODS=r.np.array([20.,50.,100.,171.4,277.59,500.,900.])
r.MASSES=r.np.array([.20,.40,.60,1.,1.5,2.,3.])
r.run(r.IDS[i],N=8192,n=640,prefix='design_',seed=312900)

