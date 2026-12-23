from fetch import get,concurrent,targets
def jobs():
 for tic,(sid,ra,dec) in targets.items():
    for name,cat in [('4xmm','IX/63'),('erass','J/A+A/682/A34'),('rosat','J/A+A/588/A103'),('sxps','IX/58')]:
        pars={'-source':cat,'-c':f'{ra} {dec}','-c.rs':'30','-out.all':'1','-out.add':'_r','-sort':'_r','-out.max':'20'}
        yield f'{tic}_{name}.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',pars
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(5) as pool:list(pool.map(get,jobs()))
