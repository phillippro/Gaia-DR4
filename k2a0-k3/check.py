from search import *
def summarize():
 d=pd.concat([pd.read_csv(f) for f in glob.glob('res/*.result')]).sort_values('deltaBIC',ascending=False)
 d['p_conservative']=d[['white_fap','fap']].max(axis=1)
 d['bonferroni']=np.minimum(1,d.p_conservative*len(d))
 d.to_csv('peaks.csv',index=False)
 print(len(d),d.strict.value_counts(),d.n.sum(),d[['converged','conv3']].sum())
 print(d[['source_id','n','P1','P2','jointP','amp_mas','deltaBIC','fap','white_fap','min_delete']].head(10).round(5).to_string(index=False))
if __name__=='__main__':summarize()
