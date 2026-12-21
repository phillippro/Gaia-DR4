from enrich import *
def read(k):
 return pd.concat([pd.read_csv(f) for f in glob.glob('ext/'+k+'*') if '.' not in f]).drop_duplicates()
def get(part):
 p='ext/c'+str(part[0])+'_'+str(part[-1]);z='('+','.join(map(str,part))+')'
 q=f"select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where source_id in {z}"
 if fetch('a',q,p):open(p+'.list','w').write('\n'.join(map(str,part)))
if __name__=='__main__':
 r=read('r');old=set(int(v) for f in glob.glob('ext/c*.list') for v in open(f))
 t=sorted((set(r.source_id)|set(r.source_id_secondary))-old)
 print(len(t),flush=True)
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(get,[t[i:i+280] for i in range(0,len(t),280)]))
