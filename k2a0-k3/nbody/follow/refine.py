from integrate import *
s=pd.read_csv('stability_100k.csv')
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(work,[(Path('init/'+i+'.txt'),.25,100000) for i in s.query('flag==0 and energy>=.001').id]))
