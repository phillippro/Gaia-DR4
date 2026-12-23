from aipmore import *
def js(start,stop,step=4):
 for j in range(start,stop,step):
  sub=jobs()[j:min(j+step,stop)]
  yield ('b%03d'%j,sum([i[1] for i in sub],[]))
if __name__=='__main__':
 lo,hi,step,n=map(int,sys.argv[1:])
 with cf.ThreadPoolExecutor(n) as p:list(p.map(go,js(lo,hi,step)))
