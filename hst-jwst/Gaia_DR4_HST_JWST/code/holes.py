from run import *
def missing(arg):
 k,l,u=arg
 p=f'{k}/{l}_{u}'
 if os.path.exists(p):return []
 if os.path.exists(p+'.split'):
  mid=(l+u)//2
  return missing((k,l,mid))+missing((k,mid,u))
 return [arg]
if __name__=='__main__':
 for k in 'ahj':
  o=[v for b in tasks(k) for v in missing(b)]
  print(k,len(o),o[:6])
