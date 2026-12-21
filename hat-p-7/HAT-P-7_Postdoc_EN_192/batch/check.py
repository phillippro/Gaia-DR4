from tidal import *
if __name__=='__main__':
 ids=list(map(int,sys.argv[2:]))
 batch(sys.argv[1],.125,[(j,0) for j in ids],min(4,len(ids)))
