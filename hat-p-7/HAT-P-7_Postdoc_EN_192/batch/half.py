from screen import *
if __name__=='__main__':
 os.makedirs('half',exist_ok=True)
 with mp.Pool(3) as pool:
  a=pool.map(run,[(j,.0625,'half') for j in range(192)],chunksize=1)
 pd.DataFrame(a,columns='j id phase B trigger t0 drift sec'.split()).to_csv('half/screen.csv',index=False)
