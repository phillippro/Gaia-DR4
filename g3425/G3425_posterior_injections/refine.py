from pathlib import Path
import sys
src=Path(sys.argv.pop(1)).resolve()
s=src.read_text().replace('Path(__file__).resolve().parent','Path(srcfile).resolve().parent')
s=s.replace("for ik,kind in enumerate(['moving','wild']):","for ik,kind in [(1,'wild')]:").replace('  N=6000','  if sp>60:continue\n  N=30000').replace('sc=stat(draws(3+i)+sig(sp,ix))','sc=stat(noise(np.random.default_rng(99173+i),kind)+sig(sp,ix))').replace("pdroot/'limits.csv'","pdroot/'refined.csv'").split("pd.DataFrame(calrows,columns=")[0]
exec(s,{'srcfile':str(src),'__name__':'__main__'})
