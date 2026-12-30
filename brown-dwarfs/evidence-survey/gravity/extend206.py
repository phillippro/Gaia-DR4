"""Additional HD 206893 dates in the already frozen phase-3 catalogue.

Extract and verify recipe metadata only. B visits cover the earlier 2019
baseline and dense 2024 observations. c visits include the principal
offsets of the 2021-22 measurements and the extra simultaneous field.
Keep only pointings with a stellar reference on each side. 59504 includes
the start of the same sequence minutes before midnight (OB 3183246).
"""
from more_recipe import *
import hashlib,re
def span(first,last,step=1):return list(range(first,last+1,step))
sequences={
 'h206':{
    '58681':(span(1,9,2),span(0,10,2)),
    '58708':(span(12,20,2),span(11,21,2)),
    '60462':([206,208,210],[205,207,209,211]),
    '60491':([238,240,242],[237,239,241,243]),
    '60428':([195,197,199],[194,196,198,200]),
    '60461':([202],[201,203]),
    '60485':([230,232,234],[229,231,233,235]),
    '60509':([257,259,260,262],[256,258,261,263]),
    '60515':([265,267,269],[264,266,268,270]),
    '60516':([272,274,276],[271,273,275,277])},
 'j206':{
    '59721':([126,128,130],[125,127,129,131]),
    '59485':([73,76,79,82,85,88,91,94,96,99],[72,75,78,81,84,87,90,93,95,98,100]),
    '59504':(span(102,122,2),span(101,123,2)),
    '60491':(span(245,253,2),span(244,254,2))}
}
def setup(seq):
    tags[seq]=list(sequences[seq])
    for night,(off,on) in sequences[seq].items():
        assert all(min(on)<k<max(on) for k in off)
        groups[seq+'_'+night]=(off,on,None)
def fetch(seq):
    entry={int(r['id']):r for r in csv.DictReader(open(D/'hd206_prefixes.csv'))}
    src.mkdir(exist_ok=True,parents=True)
    for n,(off,on) in sequences[seq].items():
        assert len({entry[i]['block'] for i in off+on})==1
        for i in sorted(off+on):
            r=entry[i]
            assert (i in off)==(float(r['separation'])>1.) and r['pol']=='COMBINED'
            size=int(r['bytes'])
            fn=src/(str(i)+'.fits')
            if not fn.exists():
                assert re.fullmatch('ADP[0-9T.:-]+',r['product'])
                tmp=fn.with_suffix('.part')
                subprocess.run(['curl','-fsSL','--connect-timeout','14','--max-time','110','--retry','3',
                       '--range','0-'+str(size-1),'https://dataportal.eso.org/dataPortal/file/'+r['product'],'-o',str(tmp)],check=True)
                assert tmp.stat().st_size==size and hashlib.sha256(tmp.read_bytes()).hexdigest()==r['sha256']
                tmp.rename(fn)
            assert fn.stat().st_size==size and hashlib.sha256(fn.read_bytes()).hexdigest()==r['sha256']
            print(seq,n,i,size,flush=True)
def main():
    for seq in sys.argv[2:]:
        if seq not in sequences:continue
        setup(seq)
        if sys.argv[1]=='headers':fetch(seq)
        if sys.argv[1] in ('plan','headers'):
            r,m=unpack(seq);print('planned',seq,len(r),len(m),flush=True)
        if '--metadata' in sys.argv or sys.argv[1]=='collect':collect(seq)
if __name__=='__main__':main()
