"""Join the two previously verified HST samples with exactly one Gaia data set."""
import ctypes as ct
import hashlib
import json
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

DIR = Path(__file__).resolve().parent
PARENT = DIR.parent/'refit'
sys.path.insert(0,str(PARENT))
from fitter import ARRAY, I, D, masses, scale, YEAR, TARGET, hc2
from simulate import Injection, groups, displacement

BENCH = .179275
WIDTH, AMP, VAR, LL, NIT, SECOND = 34,slice(21,25),slice(25,31),31,32,33
KEEP = 8
SEED = 1620270101
MODELS = {
    'joint': {},
    'independent': {'shared':False},
    'drift': {'drift':True},
    'rho50': {'rho':.5},
    'clean': {'clean':True},
    'combined': {'drift':True,'rho':.5},
}
NAMES = ('P_yr','ecc','tp_rel','q','east','north','pm_e','pm_n','plx',
         'X_e','Y_e','X_n','Y_n','F814W_e','F814W_n','F606W_e','F606W_n',
         'F814W_de','F814W_dn','F606W_de','F606W_dn')
SIGMAS = ('gaia_A','gaia_B','gaia_shared','F814W','F606W','hst_shared')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@lru_cache(None)
def lib():
    x = ct.CDLL(str(DIR/'joint.so'))
    head = [I,I,ARRAY,I,I,D]
    x.evaluate.argtypes = head+[ARRAY,ARRAY,ARRAY,I,D,ARRAY]
    x.evaluate.restype = I
    x.survey.argtypes = head+[I,ARRAY,ARRAY,I,D,ARRAY,ARRAY,ARRAY,I,ARRAY,ct.POINTER(I)]
    x.survey.restype = I
    return x


def join(root=PARENT/'work', clean=False, drift=False, shared=True, rho=0., omit=()):
    files = [root/(('clean' if clean else 'joint')+'.npz'), root/'f606.npz']
    a,b = [dict(np.load(p,allow_pickle=False)) for p in files]
    if (str(a['band']),str(b['band']))!=('F814W','F606W'):
        raise ValueError('Incorrect HST filters')
    ng,nb = [int(np.sum(t['rows'][:,0]!=2)) for t in (a,b)]
    if (ng,nb)!=((106 if clean else 155),155):
        raise ValueError('Incorrect number of Gaia rows')
    if not clean:
        for key in ('rows','block','y'):
            np.testing.assert_array_equal(a[key][:ng],b[key][:ng])
        np.testing.assert_array_equal(a['raw'][a['raw'][:,0]<ng],b['raw'][b['raw'][:,0]<ng])
    visits = [i for i in range(12) if i not in omit]
    if not visits or len(visits)+len(omit)!=12:
        raise ValueError('Invalid omitted visits')
    gaia_blocks = a['block'][:ng]
    rows,vals = list(a['rows'][:ng]),list(a['y'][:ng])
    raw = list(a['raw'][a['raw'][:,0]<ng])
    for i in visits:
        for t,start,n in ((a,ng,2),(b,nb,1)):
            for j in (start+2*i,start+2*i+1):
                row = t['rows'][j].copy()
                if row[0]!=2 or t['block'][j]!=t['block'][start]+i:
                    raise ValueError('HST visit numbering')
                pos = len(rows)
                row[1] = pos+(1 if (j-start)%2==0 else -1)
                rr = t['raw'][t['raw'][:,0]==j].copy()
                if len(rr)!=n or abs(rr[:,4].sum())>1e-8:
                    raise ValueError('HST exposure count or centring')
                rr[:,0] = pos
                rows.append(row)
                vals.append(t['y'][j])
                raw.extend(rr)
    rows = np.array(rows,order='C')
    # The original engine expects consecutive east/north rows on input.
    # Cross-filter precision links the same coordinate across filters.
    peer = rows[:,1].astype(int)
    peer[ng:] = ng+(np.arange(len(rows)-ng)^2)
    block = np.r_[gaia_blocks,1+gaia_blocks.max()+np.repeat(np.arange(len(visits)),4)]
    starts = np.zeros((2,WIDTH))
    starts[0,:15] = a['solution'][:15]
    starts[0,15:17] = b['solution'][13:15]
    starts[0,VAR] = [*a['solution'][21:23],a['solution'][24],a['solution'][23],
                     b['solution'][23],.01 if shared else 0.]
    starts[1,:15] = a['start'][:15]
    starts[1,15:17] = b['start'][13:15]
    starts[1,VAR] = [1.5,1.5,.3,1.4,1.4,.1 if shared else 0.]
    return dict(rows=rows,y=np.array(vals),raw=np.array(raw),ng=ng,peer=peer,block=block,
                visits=visits,np=17+4*int(drift),drift=drift,shared=shared,rho=rho,
                clean=clean,starts=starts,span=YEAR*np.ptp(rows[:,2]),
                sha={f.name:digest(f) for f in files})


def head(d):
    n = len(d['y'])
    if d['rows'].shape!=(n,11) or not 0<d['ng']<n<=256:
        raise ValueError('Data dimensions')
    return n,d['ng'],d['rows'],int(d['drift']),int(d['shared']),float(d['rho'])


def wave(d,h,period=TARGET):
    if h not in (0,1) or not period>0:
        raise ValueError('Host or period')
    typ,_,t,u,v = d['rows'][:,:5].T
    sign = np.where(typ==2,2*h-1,typ==h)
    angle = 2*np.pi*YEAR*t/period
    c,s = sign*np.cos(angle),sign*np.sin(angle)
    return np.column_stack([u*c,u*s,v*c,v*s])


def evaluate(d,state=None,y=None,design=None,tol=1e-9):
    p = np.array(d['starts'][0] if state is None else state,dtype=float,order='C',copy=True)
    if p.shape!=(WIDTH,) or not np.isfinite(p).all() or min(p[VAR])<0:
        raise ValueError('Invalid parameters')
    vals = np.ascontiguousarray(d['y'] if y is None else y,dtype=float)
    if vals.shape!=d['y'].shape or not np.isfinite(vals).all():
        raise ValueError('Observation vector')
    n = len(vals)
    x = np.zeros((n,4)) if design is None else np.ascontiguousarray(design,dtype=float)
    if x.shape!=(n,4) or not np.isfinite(x).all():
        raise ValueError('Signal design')
    out = np.empty(n*(4+d['np'])+6)
    if lib().evaluate(*head(d),vals,p,x,int(design is not None),tol,out):
        raise RuntimeError('Likelihood fit failed')
    return p,out[:-6].reshape(n,-1),out[-6:]


def initialise(d):
    trials = [evaluate(d,x) for x in d['starts']]
    s,diag,_ = max(trials,key=lambda t:t[0][LL])
    d['solution'] = d['starts'][0] = s
    d['diag'] = diag
    linked = d['rows'].copy()
    linked[:,1] = d['peer']
    d['hc2'],d['leverage'] = hc2(dict(d,rows=linked),diag)
    return d


def survey(d,y,keep=KEEP,screen=False,starts=None):
    y = np.ascontiguousarray(np.atleast_2d(y),dtype=float)
    starts = np.ascontiguousarray(d['starts'] if starts is None else starts,dtype=float)
    n = y.shape[0]
    if (n<1 or y.shape!=(n,len(d['y'])) or starts.shape!=(2,WIDTH)
            or not np.isfinite(y).all() or not np.isfinite(starts).all() or keep<0):
        raise ValueError('Invalid survey inputs')
    size = 1+int(np.ceil(5*d['span']*(.1-1/400))) if screen else 0
    scores = np.empty((n,2,size))
    states = np.zeros((n,4,WIDTH))
    peaks = np.full((n,2,keep,4),np.nan)
    audit = np.zeros((n,5))
    failed = I(-1)
    err = lib().survey(*head(d),n,y,starts,keep,TARGET,states,peaks,audit,size,scores,ct.byref(failed))
    if err or not np.isfinite(states).all():
        raise RuntimeError(f'Invalid fit at draw {failed.value}')
    if keep and keep<=16 and not np.isfinite(peaks).all():
        raise ValueError('Incomplete peak list')
    result = dict(states=states,peaks=peaks,audit=audit)
    if screen:
        result.update(screen=scores,frequency=np.linspace(1/400,.1,size))
    return result


def noise(d,law,stage,part,count):
    # One sign per complete HST visit. Grouped Gaia signs follow the pilot.
    typ = d['rows'][:,0].astype(int)
    ng = d['ng']
    if law=='measured':
        return np.tile(d['y'],(count,1)),np.ones((count,len(typ)))
    if law not in ('grouped','mixture','visit'):
        raise ValueError(law)
    stream = {'grouped':1,'mixture':2,'visit':3}[law]
    rng = np.random.default_rng([SEED,stage,part,stream])
    ids = groups(d,law=='grouped')
    signs = rng.choice([-1.,1.],size=(count,ids.max()+1))[:,ids]
    if law=='mixture':
        v = d['solution'][VAR]
        g = typ[:ng]
        err = d['rows'][:,5]
        bad = rng.random((count,ng))<.05
        dev = rng.normal(size=(count,ng))*np.sqrt(err[:ng]**2+v[g]+900*bad)
        blocks = d['block'][:ng]
        dev += np.sqrt(v[2])*rng.normal(size=(count,blocks.max()+1))[:,blocks]
        shape = (count,len(d['visits']),2,2)
        hbad = rng.random(shape[:-1]+(1,))<.05
        formal = err[ng:].reshape(-1,2,2)
        # The reported-error correlation and the fitted common variance
        # are distinct terms. Both axes have independent common offsets.
        hst = rng.normal(size=shape)*np.sqrt(v[3:5,None]+9*hbad)
        hst += np.sqrt(1-d['rho'])*formal*rng.normal(size=shape)
        hst += np.sqrt(d['rho'])*formal*rng.normal(size=hbad.shape[:2]+(1,2))
        hst += np.sqrt(v[5])*rng.normal(size=hbad.shape[:2]+(1,2))
        residual = np.column_stack((dev,hst.reshape(count,-1)))
    else:
        residual = signs*d['hc2']
    return d['y']-d['diag'][:,0]+residual,signs


def geometry(stage,part,count):
    rng = np.random.default_rng([SEED,stage,part,0])
    return np.column_stack((rng.uniform(0,2*np.pi,(count,2)),rng.uniform(-1,1,count),
                            rng.uniform(0,2*np.pi,count)))


def describe(d,state):
    return dict(parameters=dict(zip(NAMES[:d['np']],state[:d['np']])),
                noise_mas=dict(zip(SIGMAS,np.sqrt(state[VAR]))),
                mass_mj=masses(state).tolist(),alpha_mas=(BENCH*scale(state,TARGET)).tolist(),
                wave=state[AMP].tolist(),log_likelihood=state[LL])


def observed(d,keep=KEEP):
    result = survey(d,d['y'],keep=keep)
    s = result['states'][0]
    h,ix = result['audit'][0,:2].astype(int)
    p = result['peaks'][0,h,ix]
    out = dict(null=describe(d,s[0]),A=describe(d,s[1]),B=describe(d,s[2]),
               winner=describe(d,s[3]),fixed=(2*(s[1:3,LL]-s[0,LL])).tolist(),
               peak_host='AB'[h],peak_days=p[0],peak_gain=p[2],
               span_days=d['span'],n_gaia=d['ng'],n_visits=len(d['visits']),
               n_raw=int(len(d['raw'])-3*len(d['visits'])),
               input_sha=d['sha'],max_leverage=d['leverage'].max(),
               hst_inliers=d['diag'][d['ng']::2,3].reshape(-1,2).tolist())
    np.testing.assert_allclose(s[0,LL],d['solution'][LL],atol=1e-6,rtol=0)
    return out


if __name__=='__main__':
    for name,kwargs in MODELS.items():
        d = initialise(join(**kwargs))
        o = observed(d)
        print(name,o['fixed'],o['peak_host'],o['peak_days'],o['peak_gain'],flush=True)
        print(o['null'],flush=True)
        for law in ('grouped','mixture'):
            y,signs = noise(d,law,61,0,6)
            for h in range(2):
                z = Injection(d,geometry(61,0,6),signs,h,TARGET).add(y,BENCH)
                a = survey(d,z)
                assert (a['states'][:,1:4,LL]>=a['states'][:,0:1,LL]-1e-8).all()
    print('Model and two-host injection smoke tests passed')
