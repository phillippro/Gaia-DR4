"""Offline host-level pilot. Preserve all identifiers as decimal strings."""
import csv, math, re, collections, json, hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
inp=root/'inputs'
out=root/'results'
out.mkdir(exist_ok=True)
def read(file):
    with (inp/(file+'.csv')).open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))
def write(file,rows):
    rows=list(rows)
    with (out/(file+'.csv')).open('w',encoding='utf-8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def norm(s):
    return re.sub(r'[^a-z0-9+]','',re.sub(r'\d+',lambda m:str(int(m[0])),s.lower()))
ps=read('ps')
gec=read('gec')
default={p['pl_name']:p for p in ps if p['default_flag']=='1'}
hosts={p['hostname'] for p in ps}
def valid(p,k):
    return bool(p[k]) and p[k+'lim']=='0'
L='pl_projobliq'
T='pl_trueobliq'
obs=[p for p in ps if valid(p,L) or valid(p,T)]
nea={p['hostname'] for p in obs}
with (inp/'tepcat.csv').open(newline='',encoding='utf-8-sig') as f:
    tep=[r for r in csv.reader(f) if len(r)==14 and r[4]=='y' and (r[5]!='-999' or r[8]!='-999')]
index=collections.defaultdict(set)
for p in ps:
    for field in ('pl_name','hostname'):
        index[norm(p[field])].add(p['hostname'])
def match(label):
    names=index[norm(label)]
    return next(iter(names)) if len(names)==1 else ''

# TEPCat system names sometimes omit the A component or use a Kepler alias.
alias={'HD_093963c':'HD 93963 A','XO-2':'XO-2 N','Kepler-013':'KOI-13',
       'Kepler-089d':'KOI-94','Kepler-420':'KOI-1257','Kepler-448':'KOI-12'}
for h in ('DS Tuc A','KELT-2 A','KELT-4 A','KELT-19 A','KELT-23 A','TOI-1259 A',
          'TOI-1937 A','TOI-2031 A','TOI-5293 A','WASP-77 A','WASP-85 A',
          'WASP-94 A','WASP-173 A','WASP-180 A'):
    for r in tep:
        if norm(r[0])==norm(h[:-2]):
            alias[r[0]]=h
assert set(alias.values())<=hosts
def th(r):
    return alias.get(r[0]) or match(r[0])
te_hosts={th(r) for r in tep}-{''}
parent=nea|te_hosts
te_rows=[]
for r in tep:
    h=th(r)
    te_rows.append(dict(label=r[0],host=h,match='alias' if r[0] in alias else ('name' if h else 'unresolved'),
                        source=r[13],reference=r[12]))
write('tepcat_links',te_rows)
planets=collections.defaultdict(set)
for p in obs:
    planets[p['hostname']].add(p['pl_name'])
for r in tep:
    h=th(r)
    if h and h not in nea:
        choices=[n for n,p in default.items() if p['hostname']==h and p['tran_flag']=='1']
        if len(choices)>1:
            choices=[n for n in choices if norm(n)==norm(r[0]) or (r[0]=='HD_093963c' and n=='HD 93963 A c')]
        assert len(choices)==1,(r[0],h,choices)
        planets[h].add(choices[0])
period={k:float(v['pl_orbper']) for k,v in default.items() if v['pl_orbper']}
for p in read('periods'):
    period[p['pl_name']]=float(p['pl_orbper'])
minp={h:min(period[n] for n in planets[h]) for h in parent}
ident={}
for p in ps:
    h=p['hostname']
    if h in parent and p['gaia_dr4_id']:
        assert p['gaia_dr4_id'].startswith('Gaia DR4 ')
        sid=p['gaia_dr4_id'].split()[-1]
        assert ident.setdefault(h,sid)==sid
missing=parent-set(ident)
gaia={p['source_id']:p for p in read("resolve")+read("resolve_extra")}
audit={}
for p in read("coords")+read("transits_missing"):
    h=p['hostname']
    if h not in missing: continue
    sid=p['gaia_dr3_id'].split()[-1]
    g=gaia[sid]
    dx=(float(g['ra'])-float(p['ra']))*3600*math.cos(math.radians(float(p['dec'])))
    dy=(float(g['dec'])-float(p['dec']))*3600
    dg=float(g['phot_g_mean_mag'])-float(p['sy_gaiamag'])
    # Raw separations without propagation, plus brightness and motion direction.
    pmx,pmy=float(p['sy_pmra'])/1000,float(p['sy_pmdec'])/1000
    along=(dx*pmx+dy*pmy)/(pmx**2+pmy**2)
    cross=abs(dx*pmy-dy*pmx)/math.hypot(pmx,pmy)
    assert math.hypot(dx,dy)<0.6 and abs(dg)<0.05 and cross<0.02 and 0<along<4,(h,dx,dy,dg,cross)
    audit[h]=dict(host=h,source_id=sid,sep_arcsec=round(math.hypot(dx,dy),5),
                  delta_G_mag=round(dg,5),perp_to_pm_arcsec=round(cross,5))
    ident[h]=sid
assert set(ident)==parent and len(set(ident.values()))==len(parent),(parent-set(ident))
write('id_checks',[audit[k] for k in sorted(audit)])
byid={v:k for k,v in ident.items()}
def label(h):
    return dict(host=h,source_id=ident[h],sample='NASA' if h in nea else 'TEPCat addition',
                obliquity_planets=' | '.join(sorted(planets[h])),shortest_obliquity_period_d=minp[h])
def is_outer(h,p):
    return float(p)>=100 and float(p)>=5*minp[h]
candidates=[]; ast=set()
nss=read('orbits')+read('orbits_supp')
for r in gec:
    sid=r['source_id']
    if sid not in byid:continue
    h=byid[sid]
    code=r['gaia_candidate_id'].split('-')[1]
    note='Transit entry only'
    if code!='TROI':
        a,=[a for a in nss if a['source_id']==sid and a['solution_type']==r['solution_type'].split(';')[-1]]
        if code=='ASOI':
            assert is_outer(h,a['period'])
            ast.add(h)
            note='Outer candidate'
        else:
            assert code=='RVOI' and abs(float(a['period'])/minp[h]-1)<.001
            note='Matches inner period'
    else:a={}
    candidates.append(dict(**label(h),candidate_id=r['gaia_candidate_id'],solution=r['solution_type'],
          interpretation=note,period_d=a.get('period',''),period_err_d=a.get('period_error',''),
          inclination_deg=a.get('inclination',''),inclination_err_deg=a.get('inclination_error',''),
          e=a.get('eccentricity',''),e_err=a.get('eccentricity_error',''),comments=r['comments']))
write('candidate_matches',sorted(candidates,key=lambda x:x['candidate_id']))
rvrows=[]; rv=set()
for table in ('rv_constrained_single_systems','rv_constrained_multiple_systems','rv_combined_orbital_solutions'):
    for r in read(table):
        h=byid.get(r['source_id'])
        if not h:continue
        for j in ('','1','2'):
            p=r.get('period'+j)
            if not p:continue
            flag=is_outer(h,p)
            if flag:rv.add(h)
            def degrees(k):
                v=r.get('inclination'+j+k)
                return round(math.degrees(float(v)),4) if v else ''
            rvrows.append(dict(**label(h),table=table,model=r.get('solution_type','RvCombined'),
               slot=j or '1',period_d=p,eccentricity=r.get('eccentricity'+j,''),
               i_deg=degrees(''),i_plus_deg=degrees('_error_p'),i_minus_deg=degrees('_error_m'),
               passes_outer_screen=int(flag)))
write('rv_entries',sorted(rvrows,key=lambda x:(x['host'],x['table'],float(x['period_d']))))

# Literature checks. Keep the two papers' results separate from catalogue fits.
import html
if (inp/'friends.html').exists():
    s=(inp/'friends.html').read_text()
    s=re.sub(r'<math [^>]*alttext="([^"]*)"[^>]*>.*?</math>',r'\1',s,flags=re.S)
    t,=[t for t in re.findall('<table .*?</table>',s,re.S) if 'Delta I' in t and 'omega' in t]
    friends={}
    for line in t.split('</tr>'):
        row=' '.join(html.unescape(re.sub('<[^>]*>',' ',line)).split())
        if not row or row.startswith(('Planet','Gaia-4')):continue
        fields=row.split()
        name=' '.join(fields[:-11]).replace(r'\pi Men','HD 39091')
        record=dict(outer=name+' '+fields[-11])
        for i,k in ((-10,'P_d'),(-8,'e'),(-6,'i_deg'),(-2,'msini_Mj'),(-3,'M_Mj'),(-1,'min_tilt_deg')):
            val,up,dn=re.fullmatch(r'([\d.]+)\^\{\+([\d.]+)\}_\{-([\d.]+)\}',fields[i]).groups()
            record.update({k:val,k+'_plus':up,k+'_minus':dn})
        friends[name]=record
else:
    friends={}
    for record in read('joint_orbits'):
        name=record.pop('host')
        friends[name]=record
assert len(friends)==19 and friends['HD 39091']['P_d']=='2088.64' and friends['WASP-8']['i_deg']=='98.8'
assert all(0<=float(r['e'])<1 and 0<float(r['i_deg'])<=180 and float(r['P_d'])>100 for r in friends.values())
write('published_joint_fits',[dict(host=h,obliquity_in_screen=int(h in parent),**r,
    reference='Espinoza-Retamal et al. 2612.06423v1 Table B2') for h,r in friends.items()])
# Rejoin the rounded annotations in Dai et al. Fig. 1 by vertical position.
if (inp/'dai_fig1.svg').exists():
    glyphs=collections.defaultdict(str)
    for ch,y in re.findall(r'<use data-text="([^"]*)"[^>]+,([.0-9]+)\)"',(inp/'dai_fig1.svg').read_text()):
        glyphs[float(y)]+=html.unescape(ch)
    dai={}
    for y,txt in glyphs.items():
        m=re.fullmatch(r'([<\d]+)°\s+e=([\d.]+)',txt)
        if m and y<580:
            h,=[s for z,s in glyphs.items() if 1.2<z-y<1.6 and len(s)>3]
            dai[h]=m[1]
else:
    dai={r['host']:r['tilt_label'] for r in read('dai_labels')}
assert len(dai)==21 and dai['HAT-P-11']=='33' and dai['TOI-677']=='<1'
lit=parent & (set(friends)|set(dai))
targets=lit|rv|ast
def liststr(vals):
    return ' | '.join(sorted(set(str(x) for x in vals if x!='')))
table=[]
for h in sorted(parent):
    ts=[t for t in tep if th(t)==h]
    ns=[p for p in obs if p['hostname']==h]
    f=friends.get(h,{})
    item=dict(**label(h),DR4_ID_method='position and G checked' if h in audit else 'NASA DR4 ID',
      NASA_lambda_deg=liststr(float(p[L]) for p in ns if valid(p,L)),
      NASA_psi_deg=liststr(float(p[T]) for p in ns if valid(p,T) and 0<=float(p[T])<=180),
      TEPCat_lambda_deg=liststr(t[5] for t in ts if t[5]!='-999'),
      TEPCat_psi_deg=liststr(t[8] for t in ts if t[8]!='-999'),
      TEPCat_ref=liststr(t[12] for t in ts),
      Gaia_ASOI=liststr(r['candidate_id'] for r in candidates if r['host']==h and 'ASOI' in r['candidate_id']),
      Gaia_RV_fit_periods_d=liststr(round(float(r['period_d']),2) for r in rvrows if r['host']==h and r['passes_outer_screen']),
      joint_outer=f.get('outer',''),joint_mass_Mj=f.get('M_Mj',''),joint_e=f.get('e',''),
      joint_min_tilt_deg=f.get('min_tilt_deg',''),Dai_fig1_min_tilt_deg=dai.get(h,''),
      review='')
    notes=[]
    if f and float(f['M_Mj'])>=13: notes.append('Joint median >=13 Mj')
    if f and float(f['M_Mj'])<13<=float(f['M_Mj'])+float(f['M_Mj_plus']): notes.append('Joint interval crosses 13 Mj')
    if h=='HD 39091':notes.append('pi Men. Conflicting Gaia inclinations')
    if h=='TOI-677':notes.append('OrbitalPoorlyConstrained. Verify companion mass')
    if h=='TOI-1130':notes.append('Dai tilt references b. Obliquity references c')
    if h=='HD 118203':notes.append('Conflicting published true obliquities')
    if h=='WASP-8':notes.append('Wide stellar companion. RV-prior and joint periods differ')
    if h in ('55 Cnc','HD 191939'):notes.append('More than one longer-period orbit')
    if h=='HAT-P-11':notes.append('Projected angles vary between studies')
    if h=='Kepler-1115':notes.append('Unphysical signed NASA psi omitted')
    if h=='KELT-6':notes.append('Incomplete RM coverage')
    if h=='WASP-107':notes.append('Multiple preferred projected angles')
    item['review']='. '.join(notes)
    table.append(item)
write('host_screen',table)
write('shortlist',[i for i in table if i['host'] in targets])
angles=[]
for p in obs:
    a=valid(p,L); b=valid(p,T) and 0<=float(p[T])<=180
    values=[]
    for k,ok in ((L,a),(T,b)):
        values+=([p[k],p[k+'err1'],abs(float(p[k+'err2'])) if p[k+'err2'] else ''] if ok else ['']*3)
    angles.append((p['hostname'],p['pl_name'],'NASA PS',*values,re.sub('<[^>]+>','',html.unescape(p['pl_refname'])).strip()))
for r in tep:
    if th(r):
        angles.append((th(r),r[0],'TEPCat mirror',*['' if x=='-999' else x for x in r[5:11]],r[12]))
write('angle_measurements',[dict(zip('host object catalogue lambda_deg plus_lambda minus_lambda psi_deg plus_psi minus_psi reference'.split(),x)) for x in sorted(angles,key=lambda x:x[:3])])
summary=dict(PS_hosts=len(nea),PS_psi_hosts=len({p['hostname'] for p in obs if valid(p,T) and 0<=float(p[T])<=180}),
    TEPCat_additional_hosts=len(te_hosts-nea),unlinked_TEPCat_labels=len({r[0] for r in tep if not th(r)}),
    parent_hosts=len(parent),checked_missing_ids=len(audit),candidate_rows=len(candidates),
    candidate_hosts=len({r['host'] for r in candidates}),astrometric_hosts=len(ast),RV_outer_hosts=len(rv),
    intersection=sorted(ast&rv),archive_union=len(ast|rv),literature_overlap_with_parent=len(lit),
    extra_from_papers=sorted(lit-rv-ast),all_review_hosts=len(targets),
    archive_hosts_min365d=len(ast|{x['host'] for x in rvrows if x['passes_outer_screen'] and float(x['period_d'])>=365.25}))
print(json.dumps(summary,indent=2))
(out/'counts.json').write_text(json.dumps(summary,indent=2)+'\n')
