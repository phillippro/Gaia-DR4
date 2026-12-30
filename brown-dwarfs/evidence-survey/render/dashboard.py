"""Create an offline HTML explorer. No external fetches, tracking or dependencies."""
from evidence import *
from insights import explore
from extension import extra,DAY
from observations import observing
from measured import data as measured_data
def all_data():
    d=payload()
    sched=[]
    for r in load('schedule_choices'):
        sched.append([r['name']]+[round(float(r[k]),6) for k in
           'p m visits precision detect recover sky_detect sky_recover velocity_detect velocity_recover lod hid lor hir fp_max common_recover alpha_uas K_edge_circ'.split()])
    assert len(sched)==624==len(set(tuple(x[:5]) for x in sched))
    d['programs']=sched
    d['reserved']=[]
    for r in load('reserved_contrasts'):
        if r['obs']=='RV' and r['first']!='2027-01-05' and (r['first'],r['second'])!=('2027-03-05','2027-10-20'):continue
        d['reserved'].append([r[k] for k in ('tag','model','first','second','obs')]+[round(f(r,k),6) for k in
                           'formal observation05 observation50 observation95 p_positive'.split()])
    d['lum']={r['case']:numbers(r,'BF_A0 BF_B0 BF_AB_A n_A n_B images nrv') for r in load('twin_odds')}
    d['curve']=[dict(key=r['sample'],**numbers(r,'BF_B0 BF_binary0')) for r in load('long_mixtures') if r['wise']=='0']
    d['k1']=[dict(key=r['model'],**numbers(r,'gain_sum block1 block2 block3 block4')) for r in load('k1_prediction') if r['gain_sum']]
    d['gl']=[dict(**numbers(r,'M16_mid M50_mid M84_mid files'),key=r['sample']) for r in load('gl_inner_dates') if r['kind']=='night_shared' and r['sample'] in ('legacy_bary','dec_bary','all_bary')]
    assert len(d['gl'])==3
    d['glOuter']=numbers(one('tables/added_summary_42581.csv',model=0),'MB16 MB50 MB84')
    # Thin the display curve only. The full posterior remains in the CSV.
    for c in d['cd']:
        k=next(t for t in c if isinstance(c[t],list))
        x=c.pop(k)
        assert len(x)==768
        c['density']=[[round(t[0],4),round(t[2],10)] for t in x]
    d['added']=extra()
    d['sum']=observing()
    d['measured']=measured_data()
    return explore(d)
def generate():
    folder=ROOT/'render'
    template=(folder/'layout.html').read_text().replace('%%EXTENSION%%',(folder/'extension.html').read_text()).replace('%%DAY%%',DAY)
    template=template.replace('%%OBSERVATIONS%%',(folder/'observations.html').read_text()+(folder/'measured.html').read_text())
    data=json.dumps(all_data(),ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    js=(folder/'explorer.js').read_text()+'\n'+(folder/'panel.js').read_text()
    js+='\n'+(folder/'extension.js').read_text()
    js+='\n'+(folder/'observations.js').read_text()+'\n'+(folder/'measured.js').read_text()
    css=(folder/'paper.css').read_text()
    assert '</script' not in js
    out=template.replace('%%CSS%%',css).replace('%%DATA%%',data).replace('%%JS%%',js)
    assert '%%' not in out
    (ROOT/'REPORT.html').write_text(out)
    print('HTML',len(out))
if __name__=='__main__':generate()
