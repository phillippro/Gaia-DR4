"""Developer check of our local HTML calculator, not a science dependency.

The optional numeric test uses Node.js to evaluate only the pure functions
in a trusted local source file. No browser, package installation or network.
"""
import argparse
import csv
from html.parser import HTMLParser
from itertools import product
import json
import math
from pathlib import Path
import re
import subprocess

import limit

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'output/GW190521_calculator.html'


class Markup(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = {}
        self.labels = []
        self.scripts = {}
        self.script = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if 'id' in attrs:
            key = attrs['id']
            if key in self.ids:
                raise ValueError('Duplicate '+key)
            self.ids[key] = (tag,attrs)
        if tag == 'label':
            self.labels.append(attrs['for'])
        if 'src' in attrs or 'href' in attrs or 'action' in attrs:
            raise ValueError('Unexpected external dependency')
        if tag == 'script':
            self.script = attrs['id']
            self.scripts[self.script] = ''

    def handle_endtag(self, tag):
        if tag == 'script':
            self.script = None

    def handle_data(self, content):
        if self.script:
            self.scripts[self.script] += content


def parse(path=PATH):
    doc = Markup()
    html = path.read_text(encoding='utf8')
    assert 'Unrefereed working draft' in html and 'gw-grbsn/gw190521' in html
    doc.feed(html)
    doc.close()
    assert set(doc.scripts)=={'thermal-model','thermal-view'}
    js = doc.scripts['thermal-view']
    assert set(re.findall(r'el\("([^"]+)"\)',js)) <= doc.ids.keys()
    assert set(doc.labels) <= doc.ids.keys()
    for k,(tag,attrs) in doc.ids.items():
        if tag in ('input','select'):
            assert 'aria-label' in attrs or k in doc.labels
    for k in ('mass','distance','lum','rho'):
        _,value=doc.ids[k]
        _,slide=doc.ids[k+'Slide']
        for field in ('value','min','max'):
            x,y = float(value[field]),float(slide[field])
            assert math.isclose(x, 10**y if k=='mass' else y)
    return doc


def observations():
    def load(path):
        with (ROOT/path).open(encoding='utf8') as fp:
            return list(csv.DictReader(fp))
    d = limit.measure()
    air = load('checks/airmass.csv')
    main = next(r for r in air if r['window']=='chosen' and r['mode']=='inverse_error')
    match = next(r for r in air if r['window']=='all_before' and r['mode']=='airmass_seeing')
    emp = next(r for r in load('checks/common_psf.csv') if r['anchor']=='mean' and r['width']=='1.6')
    return dict(primary=[d['contrast_ujy'],d['sd_ujy']],
                matched=[float(match[k]) for k in ('delta_ujy','error_ujy')],
                empirical=[float(emp['target_ujy']),None],
                control=[float(main[k]) for k in ('subtract_check_ujy','subtract_check_se')])


def check(node='node'):
    doc = parse()
    obs = observations()
    cases = []
    expected = []
    for mass,distance,lum,delta in product([.01,.1,26.6,1000.],[1.,20.,100.],
                                             [44.,48.,54.],[.1,obs['primary'][0],500.]):
        data = limit.calculate(delta,mass_solar=mass,dls_kpc=distance,lum_erg_s=10**lum)
        for model,rho,key in [('point',.00026,None),
                              ('binary',.00026,'all_mass_ratios_and_separations'),
                              ('wide',.00002,'compact_source_wide_binary'),
                              ('wide',.00026,'compact_source_wide_binary'),
                              ('wide',.00206,'compact_source_wide_binary')]:
            row = data if key is None else limit.binary_caps(data,rho)[key]
            cases.append([model,mass,distance,lum,rho,delta])
            expected.append(dict(cap=row['flux_bound_ujy'],ratio=row['bound_over_observed'],
                  logRequired=math.log10(row['required_Liso_erg_s']),
                  minMass=mass*(delta/row['flux_bound_ujy'])**(4/3),
                  radius=data['Einstein_source_cm']))
    # The user interface is parsed for valid JS syntax. No DOM required.
    source = doc.scripts['thermal-model'] + '\n' + r"""
const cases=JSON.parse(require("fs").readFileSync(0,"utf8"));
let invalid=0;
for(const params of [["wide",1,5,48,0,20],["point",0,30,48,0,10],
                    ["point",1,0,48,0,10],["binary",1,30,40,0,10],
                    ["wide",1,5,48,0.004,20],["point",1,5,48,0,0]]) {
  try { physical(...params); } catch(e) {invalid+=1;}
}
console.log(JSON.stringify({measurements,invalid,results:cases.map(a=>physical(...a))}));
"""
    subprocess.run([node,'--check'],input=doc.scripts['thermal-view'],check=True,text=True)
    out=subprocess.run([node,'-e',source],input=json.dumps(cases),text=True,capture_output=True,check=True)
    values=json.loads(out.stdout)
    assert len(values['results'])==len(expected)
    assert values['invalid']==6
    for key, target in obs.items():
        for a,b in zip(values['measurements'][key][:2],target):
            assert (a is None and b is None) or math.isclose(a,b,rel_tol=1.e-12)
    errors = {name:max(abs(r[name]/t[name]-1.) for r,t in zip(values['results'],expected))
              for name in expected[0]}
    assert max(errors.values())<1.e-12, errors
    return dict(cases=len(cases),invalid_rejected=values['invalid'],observations=len(obs),
                max_relative_error=errors)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--node', default='node')
    print(json.dumps(check(parser.parse_args().node),indent=2))
