'use strict';
// Exercise the local page in a small simulated DOM, without browser or network access.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict'),path=require('node:path');
const src=fs.readFileSync(path.join(__dirname,'Compare.html'),'utf8');
assert(!/https?:\/\/|fetch\(|eval\(|<script src=/.test(src));
const [page,js]=src.split('<script>');
const e={},out=[],events={};
function element(id){
 const x={id,innerHTML:'',textContent:'',className:'',value:'',clientWidth:840,
 style:{},attrs:{},listeners:{},setAttribute(k,v){this.attrs[k]=v},getAttribute(k){return this.attrs[k]},
 querySelector:()=>null,classList:{add(){},remove(){}},addEventListener(k,f){this.listeners[k]=f}};
 return x;
}
for(const m of page.matchAll(/\sid="(\w+)"/g)){assert(!e[m[1]]);e[m[1]]=element(m[1])}
for(const m of page.matchAll(/<label [^>]*for="(\w+)"/g))assert.ok(e[m[1]]);
const document={getElementById:id=>e[id]||null,createElement:k=>({click(){out.push(this.download)}})};
const blobs=[];
const cx=vm.createContext({document,window:{addEventListener:(k,f)=>events[k]=f},Blob,
 URL:{createObjectURL:x=>{blobs.push(x);return 'test'},revokeObjectURL(){}},setTimeout:f=>f()});
const run=code=>vm.runInContext(code,cx,{timeout:4000});
run(js.split('</script>')[0]);
const text=(s)=>String(e[s].textContent);
const change=(s,v)=>{e[s].value=v;e[s].listeners.change()};
assert.equal(text('count'),'67 / 99');assert.equal(text('gain'),'+16.79 µas');
const options=Object.keys(run('dataset[0].choices'));
assert.equal(options.length,9);
let n=0;
for(const method of ['0','1']){
 change('ccd',method);
 for(const model of options){
  change('model',model);
  for(const k of ['all','orbit','caution','screened']){
   change('cohort',k);
   const series=JSON.parse(JSON.stringify(run('current()')));
   const scores=series.map(x=>x.gain).sort((a,b)=>a-b);
   const p=scores.length,med=(scores[Math.floor((p-1)/2)]+scores[Math.floor(p/2)])/2;
   assert.equal(text('count'),scores.filter(z=>z>0).length+' / '+p);
   assert(Math.abs(parseFloat(text('gain').replace('−','-'))-med)<.005001);
   assert.equal((e.rows.innerHTML.match(/<tr /g)||[]).length,p);
   for(const width of [281,860]){
     e.chart.clientWidth=width;events.resize();
     const svg=e.chart.innerHTML;
     assert(!/undefined|NaN|Infinity/.test(svg));
     const dots=[...svg.matchAll(/<circle data-hip="(\d+)"[^>]+cx="([\d.]+)" cy="([\d.]+)"/g)];
     assert.equal(dots.length,p);
     for(const [_,hip,x,y] of dots){
       assert(Number(x)>40&&Number(x)<width-10&&+y>22&&+y<265);
       assert(series.some(v=>v.hip===Number(hip)));
     }
     if(process.argv.includes('--svg')&&k==='all'&&method==='0'&&model==='visits'){
        fs.mkdirSync(path.join(__dirname,'tmp'),{recursive:true});
        fs.writeFileSync(path.join(__dirname,'tmp','chart'+width+'.svg'),
          svg.replace('<svg ','<svg xmlns="http://www.w3.org/2000/svg" ').replaceAll('<text ','<text fill="#475d6a" font-family="Helvetica" '));
     }
   }
   const csv=run('csv()').trim().split('\n').map(q=>q.trim().split(','));
   assert.equal(csv.length,p+1);assert.equal(new Set(csv.slice(1).map(z=>z[0])).size,p);
   csv.slice(1).forEach((r,i)=>{
     assert.equal(r.length,14);assert.equal(r[0],series[i].id);assert(/^\d{15,19}$/.test(r[0]));
     assert.equal(r[10],model);assert(Math.abs(+r[11]-r[12]-r[13])<1.e-7)
   });
   n++;
  }
 }
}
e.reset.listeners.click();const stars=run('current()');
assert.equal(stars.length,99);assert.equal(text('count'),'67 / 99');
for(const sort of ['loss','gain','c','hip']){
 change('sort',sort);
 const a=run('current()');const key=['gain','loss'].includes(sort)?'gain':sort;
 assert(a.slice(1).every((q,j)=>sort==='gain'?q[key]<=a[j][key]:q[key]>=a[j][key]));
}
const hip=stars[9].hip;
const click={target:{closest:()=>({dataset:{hip:String(hip)}})}};
e.rows.listeners.click(click);assert(e.star.innerHTML.includes('HIP '+hip));
e.chart.listeners.keydown({...click,key:'Enter',preventDefault:()=>{}});
e.find.value=stars[9].id;e.find.listeners.input();
assert.equal(run('current().length'),1);assert.equal(text('count'),'67 / 99');
e.export.listeners.click();assert.equal(out[0],'tau-ceti-visits-median-all.csv');
e.find.value='does not exist';e.find.listeners.input();assert.equal(e.export.disabled,true);
e.reset.listeners.click();assert.equal(e.export.disabled,false);
change('model','partial');assert.equal(text('count'),'0 / 99');
change('ccd','1');assert.equal(text('count'),'62 / 99');
change('model','preserve');assert.equal(text('count'),'56 / 99');
assert.equal(text('change'),'382.1 → 451.0 µas');
blobs[0].text().then(z=>{
 assert.equal(z.trim().split('\n').length,2);assert(z.includes(stars[9].id));
 console.log('Checked',n,'method/group combinations, 144 SVG layouts, exact ID exports, sorting, search and resets in a simulated DOM.');
}).catch(err=>{console.error(err);process.exitCode=1});
