// Execute the embedded JavaScript and test controls, traces and exported content without a network.
'use strict';
const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),assert=require('node:assert/strict');
const root=path.resolve(__dirname,'..'),html=fs.readFileSync(path.join(root,'Explore.html'),'utf8');
const src=html.split('<script>')[1].split('</script>')[0];
assert(!/<script src=|fetch\(|https?:\/\//.test(html));
let box={},exported=[],downloads=[];
for(let match of html.matchAll(/ id="(\w+)"/g)){
  const id=match[1];
  box[id]={id,innerHTML:'',textContent:'',value:'',addEventListener:(type,cb)=>{box[id]['on'+type]=cb},querySelectorAll:()=>[]};
}
const context=vm.createContext({document:{getElementById:k=>box[k],body:{appendChild(){}},
  createElement:()=>({click(){downloads.push(this.download)},remove(){}})},
  Blob,atob,URL:{createObjectURL:blob=>{exported.push(blob);return 'blob:local'},revokeObjectURL(){}},
  setTimeout:cb=>cb(),assert,console});
const run=s=>vm.runInContext(s,context);
run(src);
assert(box.stats.innerHTML.includes('24 / 33'));
assert(box.stats.innerHTML.includes('+17.2'));
box.tau.onclick();
assert.equal(box.batch.value,'target');
assert(box.comparison.innerHTML.includes('335.1 μas'));
assert.equal((box.resid.innerHTML.match(/<circle/g)||[]).length,118);
assert(box.period.textContent.includes('487.80'));
assert.equal(run('selected().source_id'),'2452378776434477184');
box.export.onclick();box.curve.onclick();box.download.onclick();
box.pic.onclick();assert.equal(run('selected().hip_id'),27321);
box.batch.value='outer';box.batch.onchange();
assert(box.stats.innerHTML.includes('43 / 66'));
box.side.value='red';box.side.onchange();
assert(box.stats.innerHTML.includes('6 / 26')&&box.stats.innerHTML.includes('-12.9'));
box.batch.value='brightness';box.batch.onchange();
box.side.value='faint';box.side.onchange();
assert(box.stats.innerHTML.includes('39 / 40'));
box.batch.value='captest';box.batch.onchange();
assert(box.stats.innerHTML.includes('43 / 51'));
box.method.value='weighted';box.method.onchange();
assert(box.stats.innerHTML.includes('24 / 51'));
box.method.value='median';box.method.onchange();
box.batch.value='all';box.batch.onchange();
box.find.value='HD 10700';box.find.oninput();
assert.equal(run('state.shown.length'),1);
box.find.value='2452378776434477184';box.find.oninput();
assert.equal(run('selected().hip_id'),8102);
box.find.value='invalid name';box.find.oninput();assert(box.panel.hidden&&!box.empty.hidden);
box.reset.onclick();
for(let m of ['median','weighted']){
  box.method.value=m;
  for(let test of ['visits','capped']){
    box.model.value=test;
    run("for (let star of data.stars){detail(star);let q=m(star), curve=spectra(q); assert.equal(q.visits,q.scans.length);for(const k of Object.keys(curve)){assert.equal(curve[k].length,842);let j=data.days.findIndex(d=>Math.abs(d-q['peak_'+k])<0.00002);assert(j>=0);assert.equal(curve[k][j],Math.max(...curve[k]))}for(let id of ['identity','comparison','spectrum','resid','scans'])assert(!/NaN|undefined|Infinity/.test(el(id).innerHTML),star.source_id+' '+id)}");
  }
}
(async()=>{
 let [vis,per,sts]=await Promise.all(exported.map(b=>b.text()));
 assert.equal(vis.trim().split('\n').length,60);
 assert.equal(per.trim().split('\n').length,843);
 assert.equal(sts.trim().split('\n').length,2);
 assert(vis.includes('2452378776434477184'));
 assert.equal(downloads.length,3);
 console.log('Checked all traces, both CCD reductions, multiple filters and three TSV exports for',run('data.stars.length'),'stars.');
})().catch(e=>{console.error(e);process.exitCode=1});

