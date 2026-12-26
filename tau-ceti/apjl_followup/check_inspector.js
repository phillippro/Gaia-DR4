// Exercise the HTML page without a network connection or a browser install.
'use strict';
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const html=fs.readFileSync(__dirname+'/Inspector.html','utf8');
const ids=[...html.matchAll(/id="([a-z0-9]+)"/gi)].map(z=>z[1]);
assert.equal(new Set(ids).size,ids.length);
const fields=Object.fromEntries(ids.map(id=>[id,{value:'',checked:id==='show',innerHTML:'',textContent:''}]));
assert.ok(!/<script src=|fetch\(|https?:\/\//.test(html));
const downloads=[],payloads=[];
const document={getElementById:id=>{assert.ok(fields[id],id);return fields[id]},
  body:{appendChild:()=>{}},createElement:()=>({click(){downloads.push(this.download)},remove(){}})};
const context={document,Blob,URL:{createObjectURL:blob=>{payloads.push(blob);return 'blob:local'},revokeObjectURL:()=>{}},setTimeout:cb=>cb(),assert,console};
const js=html.match(/<script>\s*([\s\S]*?)\s*<\/script>/)[1];
const test=String.raw`
assert.equal(DB.cases.length,165);assert.equal(Object.keys(DB.samples).length,150);
const error=[0,0,0,0,0];
let fits=0,blocks=0;
for(const [i,o] of DB.cases.entries()){
 const data=DB.samples[o.sid];
 assert.equal(typeof o.sid,'string');assert.equal(typeof data.ids[0],'string');
 assert.equal(data.visits.length,data.ids.length);
 const g=trial(o,o.P),rot=trial(o,o.P,true),yr=trial(o,365.25);
 const diffs=[g.C-o.C,g.off-o.offset,g.loss-o.loss,g.absorb-o.at,yr.absorb-o.yr];
 diffs.forEach((x,j)=>{assert.ok(Math.abs(x)<[1e-7,1e-4,1e-7,1e-7,1e-7][j],[o.label,j,x]);error[j]=Math.max(Math.abs(x),error[j])});
 assert.ok(Math.abs(g.remain-(1-g.loss)*(1-g.C**2))<1e-10);
 assert.ok(Math.abs(rot.C+g.C)<1e-11&&Math.abs(rot.off+g.off)<1e-7);
 for(const period of [100,160,365.25,385.2,642,1000]){
  const r=trial(o,period);
  for(const key of ['remain','loss','absorb'])assert.ok(r[key]>=-1e-9&&r[key]<=1.0000001);
 }
 choose(i);
 assert.equal($('fitbox').hidden,!o.fit);
 for(const key of ['metrics','partition','remaining','constant','sky','al','fieldstats']){
  const text=$(key).innerHTML;assert.ok(text.length>20&&!/NaN|undefined|Infinity/.test(text),o.label+key);
 }
 for(const m of Object.keys(o.models)){
  $('fitselect').value=m;$('fitselect').onchange();fits++;
  for(const key of ['rv','gaia','hip']){
   let text=$(key).innerHTML;assert.ok(text.includes('<svg')&&!/NaN|undefined|Infinity/.test(text),o.label+key);
   blocks++;
  }
 }
}
for(const [set,count] of Object.entries({all:165,cases:18,family:147,bright:28,external:14,eligible:17,inside:10})){
 $('cohort').value=set;$('cohort').onchange();
 assert.equal(indices.length,count,set);
 if(set!=='cases')assert.equal(($('lookup').innerHTML.match(/<tr>/g)||[]).length,Math.min(count,147));
 if(set==='eligible'){assert.ok($('cohortstats').textContent.includes('0 of 17'));$('savecohort').onclick()}
}
$('tau').onclick();
$('find').value='No matching star';$('find').oninput();assert.ok($('app').hidden);
$('find').value='HD 10700';$('find').oninput();assert.equal(current,0);
$('tau').onclick();assert.equal(active.sid,'2452378776434477184');const fixed=$('rv').innerHTML;
$('y1').onclick();assert.equal(result.p,365.25);$('reverse').checked=true;$('reverse').onchange();
$('y2').onclick();assert.ok(result.C<0);$('period').value='40';$('period').onchange();assert.equal(result.p,100);
$('slider').value='900';$('slider').oninput();assert.equal(result.p,900);
assert.equal($('rv').innerHTML,fixed);$('reset').onclick();assert.equal(result.p,385.2);assert.ok(result.C>0);
$('show').checked=false;$('show').onchange();assert.ok(fixed.length>$('rv').innerHTML.length);
$('host').onclick();assert.equal(active.label,'HD 33564');assert.equal($('fitselect').value,'raw');
$('next').onclick();assert.equal(active.label,'HD 113337');$('save').onclick();$('savedata').onclick();
$('hercules').onclick();assert.equal(active.HIP,'80816');assert.equal($('binarynote').hidden,false);
assert.equal($('taunote').hidden,true);
for(const [m,counts] of [['median',[6,3,4]],['weighted',[4,5,5]]]){
 $('aggregation').value=m;$('aggregation').onchange();
 [11,21,41].forEach((k,i)=>{
   $('neighbors').value=String(k);$('neighbors').onchange();
   assert.ok($('fieldcontext').textContent.includes(', '+counts[i]+' still improve'));
 });
}
$('savefield').onclick();$('tau').onclick();assert.equal($('taunote').hidden,false);
console.log('Validated 165 projections,', fits, 'common fits and',blocks,'panels. Max errors in C, offset, loss and absorption at P and one year',error);
`;
vm.runInNewContext(js+'\n'+test,context,{timeout:240000});
assert.equal(downloads.length,4);
assert.equal(payloads.length,4);
assert.ok(downloads.every(file=>file.endsWith('.csv')));
Promise.all(payloads.map(blob=>blob.text())).then(([subset,scan,series,field])=>{
 const rows=txt=>txt.trim().split(/\r?\n/).map(z=>z.split(','));
 const a=rows(subset),b=rows(scan),c=rows(series);
 assert.equal(a[0].length,58);assert.equal(a.length,18);
 assert.equal(b.length,89);assert.equal(c.length,1+88+133+140);
 const d=rows(field);assert.equal(d.length,7);
 assert.equal(d[1][0],'1297565458994346240');
 const records=fs.readFileSync(__dirname+'/out/magnitude_orbits.tsv','utf8').trim().split(/\r?\n/).map(row=>row.split('\t'));
 const refField=records.slice(1).filter(row=>row[records[0].indexOf('source_id')]==d[1][0]);
 assert.equal(refField.length,6);
 d.slice(1).forEach((row,i)=>row.forEach((v,j)=>{
   const col=records[0].indexOf(d[0][j]);assert.ok(col>=0);const expected=refField[i][col];
   assert.ok(v.toLowerCase()===expected.toLowerCase()||Math.abs(Number(v)-Number(expected))<1e-7);
 }));
 for(const grid of [a,b,c,d]){
  assert.ok(grid.slice(1).every(row=>row.length===grid[0].length&&/^[0-9]{16,19}$/.test(row[0])));
  assert.ok(!/NaN|Infinity|undefined|,null/.test(JSON.stringify(grid)));
 }
 const source=fs.readFileSync(__dirname+'/out/annual_orbits.tsv','utf8').trim().split(/\r?\n/);
 const ref=new Map(source.slice(1).map(x=>x.split('\t')).map(x=>[x[0],x]));
 assert.deepEqual(a[0],source[0].split('\t'));
 for(const row of a.slice(1)){
   const expected=ref.get(row[0]);
   assert.equal(row[0],expected[0]);
   row.forEach((x,j)=>{
     const z=expected[j];
     if(x.toLowerCase()===z.toLowerCase())return;
     assert.ok(z!==''&&x!==''&&Math.abs(Number(x)-Number(z))<=1e-12*Math.max(1,Math.abs(Number(z))),[row[0],j,x,z]);
   });
 }
 console.log('Sample filters, slider, rotation, corrections, model visibility, IDs and field amplitude settings and all four CSV exports passed.');
}).catch(e=>{console.error(e);process.exitCode=1});
