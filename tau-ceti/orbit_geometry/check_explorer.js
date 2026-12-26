'use strict';
// Stand-alone calculation and DOM checks. No network or browser driver required.
const vm=require('node:vm'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const page=fs.readFileSync(path.join(__dirname,'Orbit_explorer.html'),'utf8');
assert(!/https?:\/\/|fetch\(|eval\(|<script src=/.test(page));
let e={},blobs=[],names=[],handlers={};
for(const m of page.matchAll(/\sid="(\w+)"/g)){
 assert(!e[m[1]]);e[m[1]]={id:m[1],style:{},value:'',innerHTML:'',textContent:'',clientWidth:755,setAttribute(k,v){this[k]=v}}
}
for(const m of page.matchAll(/<label [^>]*for="(\w+)"/g))assert(e[m[1]]);
const cx=vm.createContext({Blob,document:{getElementById:id=>e[id],body:{appendChild(){}},createElement:()=>({click(){names.push(this.download)},remove(){}})},
 window:{addEventListener:(id,f)=>{handlers[id]=f}},URL:{createObjectURL:b=>{blobs.push(b);return 'blob:local'},revokeObjectURL(){}},setTimeout:cb=>cb(),console});
const run=s=>vm.runInContext(s,cx,{timeout:10000});
const near=(v,n,t=1e-6)=>assert(Math.abs(v-n)<t,String(v)+' differs from '+n);
run(page.split('<script>')[1].split('</script>')[0]);
const result=()=>run('current');
function graphs(){
 for(const id of ['sky','scanplot','velocity','missionPlot']){
  const html=e[id].innerHTML;
  assert(!/undefined|NaN|Infinity|null/.test(html));assert(html.startsWith('<svg'));assert(html.endsWith('</svg>'))
 }
 assert.equal((e.scanplot.innerHTML.match(/<circle/g)||[]).length,119)
}
const base=result();
near(base.frac,.425503287154087);near(base.k,45.2253461765);near(base.ref,335.12426447);near(base.score,409.06192322);near(base.rv.cap,2.19600115);
near(run('rms(current.after)'),221.02964172);near(run('rms(current.before)'),291.612909289);
assert(!base.rv.ok);graphs();e.export.onclick();
near(base.other.delta,7.35674020588);near(base.other.dGroup,12.236856154);near(base.other.groups.length,24);
near(Math.hypot(base.other.b,base.other.d),.160919842);
e.hipmode.onclick();e.otherExport.onclick();graphs();e.lickmode.onclick();e.otherExport.onclick();graphs();
assert.equal((e.missionPlot.innerHTML.match(/<circle/g)||[]).length,608);
e.shared.onclick();assert(result().delta<0&&result().other.dGroup<0&&result().other.delta>0);
e.method.value='weighted';e.method.onchange();assert(result().delta>0);e.method.value='median';e.method.onchange();
for(let j=0;j<1001;j++){
 const p=(3100+j)/10;
 const x=run('missionFits(calc(['+p+',590,48,60,311],"median","visits"))');
 const b=run('data.rv['+j+']');near(b[0],x.b);near(b[1],x.d)
}
for(const k of ['matchRV','annualFree']){
 e[k].onclick();const r=result(),z=run('data.extras["'+k+'"]');
 near(r.delta,z.score);near(r.other.dGroup,z.hip);assert(r.rv.ok&&r.rv.exact);graphs();
 if(k==='matchRV'){near(r.k,3.2718112253);near(r.rv.dist,0);assert(r.delta<0&&r.other.dGroup>0)}
 else{assert(r.delta<0&&r.other.dGroup<0);e.cal.value='visits';e.cal.onchange();assert(result().delta>0)}
}
e.range.value='core';e.method.value='median';e.cal.value='visits';
e.yearsame.onclick();near(result().frac,.381748485213686);
e.closest.onclick();near(result().frac,.999960467789468);assert(result().rv&&!result().rv.exact);
e.near.onclick();near(result().frac,.911872331143544);
e.face.onclick();near(result().k,0);assert(result().rv.ok);
for(const tag of Object.keys(run('data.model'))){
 const [method,...cal]=tag.split('_');
 e.method.value=method;e.cal.value=cal.join('_');e.central.onclick();
 const r=result(),d=run('data.model["'+tag+'"]');
 near(r.ref,d.ref);near(r.score,d.reported);graphs();
 if(tag.endsWith('_preserve')){
   const ref=run('calc(data.ref,"'+method+'","visits")');
   r.test.forEach((v,j)=>near(v-r.base[j],ref.test[j]-ref.base[j]));
   continue
 }
 for(const radius of [350,590])for(const k of [0,5]){
   const id=tag+'_'+radius+'_'+k;
   const rr=run('calc(data.presets["'+id+'"].orbit,"'+method+'","'+cal.join('_')+'")');
   near(rr.score,run('data.presets["'+id+'"].score'));
   assert(rr.k<k+1e-8);if(k===0)assert(rr.rv.ok)
 }
}
for(const method of ['median','weighted']){
 e.method.value=method;e.method.onchange();
 for(const k of [0,5]){
  e.limit.value=String(k);e.limit.onchange();
  for(const id of ['big','little']){
   e[id].onclick();const r=result();
   near(r.score,run('data.presets["'+method+'_visits_'+r.inputs[1]+'_'+k+'"].score'));assert(r.rv.exact);graphs()
  }
 }
 e.range.value='wide';e.range.onchange();
 for(const k of [0,5]){
  e.limit.value=String(k);e.limit.onchange();
  for(const id of ['big','little']){
   e[id].onclick();const r=result();near(r.score,run('data.presets["wide_'+method+'_visits_'+r.inputs[1]+'_'+k+'"].score'));graphs();
  }
 }
 e.range.value='core';e.range.onchange();
 e.cal.value='partial';e.cal.onchange();e.central.onclick();
 const r=result();
 if(method==='median')near(r.score,base.score);
 const csv=path.join(__dirname,'offset_target.tsv');
 if(fs.existsSync(csv)){
   const row=fs.readFileSync(csv,'utf8').trim().split('\n').find(x=>x.startsWith(method+'\tpartial\t')).split('\t');
   near(r.ref,Number(row[3]));near(r.score,Number(row[8]))
 }
 e.errors.onclick();e.visit.value='59';e.visit.oninput();assert.equal(run('focus'),58);graphs();
 e.sky.onclick({target:{dataset:{j:'23'}}});assert.equal(run('focus'),23);
 e.signal.onclick();e.export.onclick();
}
const controls=['p','a','i','o','u'];
for(const x of [[100,0,-1,-2,-3],[385.25,1201,89.2,446,1],[479.02,910,179,300,102],[380.5,420,10,140,130]]){
 controls.forEach((id,j)=>{e[id+'num'].value=String(x[j]);e[id+'num'].onchange()});graphs();
 if(x[1]===0){assert.equal(result().frac,null);near(result().delta,0);near(result().inputs[0],300)}
 if(x[0]===385.25){assert(!result().rv.exact);near(result().inputs[1],1200);near(result().inputs[3],360)}
}
e.p.value='385.2';e.p.oninput();near(result().inputs[0],385.2);e.pnum.value='';e.pnum.onchange();near(result().inputs[0],385.2);
e.scanplot.clientWidth=285;handlers.resize();graphs();assert(e.scanplot.innerHTML.includes('0 0 402 245'));
async function exportsTest(){
 assert.equal(names.length,5);
 assert.equal((await blobs[1].text()).trim().split('\n').length,72);
 assert.equal((await blobs[2].text()).trim().split('\n').length,609);
 for(const b of [blobs[0],...blobs.slice(3)]){
  const rows=(await b.text()).trim().split('\n').map(l=>l.split('\t')),n=rows[0].length;
  assert.equal(rows.length,60);assert.equal(n,24);
  assert(rows.every(z=>z.length===n));assert.equal(rows[1][0],'2452378776434477184');
  assert.equal(rows[1][1],'24717248421204422');
  assert.equal(new Set(rows.slice(1).map(t=>t[1])).size,59)
 }
 console.log('Orbit calculator verified in a simulated DOM. Checked 18 calibration/reduction pairs, 72 example orbits, both partial rules, all presets, two Hipparcos scores, 1,001 RV fits, scan navigation and five exports.')
}
exportsTest().catch(err=>{console.error(err);process.exitCode=1});
