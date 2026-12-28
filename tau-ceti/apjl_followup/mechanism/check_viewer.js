/* Node-only smoke and arithmetic tests, no extra packages. */
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync('Explore.html','utf8');
assert(!html.includes('@@')&&!html.includes('<script src'));
const ids=[...html.matchAll(/id="([a-z0-9_]+)"/gi)].map(z=>z[1]);
assert.equal(new Set(ids).size,ids.length);
const controls=Object.fromEntries(ids.map(i=>[i,{innerHTML:'',textContent:'',value:'',setAttribute(k,v){this[k]=v;}}]));
const ctx={document:{getElementById:i=>controls[i]},window:{innerWidth:1200,addEventListener(){}}};
vm.createContext(ctx);
const script=html.match(/<script>\s*([\s\S]*?)\s*<\/script>/)[1];
vm.runInContext(script,ctx);
const R=vm.runInContext('data',ctx);
function saveSvg(element,out){
 const s=controls[element].innerHTML;
 assert(!s.includes('NaN')&&!s.includes('undefined')&&s.startsWith('<svg')&&s.endsWith('</svg>'));
 if(process.argv.includes('--render'))fs.writeFileSync('../tmp/cause/'+out+'.svg',s);
}
assert.equal(R.pairs.length,28);
assert.equal(R.pairs[0][0],'82565527733018822-5');
assert.equal(R.pairs[0][1],'82569619982689755-5');
const pairKeys=vm.runInContext('maskKeys',ctx),skyKeys=vm.runInContext('skyKeys',ctx);
let n=0;
for(const [i,record] of R.pairs.entries()){
 const a=R.windows[record[0]],b=R.windows[record[1]];
 assert.equal(a.field,1);assert.equal(b.field,2);assert.equal(a.row,b.row);assert.equal(a.af,b.af);
 assert.equal(a.cut,b.cut);assert(record[2]<5);
 for(const key of pairKeys){
  controls.which.value=String(i);
  controls.which.onchange();
  controls['m_'+key].onclick();
  assert.equal(controls['m_'+key]['aria-pressed'],'true');
  for(const w of [a,b]){
   assert.equal(w.I.length,216);
   const s=controls['im'+w.field].innerHTML;
   assert.equal((s.match(/<title>/g)||[]).length,216);
   assert(!s.includes('NaN')&&!s.includes('undefined'));
   let count=0,extra=0;
   for(let j=0;j<w.I.length;j++){
    const l=Math.floor(j/12),r=j%12;
    if(Math.abs(w.x-l)>5||Math.abs(w.z-r)>3||key==='raw')continue;
    if(w.I[j]>=w.cut){count++;continue;}
    if(key==='al'&&Math.max(w.I[j-12],w.I[j+12])>=w.cut)extra++;
    if(key==='ac'&&((r>w.z-3&&w.I[j-1]>=w.cut)||(r<w.z+3&&w.I[j+1]>=w.cut)))extra++;
   }
   assert.equal((s.match(/above cutoff/g)||[]).length,count);
   assert.equal((s.match(/newly omitted/g)||[]).length,extra);
  }
  if(i===0)for(const j of [1,2])saveSvg('im'+j,'window'+j+'_'+key);
  n++;
 }
}
for(const width of [380,1050]){
 ctx.window.innerWidth=width;
 for(const key of skyKeys){
   controls['s_'+key].onclick();saveSvg('skychart','chart_'+width+'_'+key);
   const a=R.sky[key];
   assert.equal(a.track.length,59);
   assert.equal((controls.skychart.innerHTML.match(/<title>/g)||[]).length,59);
   const S=a.track.reduce((t,z)=>t+z[2]*z[3],0)/a.track.reduce((t,z)=>t+z[3]*z[3],0);
   assert(Math.abs(S-a.scale)<1.e-5);
   assert(Math.abs(a.base-a.fixed-a.gain)<1.e-5);
   assert.equal(controls['s_'+key]['aria-pressed'],'true');
   assert(controls.scale.textContent.endsWith(Math.abs(a.scale).toFixed(3)));
 }
}
console.log(n,'pair and mask combinations,',skyKeys.length,'orbit models at two display widths,',Object.keys(R.windows).length,'distinct matched windows passed.');
