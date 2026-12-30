/* Dependency-free tests of every control with a minimal element interface.
   Exercises numerical bindings. It does not emulate a browser's layout. */
const fs=require("fs"),vm=require("vm"),assert=require("assert");
const html=fs.readFileSync(__dirname+"/../REPORT.html","utf8");
const htmlIds=[...html.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
assert.equal(new Set(htmlIds).size,htmlIds.length);
class Element {
 constructor(id=''){this.id=id;this.events={};this.dataset={};this.children=[];this.textContent='';this._html='';this.parentNode={parentNode:{}};this.style={setProperty:(k,v)=>this.style[k]=v}}
 set innerHTML(t){
   assert(!/NaN|Infinity|undefined|\[object Object\]/.test(t),this.id+' unrenderable');
   this._html=t;
   if(this.id==='surveybody'){
     this.children=[...t.matchAll(/<tr data-id="([^"]+)"/g)].map(m=>{let e=new Element();e.dataset.id=m[1];e.button=new Element();return e});
   } else if(t.includes('<button'))this.children=[...t.matchAll(/<button/g)].map(()=>new Element());
 }
 get innerHTML(){return this._html}
 querySelector(k){if(k==='button')return this.button;throw Error('unknown query')}
 setAttribute(n,s){this[n]=s}
 addEventListener(n,f){this.events[n]=f}
 fire(k){this.events[k]()}
}
const ids=Object.fromEntries(htmlIds.map(id=>[id,new Element(id)]));
const document={getElementById:x=>{assert(x in ids,x);return ids[x]}};
ids.data.textContent=html.split('id="data">')[1].split('</script>')[0];
const db=JSON.parse(ids.data.textContent);
Object.entries({noise:50,rvError:50,imageError:0,prior:-2,visits:12,mass:.4,subset:'all',query:'',sort:'index'}).forEach(([k,v])=>ids[k].value=String(v));
const src=html.split('<script>')[1].split('</script>')[0];
const context={document};vm.runInNewContext(src,context);
const change=(n,v,k='change')=>{ids[n].value=String(v);ids[n].fire(k)};
for(const btn of [...ids.cdPick.children,...ids.band.children,...ids.clockPick.children,...ids.linePick.children])btn.fire('click');
for(const a of [-3,-2,-1,Math.log10(.5)])change('prior',a,'input');
for(const k of ['index','system','B0','AB_A','Gaia_B']){
 change('sort',k);
 for(const [z,c] of [['both',69],['ranked',86],['special',3],['wide',34],['sloan',10],['star',20],['pairs',25],['caution',db.counts.caution],['all',89]]){
  change('subset',z);assert.equal(ids.surveybody.children.length,c);
  for(const r of ids.surveybody.children)r.fire('click');
 }
}
for(const q of ['β Cir','Beta Cir','ε Indi','6843672087120107264','6412596012148550528','CD−35 2722']){
 change('query',q,'input');assert.equal(ids.surveybody.children.length,1,q);
}
change('query','no matches 9999999999999','input');assert.equal(ids.surveybody.children.length,0);
change('query','HD 206893','input');assert.equal(ids.surveybody.children.length,1);
assert.equal(db.hold.length,13);assert.equal(db.sweep.length,1664);assert.equal(db.profiles.length,8);
for(const k of db.profiles){
 change('profilePick',k.key);change('prior',-2,'input');
 assert(ids.profileRead.innerHTML.includes(k.note));
}
for(const k of db.pairs){change('pairPick',k.key);assert(ids.pairRead.innerHTML.includes(k.name))}
for(const k of db.hold){
 change('trackStar',k.hd);
 for(const v of ['paired','resid']){
  change('trackMode',v);
  assert.equal((ids.motion.innerHTML.match(/<circle /g)||[]).length,(v==='resid'?1:2)*k.n);
 }
}
for(const q of db.sweep){
 for(const [i,key]of ['trackStar','trialP','trialAmp','trialNoise'].entries())ids[key].value=String(q[i]);
 ids.trialP.fire('change');
 assert(ids.sweepRead.innerHTML.includes((100*q[8]).toFixed(1)+'%'));
}
for(const k of Object.keys(db.lum))change('lumPick',k);
for(const n of [0,1,2])change('whichPred',n);
for(const r of db.forecast){change('rvError',r.formal);change('imageError',r.sd);assert(ids.planning.innerHTML.includes((100*r.B_TP1_mid).toFixed(1)+'%'))}
for(const r of db.programs){
 for(const [i,k] of ['simhost','period','mass','visits','noise'].entries())ids[k].value=String(r[i]);
 ids.noise.fire('change');assert(ids.simread.innerHTML.includes((100*r[6]).toFixed(1)+'%'));
 assert(r[6]<=r[5]&&r[8]<=r[7]&&r[10]<=r[9]&&r[13]<=r[6]&&r[6]<=r[14]);
}
let nWide=0;
for(const [k,a] of Object.entries(db.added.wide)){
 change('wideKey',k);
 for(const [tag,t] of Object.entries(a.trials)){
  const [s,p,m]=tag.split('_');
  ids.widePeriod.value=p;ids.wideMass.value=m;change('wideNuisance',s);
  assert(ids.wideRead.innerHTML.includes(Math.round(t[5]*2048)+' of 2,048'));
  nWide++;
 }
}
assert.equal(nWide,1836);
for(const a of db.added.aliases){
 change('apInput',a.kind);change('apVisits',a.vis);
 assert(ids.apPlot.innerHTML.includes((a.final_fraction*100).toFixed(3)+'%'))
}
for(const [side,arr]of[['a',db.added.field],['b',db.added.optical]])for(const t of arr)change('moreField',side+t.id);
for(const t of db.added.timing){
 change('dipKey',t.id);
 let num=0;
 for(const [k,w]of Object.entries(t.sky)){
  const [weight,e,m]=k.split('_');
  ids.dipOrbit.value=e;ids.dipMass.value=m;change('dipWeight',weight);
  assert(ids.dipRead.innerHTML.includes(w.joint_bothA_min.toFixed(4)));
  num++;
 }
 assert.equal(num,28)
}
for(const a of db.added.contrast){
 change('localTemplate',a.code);change('surfaceCap',a.cap);
 assert(ids.surfaceRead.innerHTML.includes(a.zero.loss.toFixed(2)))
}
change('query','J1316','input');assert.equal(ids.wideKey.value,'w33');
change('query','J1351','input');assert.equal(ids.wideKey.value,'w23');
for(const id of ['apPlot','dipPlot','widePlot','surfacePlot','distribution','heroRV','channels','sweepPlot','motion','pairPlot','profilesPlot','clockPlot','linePlot','k1plot','glplot','rvpred','simplot'])assert(ids[id].innerHTML.includes('<svg'),id);
console.log('Passed',htmlIds.length,'IDs,',db.survey.length,'targets,',db.programs.length,'programs,',db.forecast.length,'forecasts,',db.lum?Object.keys(db.lum).length:0,'benchmark modes');
let nc=0,ng=0;
for(const [program,o] of Object.entries(db.sum.plans)){
 change('sumDates',program);
 for(const [key,v]of Object.entries(o.data)){
  const [sd,i]=key.split('_');
  ids.sumLoss.value=i;change('sumError',sd);
  assert(ids.sumCD.innerHTML.includes((100*v.target[0]).toFixed(1)+'%'));
  if(i!=='-1')assert(ids.sumWindow.innerHTML.includes('Lost '+db.sum.dates[i]));
  nc++;
 }
}
for(const [k,v]of Object.entries(db.sum.grid)){
 const [h,plan,a,b,p]=k.split('_');
 ids.eachName.value=h;ids.eachPeriod.value=p;ids.eachDesign.value=plan;ids.eachError.value=a+'_'+b;
 for(const m of ['04','1']){
  change('eachMass',m);
  const r=v[m==='04'?4:5];
  if(r[2]>=500)assert(ids.eachDetails.innerHTML.includes((100*r[6]).toFixed(1)+'%'));
  else assert(ids.eachText.innerHTML.includes('Too few eligible'));
  if(r[3]>=500)assert(ids.eachDetails.innerHTML.includes((100*r[11]).toFixed(2)+'%'));
  else assert(!ids.eachDetails.innerHTML.includes('Matched planet'));
  ng++;
 }
}
assert.equal(nc,333);assert.equal(ng,3528);
console.log('Passed simultaneous astrometry',nc,'weather cases and',ng,'injection choices');
let nb=0,nep=0,npk=0,nsp=0,ncal=0;
for(const [period,g]of Object.entries(db.measured.control)){
 change('boundPeriod',period);nb++;
 assert(ids.boundDetail.innerHTML.includes(g[0][1].toFixed(3)+' Mⱼ'));
}
for(const [id,g] of Object.entries(db.measured.scans)){
 for(const key of ['same','absent']){
  ids.peakTarget.value='t'+id;change('peakChoice',key);npk++;
  assert(ids.peakDetail.innerHTML.includes((g[key][7]*100).toFixed(2)+'%'));
 }
}
for(const [id,d]of Object.entries(db.measured.eps)){
 for(const [days,z]of Object.entries(d))for(const comp of ['Ba','Bb']){
  ids.indiVersion.value=id;ids.indiDays.value=days;change('indiSide',comp);nep++;
  assert(ids.indiInfo.innerHTML.includes(z[comp][2].toFixed(2)+' Mⱼ'));
 }
}
for(const [key,g]of Object.entries(db.measured.sched)){
 const [name,mass,period,offset]=key.split('_');
 ids.aliasName.value=name;ids.aliasMass.value=mass;ids.aliasPeriod.value=period;ids.aliasShift.value=offset;
 for(const idx of [1,14]){
  change('aliasCut',String(idx));nsp++;
  if(g.three[1]<500)assert(ids.aliasPlot.innerHTML.includes('Too few eligible'));
  else for(const p of Object.keys(g)){
   assert(ids.aliasDetail.innerHTML.includes((100*g[p][idx===1?3:5]).toFixed(1)+'%'));
  }
  for(const p of Object.keys(g)){
   change('aliasPlan',p);ncal++;
   const seq=db.measured.dates[name+'_'+p];assert.equal(seq.length,16);
   assert(ids.aliasDates.innerHTML.includes(seq[0]) && ids.aliasDates.innerHTML.includes(seq[15]));
  }
 }
}
assert.deepEqual([nb,npk,nep,nsp,ncal],[5,32,380,896,3584]);
console.log('Passed',nb,'channel comparisons,',npk,'peaks,',nep,'dwarf controls,',nsp,'blind choices,',ncal,'calendar previews');
let nf=0,nz=0;
for(const [j,q]of Object.entries(db.measured.examples)){
 change('orbitExample',j);nf++;
 assert(ids.orbitInfo.innerHTML.includes(q.duration[2].toFixed(5)+' au'));
 assert(ids.orbitBars.innerHTML.includes('Combined score'));
}
for(const [p,q]of Object.entries(db.measured.sensitivity)){
 ids.orbPlan.value=p;
 for(const [i,s]of [10,20,30,50,75,100,150].entries()){
  change('orbSigma',String(s));nz++;
  for(const a of Object.values(q))assert(ids.orbPower.innerHTML.includes((100*a[i+1]).toFixed(1)+'%'));
 }
}
for(const [key,q]of Object.entries(db.measured.diffs)){
 const [mass,period,offset]=key.split('_');
 ids.aliasName.value='206893';ids.aliasMass.value=mass;ids.aliasPeriod.value=period;ids.aliasShift.value=offset;
 for(const i of [1,14]){
  change('aliasCut',String(i));assert(!ids.relativePanel.hidden);
  for(const r of Object.values(q))if(r[1]>=500)assert(ids.relativeCompare.innerHTML.includes((100*r[i===1?3:5]).toFixed(1)+'%'));
 }
}
assert.equal(nf,10);assert.equal(nz,35);
console.log('Passed',nf,'interacting examples,',nz,'precision choices and 64 B-c recovery settings');
let nv=0;
for(const [k,g]of Object.entries(db.measured.velocity)){
 ids.rvDesign.value=k;
 for(const [sig,q] of Object.entries(g.rows))for(let e=0;e<5;e++){
  ids.rvNoise.value=sig;change('rvEcc',String(e));nv++;
  assert(ids.rvRates.innerHTML.includes((100*q[7+e]).toFixed(1)+'%'));
  for(const [date,w]of g.weights)assert(ids.rvTimes.innerHTML.includes(date));
  assert(ids.rvValues.innerHTML.includes('Case 24'));
 }
}
assert.equal(nv,180);console.log('Passed',nv,'velocity settings');
let biasCases=0;
for(const [key,b] of Object.entries(db.measured.bias))for(const [sig,r]of Object.entries(b.grid)){
 ids.biasD.value=key;change('biasNoise',sig);
 assert(ids.biasCompare.innerHTML.includes((100*r[0]).toFixed(2)+'%'));
 assert(ids.biasCompare.innerHTML.includes((100*r[5]).toFixed(1)+'%'));
 assert(ids.biasLimits.innerHTML.includes(b.error.toFixed(1)+' m/s'));
 assert(ids.biasLimits.innerHTML.includes(r[3].toFixed(1)+' m/s'));
 assert.equal(ids.biasOutcome.textContent.includes('do not all reach'),r[5]<.9);
 biasCases++;
}
assert.equal(biasCases,32);console.log('Passed',biasCases,'velocity bias settings');
