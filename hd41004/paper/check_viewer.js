const assert = require("node:assert");
const fs = require("node:fs");
const vm = require("node:vm");
const html=fs.readFileSync("output/HD41004_Gaia_DR4.html","utf8");
const payload=html.match(/<script id="aldata" type="application\/json">([\s\S]*?)<\/script>/)[1];
const source=html.match(/<script>([\s\S]*?)<\/script>/)[1];
const elements={};
function node(){return {textContent:"",innerHTML:"",attributes:{},dataset:{},addEventListener(n,f){this["on"+n]=f},setAttribute(k,v){this.attributes[k]=v}}}
for(const r of html.matchAll(/ id="([^"]+)"/g))elements[r[1]]=node();
elements.aldata.textContent=payload;
const btns=Array.from(html.matchAll(/ data-mode="([^"]+)"/g),x=>({...node(),dataset:{mode:x[1]}}));
const document={getElementById:id=>elements[id],querySelectorAll:()=>btns,addEventListener(n,f){this["on"+n]=f}};
const context={document,console};
vm.createContext(context);
vm.runInContext(source, context);
const obs=JSON.parse(payload);
assert.equal(obs.rows.length,42);
for (const b of btns){
 b.onclick();
 assert.equal(b.attributes["aria-pressed"],"true");
 for(let i=0;i<42;i++){
  elements.range.oninput({target:{value:String(i+1)}});
  assert.equal(elements.selected.textContent,"Transit "+(i+1)+" of 42");
  assert.ok(elements.sid.textContent.includes(obs.rows[i].transit_id));
  for(let j of ["epochs","sky821","sky963","values","meta","physical"]){
    const s=elements[j].innerHTML;
    assert(!/NaN|undefined|Infinity/.test(s),j);
    assert(s.length>50,j);
  }
 }
}
elements.next.onclick();
assert(elements.next.disabled);
elements.previous.onclick();
assert.equal(elements.range.value,41);
document.onkeydown({target:document,key:"ArrowLeft",preventDefault(){}});
assert.equal(elements.range.value,40);
assert.equal(btns.length,5);
const cat=vm.runInContext("circular(period)",context);
for(const [j,key] of ["released","analytic","corrected"].entries()){
 for(const [i,row] of obs.rows.entries()){
   assert(Math.abs(cat[j].values[i]-row[key+"_signal"])<1e-9);
 }
}
const lines=fs.readFileSync("data/circular_summary.tsv","utf8").trim().split("\n");
const cols=lines.shift().split("\t");
const values=lines.slice(0,3).map(l=>Object.fromEntries(l.split("\t").map((x,i)=>[cols[i],x])));
for(const p of [821,963]){
 elements["test"+p].onclick();
 const v=vm.runInContext("trialFit",context);
 for(const [j,k] of [0,2,1].entries()){
  const target=values[k].base_rms*Math.sqrt(values[k]["power"+p]);
  assert(Math.abs(target-v[j].rms)<1e-8);
 }
}
for(const p of [10,90,365.25,1037.33,50000]){
 elements.days.oninput({target:{value:String(p)}});
 assert(!/NaN|undefined|Infinity/.test(elements.epochs.innerHTML));
 assert.equal(vm.runInContext("testPeriod",context),p);
}
elements.days.oninput({target:{value:"3"}});
assert(elements.trialNote.textContent.length>10);
assert.equal(vm.runInContext("testPeriod",context),50000);
elements.catalogue.onclick();
assert.equal(vm.runInContext("testPeriod",context),obs.period);
assert.equal(elements.trialNote.textContent,"");
btns[1].onclick();assert(elements.periods.hidden);
assert(elements.fitTitle.innerHTML.includes("821 d"));
assert(!/<script[^>]* src|<link.*https|fetch\s*\(/.test(html));
for(const p of [821,963]){
 const rs=obs.rows.map(x=>x["residual_"+p]);
 for(const r of obs.rows){
  const e=r["east_"+p]+r["residual_"+p]*Math.sin(r.h);
  const n=r["north_"+p]+r["residual_"+p]*Math.cos(r.h);
  assert(139-170*e>=44 && 139-170*e<=300 && 186-170*n>=10 && 186-170*n<=266);
  assert(Math.abs(e*Math.sin(r.h)+n*Math.cos(r.h)-r["obs_al_"+p])<1e-10);
 }
 console.log(p,"max residual (mas)",Math.max(...rs.map(Math.abs)));
}
console.log("All 210 combinations, circular refits, navigation and sky projections verified.")
