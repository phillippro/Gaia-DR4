/* Minimal DOM used to run the authored inline browser script offline.
   Unit-tests filtering, disclosure controls, resets and CSV extraction.
   No network, browser profile or local server is involved. */
'use strict';
const fs = require('node:fs');
const assert = require('node:assert/strict');
const vm = require('node:vm');
const markup = fs.readFileSync('REPORT.html', 'utf8');
class Element {
 constructor(tag) {
   this.tag=tag;
   this.children=[];
   this.attrs={};
   this.value='';
   this.textContent='';
   this.events={};
 }
 get firstChild() { return this.children[0]; }
 setAttribute(k,v) { this.attrs[k]=v; }
 appendChild(el){this.children.push(el);return el;}
 append(...els){this.children.push(...els);}
 addEventListener(k,fn){this.events[k]=fn;}
 replaceChildren(el){this.children=el.children;}
 focus(){this.focused=true;}
 click(){if(this.onclick)return this.onclick();lastDownload=this.download;}
}
const elements={};
for (const m of markup.matchAll(/\bid="([^"]+)"/g)) elements[m[1]]=new Element(m[1]);
const input=markup.match(/<script type="application\/json" id="rows">([\s\S]*?)<\/script>/)[1];
const source=markup.match(/<script>([\s\S]*?)<\/script>/)[1];
elements.rows.textContent=input;
elements.measurements.textContent=markup.match(/<script type="application\/json" id="measurements">([\s\S]*?)<\/script>/)[1];
const measurements=JSON.parse(elements.measurements.textContent);
const data=JSON.parse(input);
const events={};
let payload,lastDownload;
const env={
 document:{createElement:tag=>new Element(tag),getElementById:id=>elements[id],createDocumentFragment:()=>new Element('fragment')},
 window:{addEventListener:(event,cb)=>events[event]=cb},location:{hash:''},
 URL:{createObjectURL:content=>{payload=content;return 'blob:in-memory';},revokeObjectURL:()=>{}},
 Blob:class{constructor(parts){this.body=parts.join('');}},
 setTimeout:fn=>fn()
};
vm.runInNewContext(source,env,{timeout:4000});
const count=n=>{
 assert.equal(elements.count.textContent,n+' of 140 components');
 assert.equal(elements.matches.children.length,2*n);
 assert.equal(elements.save.disabled,n===0);
};
const select=(k,v)=>{elements[k].value=v;elements[k].events.input();};
count(140);
function downloads(v,p,s,g,l) {
 for(const [key,n,table] of [['velocities',v,'companion_rvs'],['positions',p,'imaging_positions'],['stars',s,'primary_rvs'],['gaiaepochs',g,'gaia_transits'],['masslimits',l,'mass_limits']]){
    if(n===undefined)continue;
    const b=elements[key];
    assert.ok(b.textContent.endsWith('('+n+')'),b.textContent+" expected "+n);
    assert.equal(b.disabled,!n);
    if(!n) continue;
    b.click();
    assert.equal(lastDownload,table+'.csv');
    assert.equal(payload.body.trim().split('\r\n').length,n+1);
 }
}
const newIndi = measurements.imaging_positions.filter(r => ['results/indi_extra.csv','results/fors_epochs.csv'].includes(r.origin)).length;
assert.ok(newIndi>0);
assert.ok(measurements.imaging_positions.some(r=>r.observable==='projected position' && +r.sigma_projected_mas>0));
downloads(56,322+newIndi,924,2469,554);
for (const [group,n] of [['search',132],['extra',8],['focus',6]]) {select('sample',group);count(n);}
select('sample','');
for(const key of new Set(data.map(r=>r.followup))) {
 select('category',key);
 count(data.filter(r=>r.followup===key).length);
}
elements.clear.click();
count(140);
select('query','not-in-the-survey-112233445566');count(0);
downloads(0,0,0,0,0);
select('query','SCR J1845');count(1);downloads(0,15,4,48,168);
select('query','AL 189');count(1);downloads(0,38,undefined,31);
const tr=elements.matches.children[0];
const detail=elements.matches.children[1];
const button=tr.firstChild.firstChild;
button.click();assert.equal(button.attrs['aria-expanded'],'true');
assert.equal(detail.hidden,false);
assert.ok(JSON.stringify(detail).includes('4649547258951535232'));
button.click();assert.equal(detail.hidden,true);
elements.save.click();
assert.equal(lastDownload,'companion-selection.csv');
assert.ok(payload.body.includes('"4649547258951535232"'));
assert.ok(!payload.body.includes('"6412596012147286784"'));
select('query','ε Indi');count(3);downloads(0,38+newIndi,undefined,27,68);
select('query','ε Indi Bb');count(1);downloads(0,38+newIndi,undefined,0,34);
select('query','6412596012147286784');count(1);downloads(0,38+newIndi,undefined,0,34);
select('query','J0844+1208');count(1);downloads(undefined,undefined,undefined,25);
assert.ok(payload.body.includes('"602033301117138432"'));
select('query','2M1633−6808');count(2);downloads(undefined,undefined,undefined,45);
select('query','LUHMAN 16');count(2);downloads(11,36,undefined,undefined,138);
select('query','2M1510 B');downloads(4,7,undefined,undefined,60);
select('query','GJ 1048 B');downloads(7,0,measurements.primary_rvs.filter(r=>r.source_id==='5125414998097353600').length);
select('query','β Cir B');assert.ok(elements.matches.children.length>=2);
select('query','Königstuhl 1');count(1);
elements.clear.click();count(140);
for (let i=0;i<140;i++) {
 const b=elements.matches.children[2*i].firstChild.firstChild;
 b.click();
 const content=JSON.stringify(elements.matches.children[2*i+1]);
 assert.ok(content.includes('results/'+data[i].details));
 const sid=data[i].source_id;
 const n=k=>measurements[k].filter(r=>r.source_id===sid||r.minus_id===sid).length;
 assert.equal(+data[i].rv_records,n('companion_rvs'));
 assert.equal(+data[i].position_records,n('imaging_positions'));
 assert.ok(content.includes(data[i].source_id));
 assert.ok(!content.includes('NaN'));
 assert.equal(content.includes('All mass limits'),n('mass_limits')>0);
}
env.location.hash='#methods';
events.hashchange();
assert.equal(elements.methods.open,true);
const finalDetails=elements.matches.children[1];
const selectOnly=finalDetails.firstChild.firstChild.children.find(c=>c.tag==='dd' && c.firstChild?.tag==='button').firstChild;
selectOnly.click();count(1);assert.equal(elements.query.value,data[0].source_id);
// Exercise direct component selection for the entire programme. Check every
// exported row, including digit-for-digit source and transit identifiers.
const encodeCSV=items=>{
 const row=vals=>vals.map(v=>'"'+String(v).replaceAll('"','""')+'"').join(',');
 return '\uFEFF'+[row(Object.keys(items[0])),...items.map(t=>row(Object.values(t)))].join('\r\n')+'\r\n';
};
let verified=0;
for(const record of data) {
 const id=record.source_id;
 select('query',id);
 count(1);
 elements.save.click();
 assert.equal(payload.body,encodeCSV([record]));
 const stellar=new Set([id,...record.reference_id.split('|').filter(Boolean)]);
 const rvs=new Set(stellar);
 if(id==='602033399901490560')rvs.add('602033301117138432');
 const direct=r=>r.source_id===id||r.minus_id===id;
 const cases=[
   ['velocities','companion_rvs',direct],
   ['positions','imaging_positions',direct],
   ['stars','primary_rvs',r=>stellar.has(r.source_id)],
   ['gaiaepochs','gaia_transits',r=>rvs.has(r.source_id)],
   ['masslimits','mass_limits',r=>r.source_id===id]
 ];
 for (const [key,table,filter] of cases){
   const list=measurements[table].filter(filter);
   const button=elements[key];
   assert.equal(button.disabled,list.length===0);
   assert.ok(button.textContent.endsWith('('+list.length+')'));
   if(list.length) {
     button.click();
     assert.equal(lastDownload,table+'.csv');
     assert.equal(payload.body,encodeCSV(list));
   }
   verified++;
 }
}
assert.equal(verified,700);
console.log('Passed 140 detail rows, 700 data selections, CSV content checks, reset and local navigation.');
