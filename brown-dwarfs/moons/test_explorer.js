// Run the offline explorer's own script against a small DOM test double.
"use strict";
const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const vm = require("node:vm");
const html = readFileSync(process.argv[2] || "results/explorer.html", "utf8");
const json = html.match(/<script id="catalog" type="application\/json">([\s\S]+?)<\/script>/)[1];
const js = html.match(/<script>([\s\S]+?)<\/script>/)[1];
const nodes = {};
function element() {
  return {
    children: [], attrs: {}, value: "", textContent: "", innerHTML: "",
    setAttribute(key, value) {this.attrs[key] = String(value);},
    addEventListener(key, fn) {this[key] = fn;},
    getBoundingClientRect() {return {left: 0, width: 780};},
    replaceChildren() {this.children = [];},
    appendChild(el) {this.children.push(el);}
  };
}
for (const id of ["catalog","query","filter","order","count","list","info","chart","dot","probe","visitsChart","visitMode","visitRange","visitReadout","visitGuide","visitFocus","visitSignal","visitPeriod","visitCaption"])
  nodes[id] = element();
nodes.catalog.textContent = json;
nodes.filter.value = "bench";
nodes.order.value = "score";
const document = {getElementById(id) {return nodes[id];}, createElement: element};
vm.runInNewContext(js, {document});
assert.match(nodes.info.innerHTML, /2M1510 B/);
assert.match(nodes.info.innerHTML, /3\.99%/);
assert.match(nodes.info.innerHTML, /Combined limited · 93/);
assert.match(nodes.info.innerHTML, /Combined short and long search/);
assert.match(nodes.info.innerHTML, /Eccentricity and orbital phase/);
assert.match(nodes.info.innerHTML, /Simulated recovery at longer periods/);
const items = JSON.parse(json);
assert.equal(items.filter(r=>r.eccentric).length,10);
assert.equal(items.filter(r=>r.astrometry).length,132);
assert.equal(items.filter(r=>r.astrometry?.search==="expanded").length,126);
assert.equal(items.reduce((n,r)=>n+(r.astrometry?.points.length||0),0),7694);
for(const row of items.filter(r=>r.astrometry)){
  assert.equal(row.astrometry.points.length,Number(row.visits));
  for (const point of row.astrometry.points) {
    assert.ok(point[2]>0&&/^[0-9]+$/.test(point[7])&&typeof point[7]==="string");
  }
}
assert.match(nodes.info.innerHTML,/Measured visits and fitted motion/);
for(const mode of ["time","phase","index"]){
  nodes.visitMode.value=mode;
  nodes.visitMode.onchange();
  assert.match(nodes.visitsChart.innerHTML,/id="visitFocus"/);
  assert.ok(!/NaN|undefined|Infinity/.test(nodes.visitsChart.innerHTML));
  nodes.visitRange.value="85";
  nodes.visitRange.oninput();
  assert.match(nodes.visitReadout.textContent,/Visit 85 \/ 85/);
  if(mode!=="phase"){
    nodes.visitsChart.onpointermove({clientX:0});
    assert.match(nodes.visitReadout.textContent,/Visit 1 \/ 85/);
  }
}
assert.equal(items.filter(r=>r.scaleRows).length,126);
assert.equal(items.filter(r=>r.complete?.circular).length,126);
assert.equal(items.filter(r=>r.complete?.eccentric).length,126);
assert.equal(items.filter(r=>r.complete?.joint).length,124);
assert.equal(items.filter(r=>r.complete?.joint?.formal).length,57);
assert.equal(items.filter(r=>r.complete?.joint_eccentric).length,124);
assert.equal(items.filter(r=>r.complete?.joint_eccentric?.formal).length,57);
assert.match(nodes.info.innerHTML,/Joint shapes/);
assert.match(nodes.info.innerHTML,/Relative motion/);
const uniquePairs=new Map();
for(const r of items.filter(r=>r.relative)){
  const pair=r.relative;
  assert.deepEqual([pair.source_id,pair.companion_id].sort(),[r.source_id,r.companion_id].sort());
  assert.equal(pair.points.length,+pair.matched);
  for(const value of [pair.response.target,pair.response.reference]){
    assert.ok(Number.isFinite(+value.response)&&+value.response_sigma>0&&+value.n>=+pair.matched);
  }
  assert.equal(!!pair.circular.formal,!!pair.eccentric.formal);
  assert.ok(+pair.eccentric.score+1.e-7>=+pair.circular.score);
  if(uniquePairs.has(pair.source_id))assert.deepEqual(pair,uniquePairs.get(pair.source_id));
  uniquePairs.set(pair.source_id,pair);
  for(const p of pair.points){
    assert.ok([p[7],p[8]].every(s=>typeof s==="string"&&/^\d+$/.test(s)));
    assert.ok(p[2]>0&&p[1]>=0&&p[1]<=1);
  }
}
assert.equal(items.filter(r=>r.relative).length,116);
assert.equal(uniquePairs.size,102);
const j13 = uniquePairs.get("1566378730380179712");
assert.ok(+j13.response.reference.response < -0.7);
assert.ok(+j13.predictions.reference.error < +j13.predictions.target.error);
assert.match(nodes.info.innerHTML,/Which source carries the signal/);
assert.equal([...uniquePairs.values()].filter(r=>r.circular.formal).length,39);
assert.equal([...uniquePairs.values()].reduce((n,r)=>n+r.points.length,0),5638);
nodes.visitSignal.value="relative";
nodes.visitSignal.onchange();
assert.equal(nodes.visitRange.attrs.max,"83");
assert.match(nodes.visitCaption.innerHTML,/Difference between Gaia/);
for(const mode of ["time","phase","index"]){
  nodes.visitMode.value=mode;
  nodes.visitMode.onchange();
  nodes.visitRange.value="83";
  nodes.visitRange.oninput();
  assert.match(nodes.visitReadout.textContent,/Visit 83 \/ 83/);
  assert.match(nodes.visitReadout.textContent,/ID [0-9]+ minus [0-9]+/);
  assert.ok(!/NaN|undefined|Infinity/.test(nodes.visitsChart.innerHTML));
}
nodes.visitSignal.value="individual";
nodes.visitSignal.onchange();
assert.equal(nodes.visitRange.attrs.max,"85");
assert.match(nodes.visitCaption.innerHTML,/Circular fit/);
assert.match(nodes.info.innerHTML,/Combined survey of 126 candidates/);
assert.equal(items.filter(r=>r.forecasts).length,8);
assert.match(nodes.info.innerHTML,/Blind prediction across time/);
assert.match(nodes.info.innerHTML,/How large would the wobble be/);
assert.match(nodes.info.innerHTML, /Joint fit with the resolved companion/);
assert.match(nodes.info.innerHTML, /posterior predictive searches/);
assert.match(nodes.info.innerHTML, /How much motion can these data support/);
assert.equal(items.filter(r=>r.eccentricPredictive).length,10);
assert.equal(items.filter(r=>r.joint).length,91);
assert.equal(items.filter(r=>r.joint?.formal).length,24);
assert.equal(items.filter(r=>r.jointStatus).length,2);
assert.equal(items.filter(r=>r.floor).length,126);
assert.equal(items.filter(r=>r.blindRecovery).length,126);
assert.equal(items.filter(r=>r.blindRecovery?.some(t=>t.scope==="formal")).length,57);
assert.match(nodes.info.innerHTML,/Blind recovery across all three windows/);
assert.equal(items.filter(r=>r.allShapes).length,93);
assert.equal(items.filter(r=>r.supplement).length,52);
assert.equal(items.filter(r=>r.expanded).length,93+items.filter(r=>r.family==="broad"&&r.state==="search").length);
assert.match(nodes.info.innerHTML,/All periods and eccentricities/);
for (const r of items) {
  assert.equal(typeof r.source_id, "string");
  assert.ok(/^\d+$/.test(r.source_id));
  if (r.capped) {
    assert.ok(r.scenarios.length >= 3);
    assert.ok(Number(r.floor.neptune_folded_score_upper) < Number(r.floor.threshold));
    assert.ok(Number(r.floor.folded_floor_mj) > 0.054);
    if(r.joint) {
      assert.equal(typeof r.joint.companion_id,"string");
      assert.ok(Number(r.joint.wild_union)>0 && Number(r.joint.gaussian_union)>0);
      assert.equal(!!r.joint.formal,r.formal_pair==="True");
    }
    if(r.eccentric)assert.ok(Number(r.eccentricPredictive.single_tail)>0);
    assert.ok(Number(r.optimal.score) + 1e-7 >= Number(r.capped.score));
    assert.ok(Number(r.residual.grid_day) >= 1);
    assert.ok(Number(r.optimal.wild_subday_floor) > 0);
    assert.ok(Number(r.pooled.wild_union) > 0 && Number(r.pooled.wild_union) <= 1);
    assert.ok(["short","two cycles","one cycle"].includes(r.pooled.window));
    assert.ok(Number(r.long_recovery["1_365.25"]) >= 0);
    if (r.tier==="benchmark") assert.ok(Number(r.eccentric.wild_bench) >= Number(r.eccentric.wild_source));
  }
  if (r.open) {
    assert.ok(r.profile.length > 100);
    const peak = Math.max(...r.profile.map(x => x[1]));
    assert.ok(Math.abs(peak - Number(r.open.grid_score)) < 0.0001);
  }
}
for (const [f, n] of Object.entries({bench:7,searched:132,gaia:60,pairs:39,differences:102,global:99,formal:27,clean:70,all:81,near:4,xp:5,ucs:12,review:17,skipped:37,broad:42,control:10,total:188})) {
  nodes.filter.value = f;
  nodes.filter.onchange();
  if(f==="pairs"||f==="differences"){
    assert.match(nodes.count.textContent,/pairs/);
    assert.equal(nodes.visitSignal.value,"relative");
    assert.equal(nodes.order.value,"relative");
  }
  assert.equal(nodes.list.children.length,n);
  for (const b of nodes.list.children) {
    b.onclick();
    assert.equal(b.attrs["aria-current"],"true");
    assert.equal(nodes.list.children.filter(x => x.attrs["aria-current"] === "true").length,1);
    assert.ok(!/NaN|undefined|Infinity/.test(nodes.info.innerHTML));
    if(nodes.info.innerHTML.includes('id="visitsChart"')){
      assert.ok(!/NaN|undefined|Infinity/.test(nodes.visitsChart.innerHTML+nodes.visitReadout.textContent));
      assert.match(nodes.visitReadout.textContent,/Observed residual/);
    }
    if (nodes.info.innerHTML.includes('id="chart"')) {
      assert.match(nodes.chart.innerHTML, /<path/);
      assert.ok(!/NaN|Infinity/.test(nodes.chart.innerHTML));
      const initial = nodes.probe.textContent;
      nodes.chart.pointermove({clientX:32});
      assert.match(nodes.probe.textContent,/1\.0\d+ days/);
      nodes.chart.pointerleave();
      assert.equal(nodes.probe.textContent,initial);
    } else {
      assert.match(nodes.info.innerHTML,/Excluded|Supplementary circular search/);
    }
  }
}
for (const o of ["score","joint","relative","raw","visits","name"]) {
  nodes.order.value = o;
  nodes.order.onchange();
  assert.equal(nodes.list.children.length,188);
}
nodes.query.value = "6212595980924278144";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/2M1510/);
nodes.query.value = "G 196−3 B";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/824017070904063488/);
nodes.query.value = "12224410-3910236";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/HD 107692/);
assert.match(nodes.info.innerHTML,/Limited · 4/);
nodes.query.value = "00463576+6919519";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/Limited · 5/);
assert.match(nodes.info.innerHTML,/1551/);
nodes.query.value = "4111704752338441856";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/957-day/);
assert.match(nodes.info.innerHTML,/One cycle · limited · cap/);
assert.match(nodes.info.innerHTML,/953.40/);
nodes.query.value = "6616442994033876480";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/205\.719-day template/);
assert.match(nodes.info.innerHTML,/Below one day/);
nodes.query.value = "Delorme";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/3\.9 Jupiter masses/);
assert.match(nodes.info.innerHTML,/93-source search/);
assert.match(nodes.info.innerHTML,/of trials at 100 days and <b>—<\/b>/);
nodes.query.value = "2M0215-0929";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/Excluded from/);
nodes.query.value="4898159649876292096";
nodes.query.oninput();
assert.match(nodes.info.innerHTML,/Supplementary sample/);
assert.match(nodes.info.innerHTML,/0428510/);
assert.match(nodes.info.innerHTML,/Neptune power/);
assert.match(nodes.info.innerHTML,/Formal Gaia pairs alone/);
assert.match(nodes.info.innerHTML,/Gaia subset of 57/);
assert.match(nodes.info.innerHTML,/How much motion can these data support/);
nodes.query.value = "unlikely-search-string";
nodes.query.oninput();
assert.equal(nodes.list.children.length,0);
assert.match(nodes.info.textContent,/No matches/);
let route;
const browser = {location:{hash:"#pair-1566378730380179712"},
                 addEventListener(name,fn){if(name==="hashchange")route=fn;}};
vm.runInNewContext(js,{document,window:browser});
assert.equal(nodes.filter.value,"differences");
assert.equal(nodes.visitSignal.value,"relative");
assert.match(nodes.info.innerHTML,/M3 reference/);
assert.match(nodes.info.innerHTML,/145\.99|146\.0/);
assert.match(nodes.info.innerHTML,/href="#source-1566378730380179712"/);
browser.location.hash="#source-5809399363316630912";
route();
assert.equal(nodes.query.value,"5809399363316630912");
assert.match(nodes.info.innerHTML,/2M1633/);
assert.equal(nodes.visitSignal.value,"individual");
browser.location.hash="#pair-6000386835153463680";
route();
assert.equal(nodes.filter.value,"pairs");
assert.equal(nodes.visitSignal.value,"relative");
assert.match(nodes.info.innerHTML,/6000386835164904192/);
const previous=nodes.info.innerHTML;
browser.location.hash="#source-<bad>";
route();
assert.equal(nodes.info.innerHTML,previous);
console.log("Passed offline chart, ID, search, sorting and selection checks for 188 records.");
