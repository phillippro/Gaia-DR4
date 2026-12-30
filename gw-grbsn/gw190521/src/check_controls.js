/* Optional local unit checks. Creates no browser or files. Simulates only
   the event and measurement properties used by our calculator. */
"use strict";
const path=require("node:path");
const fs=require("node:fs");
const vm=require("node:vm");
const assert=require("node:assert/strict");
const root=path.join(__dirname,"..");
const html=fs.readFileSync(path.join(root,"output/GW190521_calculator.html"),"utf8");
const scripts=[...html.matchAll(/<script id="([^"]+)">([\s\S]*?)<\/script>/g)].map(m=>m[2]);
assert.equal(scripts.length,2);
let width=690;
const nodes={};
for(const [,tag,attrs] of html.matchAll(/<([a-z0-9]+) ([^<>]*\bid="[^"<>]+"[^<>]*)>/g)) {
  if(tag==="script") continue;
  const props=Object.fromEntries([...attrs.matchAll(/([\w-]+)="([^"]*)"/g)].map(m=>[m[1],m[2]]));
  const id=props.id;
  const init=(id==="model"?"point":(id==="contrast"?"primary":props.value));
  assert(!(id in nodes));
  nodes[id]={
    ...props,value:init,init,ev:{},hidden:attrs.includes("hidden"),
    get valueAsNumber(){return this.value===""?NaN:Number(this.value);},
    get validity(){let v=this.valueAsNumber;return {valid:Number.isFinite(v)&&v>=+this.min&&v<=+this.max};},
    setAttribute(key,val){this[key]=val;},
    getBoundingClientRect(){return {width};},
    addEventListener(type,f){this.ev[type]=f;},
    querySelector(text){return {textContent:text};},
    reset(){for(const n of Object.values(nodes))n.value=n.init;}
  };
}
const env={document:{getElementById(id){assert(nodes[id],id);return nodes[id];}},
           window:{addEventListener(type,f){this[type]=f;}}};
vm.runInNewContext(scripts.join("\n"),env,{timeout:2000});
let count=0;
function inspect(){
  const svg=nodes.plot.innerHTML;
  assert(!nodes.results.hidden);
  for(const id of ["cap","rise","targets","plot"]) {
    assert(nodes[id].innerHTML.length>1);
    assert(!/NaN|Infinity|undefined|null/.test(nodes[id].innerHTML));
  }
  assert.equal((svg.match(/<circle /g)||[]).length,2);
  assert.match(svg,/<desc id="chartDesc">/);
  assert(nodes.verdict.textContent.length>3);
  const [, , w, h]=nodes.plot.viewBox.split(" ").map(Number);
  for(const [,x,y] of svg.matchAll(/<text x="([^"]+)" y="([^"]+)"/g)){
    assert(0<+x&&+x<w&&0<+y&&+y<h);
  }
  count+=1;
}
function event(id,value,type="input") {
  const e=nodes[id];
  if(value!==null) e.value=value;
  e.ev[type]({target:e});
}
inspect();
assert(nodes.cap.innerHTML.startsWith("5.54 "));
assert(nodes.verdict.textContent.includes("14.6%"));
assert(nodes.targets.innerHTML.includes("2.18 × 10⁵¹"));
for (const w of [205,270,340,510,734]) {
  width=w;
  env.window.resize();
  for(const [mode,val] of [["point","5.54 "],["binary","18.24 "],["wide","6.43 "]]) {
    event("model",mode,"change");
    event("restore",null,"click");
    assert(nodes.cap.innerHTML.startsWith(val));
    assert.equal(nodes.radiusField.hidden,mode!=="wide");
    if(mode==="wide"){
      event("rhoSlide",.00206);
      assert(nodes.cap.innerHTML.startsWith("18.74 "));
    }
    for(const sample of ["primary","matched","empirical","control","manual"]) {
      event("contrast",sample,"change");
      assert.equal(nodes.sigmaLegend.hidden,["empirical","manual"].includes(sample));
      inspect();
      if(sample==="manual"){
        event("custom",0);
        assert(nodes.results.hidden&&!nodes.error.hidden);
        event("custom",.1);
        inspect();
      }
      for(const [m,l,d] of [[-2,44,1],[3,54,100],[-1.34,47.65,18]]) {
        event("massSlide",m);
        event("lumSlide",l);
        event("distanceSlide",d);
        inspect();
      }
    }
    event("mass","");
    assert(nodes.results.hidden&&!nodes.error.hidden);
    event("restore",null,"click");
    inspect();
    assert(nodes.cap.innerHTML.startsWith(val));
  }
}
if(process.argv.includes("--svg")) {
  width=610;
  event("model","point","change");
  event("restore",null,"click");
  console.log('<svg xmlns="http://www.w3.org/2000/svg" viewBox="'+nodes.plot.viewBox+'">'+nodes.plot.innerHTML+'</svg>');
} else console.log(JSON.stringify({scenarios:count,widths:5,models:3,samples:5}));
