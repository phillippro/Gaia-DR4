// Lightweight check of the interactive calculation with a minimal local DOM.
const fs=require('fs'), vm=require('vm'), assert=require('assert');
const file=fs.readFileSync('orbital-tilts.html','utf8');
const ids=[...file.matchAll(/id="([^"]+)"/g)].map(r=>r[1]);
class Element {
  constructor(){
    this.style={};this.classList={toggle:()=>{}};this.children={};this.events={};
    this.rows=[];this.attributes={};
  }
  querySelector(key){return this.children[key]||(this.children[key]=new Element());}
  append(child){this.rows.push(child);}
  setAttribute(k,v){this.attributes[k]=v;}
  removeAttribute(k){delete this.attributes[k]}
  addEventListener(k,f){this.events[k]=f}
}
const root=new Element(),win=new Element();
win.openai={setWidgetState:s=>{win.saved=s;return Promise.resolve()}};
const doc={
 getElementById(k){assert(ids.includes(k));return root;},
 createElement(t){assert(t==='tr');const e=new Element();e.cells=[0,1,2,3].map(()=>new Element());return e;}
};
const script=file.split('<script>')[1].split('</script>')[0];
vm.runInNewContext(script,{document:doc,window:win});
for(const k of Object.keys(root.children)){assert(ids.includes(k.slice(1)),k);}
const find=k=>root.children['#gp9-'+k];
assert.equal(find('body').rows.length,9);
const preset=(mode,value)=>{
  find('mode').value=mode;
  find('mode').events.change();
  assert(find('rank').textContent.endsWith(value),find('rank').textContent);
  assert.equal(find('nhead').hidden,mode==='data');
  console.log(mode,find('rank').textContent);
};
preset('data','0.02');preset('zero','0.65');preset('down','−1.00');preset('up','1.00');
const target=find('body').rows[8], slider=target.querySelector('input');
slider.valueAsNumber=0;slider.events.input();slider.events.change();
assert(Math.abs(parseFloat(target.querySelector('.levelvalue').textContent)-7.35)<.051);
assert(!find('rank').textContent.endsWith('1.00'));
const saved=win.saved;
const output=find('rank').textContent;
console.log('Adjusted WASP-8',target.querySelector('.levelvalue').textContent,output);
preset('data','0.02');
win.events['openai:set_globals']({detail:{globals:{widgetState:saved}}});
assert.equal(find('rank').textContent,output);
console.log('Restored saved values');
