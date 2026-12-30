// Offline functional checks of all choices. Run with node check.js.
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const page=fs.readFileSync(__dirname+'/index.html','utf8');
const nodes={};
for(const [,id] of page.matchAll(/\sid="([^"]+)"/g)){
 assert(!(id in nodes));
 nodes[id]={innerHTML:'',textContent:'',value:'',addEventListener(type,handle){this[type]=handle}};
}
nodes.law.value=page.match(/<option value="([^"]+)" selected>/)[1];
const script=page.match(/<script>([\s\S]*?)<\/script>/)[1];
const env={document:{getElementById(id){assert(id in nodes);return nodes[id]}}};
vm.runInNewContext(script+'\n;globalThis.table=data;',env,{timeout:5000});
assert.equal(nodes.estimate.textContent,'49.9%');
assert.equal(nodes.count.textContent,'No useful upper limit');
const choices=Array.from(page.split('<script>')[0].matchAll(/<option value="([^"]+)"/g)).map(m=>m[1]);
assert.deepEqual(choices.sort(),Object.keys(env.table).sort());
let views=0;
for(const [law,d] of Object.entries(env.table)){
 nodes.law.value=law;nodes.law.change();
 assert.equal(d.rank.length,22);
 assert.equal(new Set(d.rank.map(z=>z[0])).size,22);
 assert(Math.abs(d.rank.reduce((t,z)=>t*(1-z[1]),1)-d.quiet)<1e-11);
 for (const [m,r] of Object.entries(d.models)){
  assert(nodes.method.innerHTML.includes('value="'+m+'"'));
  nodes.method.value=m;nodes.method.change();views++;
  assert.equal(nodes.estimate.textContent,(100*r.hi).toFixed(1)+'%');
  assert.equal(nodes.count.textContent,d.bound===null?'No useful upper limit':(100*d.bound).toFixed(1)+'%');
  assert.equal(nodes.expected.textContent,d.flags.toFixed(2));
  assert.equal(nodes.plot.innerHTML.match(/<polyline.*?points="([^"]+)"/)[1].split(' ').length,201);
  assert.equal(r.cdf.length,201);
  assert.equal(r.cdf[0],0);assert.equal(r.cdf[200],1);
  assert(r.cdf.every((x,i)=>!i||x>=r.cdf[i-1]));
  assert.equal((nodes.leading.innerHTML.match(/class="item"/g)||[]).length,5);
  assert.equal((nodes.others.innerHTML.match(/class="item"/g)||[]).length,17);
  for(const el of Object.values(nodes))assert(!/undefined|NaN|Infinity/.test(el.innerHTML+el.textContent));
 }
}
nodes.law.value='q05to10';nodes.law.change();nodes.method.value='joint';nodes.method.change();
assert.equal(nodes.estimate.textContent,'59.1%');
assert(nodes.warning.textContent.includes('1 system'));
nodes.law.value='q10';nodes.law.change();
assert.equal(nodes.method.value,'nominal');assert.equal(nodes.count.textContent,'64.8%');
assert.equal(views,34);
console.log('Checked '+choices.length+' populations, '+views+' views, all 22 target rows and model fallback.');
