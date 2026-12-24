// Exercise the self-contained viewer with no network or browser dependencies.
const fs = require('fs');
const assert = require('assert');
const vm = require('vm');
const html = fs.readFileSync(process.argv[2], 'utf8');
const source=html.match(/<script>([\s\S]+?)<\/script>/)[1];
const nodes = {};
for (const m of html.matchAll(/id="([^"]+)"/g)) {
  assert(!nodes[m[1]]);
  nodes[m[1]]={setAttribute(k,v){this[k]=v}};
}
nodes.threshold.value='10';
nodes.which.value='global';
nodes.example.value='cold';
const page={document:{getElementById(k){assert(nodes[k]);return nodes[k]}}};
vm.runInNewContext(source,page);
const d=vm.runInNewContext('data',page);
const ratio=100*d.models.global.low[9]/d.models.global.n;
assert.strictEqual(nodes.headline.textContent,ratio.toFixed(1)+'%');
assert.strictEqual(nodes.offset.textContent,d.displacement_mas.toFixed(2));
assert.strictEqual(nodes.withheld.textContent,d.withheld_pa.toFixed(2));
assert(nodes.tests.innerHTML.includes('Without SPHERE'));
assert.strictEqual(nodes.day.value,'2027-09-15');
for (const date of vm.runInNewContext('data.dates',page)) {
  nodes.day.value=date;
  nodes.day.onchange();
  const p=d.forecast.nohip[date], q=d.forecast.nosp[date];
  const delta=Math.hypot(p.east_mas[2]-q.east_mas[2],p.north_mas[2]-q.north_mas[2]);
  assert.strictEqual(nodes.distance.textContent,delta.toFixed(1)+' mas');
  let table=nodes.positions.innerHTML;
  let previous='';
  for (const precision of [0,0.2,1,3]) {
    nodes.precision.value=String(precision);
    nodes.precision.onchange();
    assert.notStrictEqual(nodes.sky.innerHTML,previous);
    assert.strictEqual(nodes.positions.innerHTML,table);
    assert(!/NaN|undefined|Infinity/.test(nodes.sky.innerHTML));
    assert(!/NaN|undefined|Infinity/.test(nodes.sign.textContent));
    assert(nodes.sign.textContent.includes('larger angle'));
    previous=nodes.sky.innerHTML;
  }
  assert.strictEqual(nodes.sky.innerHTML.match(/<ellipse/g).length,6);
  assert.strictEqual(nodes.positions.innerHTML.match(/<tr>/g).length,3);
  assert(!/NaN|undefined|Infinity/.test(nodes.sky.innerHTML+nodes.positions.innerHTML));
}
for(const a of ['cold','close','typical']){
  for(const name of ['global','nohip']){
    nodes.example.value=a;
    nodes.which.value=name;
    nodes.example.onchange();
    assert(nodes.numbers.innerHTML.includes('Mutual inclination'));
    for (const i of [0,Math.round(nodes.cursor.max/2),nodes.cursor.max]){
      nodes.cursor.value=i;
      nodes.cursor.oninput();
      assert(!/NaN|undefined|Infinity/.test(nodes.orbit.innerHTML+nodes.numbers.innerHTML));
    }
  }
}
for (let i=1;i<=90;i++) {
  nodes.threshold.value=i;
  nodes.threshold.oninput();
  assert.strictEqual(nodes.fractions.innerHTML.match(/class="track"/g).length,3);
  assert(!/NaN|undefined|Infinity/.test(nodes.fractions.innerHTML+nodes.population.textContent));
}
console.log('Passed viewer checks for 8 dates, 4 precision settings, 6 direct integrations and 90 thresholds.');
