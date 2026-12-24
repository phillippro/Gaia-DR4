/* Offline regression tests for the forecast, all instrument modes and link state. */
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const file=process.argv[2]||'results/imaging/explore.html';
const html=fs.readFileSync(file,'utf8');
const elements={};
for(const [,tag,attrs,id] of html.matchAll(/<(\w+)([^>]*?\bid="([^"]+)"[^>]*?)>/g)){
  elements[id]={value:(attrs.match(/value="([^"]+)"/)||[])[1],handlers:{},
    addEventListener(k,f){this.handlers[k]=f},
    setAttribute(k,x){this[k]=x},clientWidth:660,
    getBoundingClientRect(){return {width:this.clientWidth,left:0}}};
}
const ctx=vm.createContext({
  document:{getElementById(id){return elements[id]}},console,atob,URLSearchParams,
  location:{search:'',protocol:'https:'},window:{addEventListener(){}},
  history:{replaceState(state,title,path){ctx.location.search=path}}
});
function run(cmd){return vm.runInContext(cmd,ctx,{filename:file,displayErrors:false})}
run(html.split('<script>')[1].split('</script>')[0]);
function change(id,value,event='input'){
  elements[id].value=String(value);
  elements[id].handlers[event]();
}
function val(id){return parseFloat(elements[id].textContent)}
function near(id,expected,amt=.55){assert(Math.abs(val(id)-expected)<amt,id+' = '+val(id))}
function validate(){
  for(const chart of ['chart','brightness']){
    assert(!/NaN|undefined|Infinity/.test(elements[chart].innerHTML));
    assert.equal((elements[chart].innerHTML.match(/<path/g)||[]).length,chart==='chart'?3:2);
  }
  assert(run('result.every(([p,f])=>p>=0&&p<=f&&f<=1)'));
  assert(run('rand>=0&&rand<=1'));
}
validate();
assert.equal(run('N'),32768);
near('yearValue',2035);near('passes',83.7);near('unknown',52.86,.15);
console.log('Default',elements.readout.textContent,elements.passes.textContent);
change('outer','1.44');near('passes',57.02);near('unknown',27.43,.15);
assert(elements.takeaway.textContent.includes('misses'));
change('outer','2');change('preset','s','change');
near('passes',34.6);near('unknown',17.8,.15);
change('contrast','1e-7');near('passes',0,.05);near('unknown',0,.05);
change('preset','r','change');assert(elements.readout.textContent.includes('7.64'));
change('contrast','1e-10');change('inner','.65');change('albedo','.2');change('radius','6');
assert.equal(elements.preset.value,'custom');
for(let i=0;i<=64;i++){change('date',i);validate()}
elements.chart.handlers.click({clientX:47});near('yearValue',2027);
elements.chart.handlers.click({clientX:641});near('yearValue',2043);
const url=ctx.location.search;
assert(url.includes('radius=6')&&url.includes('albedo=.2'));
elements.reset.handlers.click();near('passes',83.7);near('yearValue',2035);
run('loadQuery('+JSON.stringify(url)+')');
near('radiusValue',6);near('albedoValue',.2,.001);near('yearValue',2043);
for(const [mode,snr,wave] of [['wide575','1.38','0.438'],['wide825','0.27','0.070'],['narrow575','1.16','0.438']]){
  run('loadQuery("?mode='+mode+'&year=2027.5")');
  validate();
  assert.equal(elements.albedoValue.textContent,wave);
  assert(elements.summary.textContent.includes(snr));
  assert(elements.contrastBox.hidden&&!elements.hoursBox.hidden);
  assert(elements.takeaway.textContent.includes('misses'));
  console.log(mode,elements.angular.textContent,elements.summary.textContent);
  assert(run('result.every(([p])=>p===0)&&rand===0'));
  for(const t of ['25','100','floor']){
    change('hours',t);validate();assert(run('result.every(([p])=>p===0)&&rand===0'));
  }
  change('radius',12);change('albedo',.58);
  assert(run('result.some(([p])=>p>0)&&rand>0'));
  const p=run('result.map(r=>r[0])');
  change('hours','100');
  const q=run('result.map(r=>r[0])');
  change('hours','25');
  const r=run('result.map(r=>r[0])');
  assert(p.every((x,i)=>x>=q[i]&&q[i]>=r[i]));
  const saved=ctx.location.search;
  run('loadQuery('+JSON.stringify(saved)+')');
  assert.deepEqual(JSON.parse(run('JSON.stringify(result.map(z=>z[0]))')),Array.from(r));
  const rows=run('csvContent()').trim().split('\r\n');
  assert.equal(rows.length,66);
  assert(rows[1].startsWith('2027,'+mode+',25,12,0.58,'));
  assert(rows.every(row=>row.split(',').length===11));
}
run('loadQuery("?mode=roman&year=2027.5")');
assert.equal(elements.mode.value,'wide575');near('yearValue',2027.5,.001);
run('loadQuery("?mode=invalid&year=NaN&outer=7&radius=999&contrast=1&albedo=abc")');
near('yearValue',2035);near('passes',83.7);assert.equal(elements.mode.value,'ideal');
for(const width of [255,308,352,407,700,900]){
  elements.brightness.clientWidth=elements.chart.clientWidth=width;
  run('draw();plotBrightness()');validate();
}
console.log('Passed controls, 65 dates, Roman modes, exposures, exported rows, mobile chart sizes and link round trips.');
