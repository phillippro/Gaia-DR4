'use strict';
const $=id=>document.getElementById(id);
const db=JSON.parse($('data').textContent);
const colors=['#006c67','#334f7e','#ae4c27'],ink='#142d40',muted='#607483',grid='#d7e1dc',teal=colors[0],orange=colors[2];
const escapeText=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fix=(x,n=2)=>Number(x).toFixed(n).replace(/^-/, '−');
const factor=x=>x==null?'—':x>=1000?Math.round(x).toLocaleString('en-US'):fix(x,x>10?1:x<0.1?3:2);
const pct=(x,n=1)=>fix(100*x,n)+'%';
const val=(x,unit='')=>'<span class="value">'+x+'</span> '+unit;
const def=(title,x)=>'<div class="defrow"><span>'+title+'</span><strong>'+x+'</strong></div>';
const card=(title,x,small)=>'<div><span class="minor">'+title+'</span><span class="vr">'+x+'</span><small>'+small+'</small></div>';
const ln=(x,y,a,b,color=grid,w=1,dash='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+a+'" y2="'+b+'" stroke="'+color+'" stroke-width="'+w+'" stroke-dasharray="'+dash+'"/>';
const txt=(x,y,s,align='start',cls='')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+align+'" class="'+cls+'">'+escapeText(s)+'</text>';
const rect=(x,y,w,h,c,r=2,o=1)=>'<rect x="'+x+'" y="'+y+'" width="'+Math.max(0,w)+'" height="'+h+'" rx="'+r+'" fill="'+c+'" fill-opacity="'+o+'"/>';
const dot=(x,y,r,c,title='')=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'"><title>'+escapeText(title)+'</title></circle>';
function svg(id,w,h,label,content){
 const view='<svg xmlns="http://www.w3.org/2000/svg" role="img" viewBox="0 0 '+w+' '+h+'" aria-label="'+escapeText(label)+'">'+content+'</svg>';
 if(/NaN|Infinity|undefined/.test(view))throw new Error('Invalid chart '+id);
 $(id).innerHTML=view;
}
function options(id,labels,value){
 const el=$(id);
 el.innerHTML=Object.entries(labels).map(([k,name])=>'<option value="'+escapeText(k)+'">'+escapeText(name)+'</option>').join('');
 el.value=String(value);
}
function selector(id,items,active,action){
 const t=$(id);
 t.innerHTML=items.map(s=>'<button type="button">'+escapeText(s)+'</button>').join('');
 const set=i=>{[...t.children].forEach((e,j)=>e.setAttribute('aria-pressed',String(j===i)));action(i)};
 [...t.children].forEach((e,i)=>e.addEventListener('click',()=>set(i)));set(active);
}
function velocities(){
 const x=b=>49+(b-2460210)*432/846,y=v=>117-v*.246;
 let s='';
 for(const v of [-400,-200,0,200,400])s+=ln(49,y(v),486,y(v),v===0?'#92a8b3':grid,1,v===0?'4 4':'')+txt(40,y(v)+4,fix(v,0),'end');
 for(const [b,t] of [[2460310.5,'Jan 2024'],[2460492.5,'Jul'],[2460676.5,'Jan 2025'],[2460857.5,'Jul'],[2461030.5,'Dec']]){
  s+=txt(x(b),239,t,'middle');
 }
 for(const v of db.rv){
  const px=x(v.bjd),py=y(v.velocity),a=y(v.velocity-v.sd),b=y(v.velocity+v.sd);
  s+=ln(px,b,px,a,'#538884',1.3)+ln(px-2.5,a,px+2.5,a,'#538884')+ln(px-2.5,b,px+2.5,b,'#538884')+dot(px,py,3.55,teal,v.date+'   '+fix(v.velocity,1)+' ± '+fix(v.sd,1)+' m/s');
 }
 svg('heroRV',505,250,'Twenty-two radial velocities of CD−35 2722 B with internal uncertainties in metres per second',s);
}
let activeCD=0;
function prior(){
 const p=Math.min(.5,10**Number($('prior').value)),r=db.profiles.find(a=>a.key===$('profilePick').value),v=p*r.mixed/(1-p+p*r.mixed);
 $('priorLabel').textContent=pct(p,p<.01?2:1);$('prior').setAttribute('aria-valuetext',$('priorLabel').textContent);
 $('post').innerHTML='<strong>'+pct(v,v<.01?3:1)+'</strong> with '+escapeText(r.name.toLowerCase());
}
function displayCD(i){
 activeCD=i;
 const d=db.cd[i],x=v=>38+480*Math.log(v/75)/Math.log(265/75),mx=Math.max(...db.cd.flatMap(a=>a.density.map(p=>p[1]))),y=v=>207-v/mx*155;
 let s='';
 for(const p of [80,100,120,150,170,200,250])s+=ln(x(p),39,x(p),207)+txt(x(p),227,p,'middle');
 for(const [lo,hi,c] of [[104,123,orange],[150,200,teal]])s+=rect(x(lo),37,x(hi)-x(lo),170,c,0,.055);
 s+=txt(38,19,'104–123 days','start','bold')+txt(510,19,'150–200 days','end','bold');
 s+=ln(38,207,518,207,muted);
 for(const j of [0,1,2].filter(a=>a!==i).concat([i])){
  const q=db.cd[j].density.filter(a=>a[0]>=75&&a[0]<=265),line=q.map(([a,b])=>fix(x(a)).replace('−','-')+','+fix(y(b)).replace('−','-')).join(' L ');
  const c=colors[j];
  if(i===j)s+='<path d="M '+line+' L '+x(q[q.length-1][0])+' 207 L '+x(q[0][0])+' 207 Z" fill="'+c+'" opacity=".12"/>';
  s+='<path class="curve" stroke="'+c+'" stroke-width="'+(i===j?2.9:1.5)+'" stroke-opacity="'+(i===j?1:.46)+'" fill="none" d="M '+line+'"/>';
 }
 s+=txt(277,254,'Period in days · logarithmic scale','middle');
 svg('distribution',548,264,'Posterior probability per equal log-period bin. The chosen reduction is highlighted.',s);
 $('densityNote').textContent='Detail of 75–265 days from a 10–800 day search. The bold curve shows the selected extraction. The vertical scale is common to all three smoothed distributions.';
 $('cdFocus').innerHTML='<small>Evidence for B, allowing for a planet on A</small><div class="value">'+factor(d.BF_mixed)+'×</div><p>'+factor(d.BF_mixed_min)+' to '+factor(d.BF_mixed_max)+' across repeated calculations.</p><p>B / 0 &nbsp; '+factor(d.BF_B0)+' &nbsp; · &nbsp; AB / A &nbsp; '+factor(d.BF_AB_A)+'</p>';
 $('cdStats').innerHTML=card('Period',fix(d.Pb50,1)+' d',fix(d.Pb16,1)+'–'+fix(d.Pb84,1)+' d')+card('Satellite mass',fix(d.ms50,2)+' M<sub>J</sub>',fix(d.ms16)+'–'+fix(d.ms84)+' Jupiter masses')+card('Reflex semimajor axis',fix(d.alphaB50*1000,0)+' µas','16th–84th percentiles apply to period and mass')+card('Short alias',pct(d.alias110,d.alias110<.01?2:1),'Probability between 104 and 123 days');
 $('cdReason').textContent='In the 22-night test, adding sky measurements changes the Bayes factor by a multiplier of '+fix(Math.exp(d.ln_sky),3)+'. The inferred radial velocity semiamplitude on B is '+fix(d.Kb50,0)+' m/s in the 24-night fit.';
}
let picked='206893';
function target(t){
 const x=t.input||{},gaia=t.Gaia_B>0?'Both absolute tracks':'Absolute track of A';
 let g='<div class="kicker green">'+gaia+'</div><h3>'+escapeText(t.system)+'</h3>';
 g+=def('Period range',t.period_days+' d')+def('Gaia transits',t.Gaia_A+' / '+t.Gaia_B);
 if(t.B0!=null)g+=def('Satellite / known system',factor(t.B0))+def('Adding B after A',factor(t.AB_A));
 g+='<p class="minor">'+escapeText(t.definition)+'</p><p>'+escapeText(t.note)+'</p>';
 if(Number(t.numeric_check)&&t.B0!=null)g+='<p class="warn">† At least one factor is sensitive to numerical resolution.</p>';
 g+='<div class="minor">Gaia DR4 '+escapeText(t.against_primary)+' &nbsp; <code>'+escapeText(t.A_id)+'</code></div>';
 if(t.B_id)g+='<div class="minor">Gaia DR4 '+escapeText(t.companion)+' &nbsp; <code>'+escapeText(t.B_id)+'</code></div>';
 if(!Number(t.scientific_rank))g+='<p class="warn">‡ Interpreted separately from the reference rankings.</p>';
 const w=db.added.wide[t.id];
 if(w)g+=def('Gaia visits paired across A and B',w.paired)+def('Primary velocities',w.nrv)+'<p><a href="#follow">View the selected injection test ↓</a></p>';
 if(t.id==='w23'||db.added.field.some(a=>a.id===t.id)||db.added.optical.some(a=>a.id===t.id))g+='<p><a href="#sloan">See the additional spectra ↓</a></p>';
 if(t.id==='w33')g+='<p><a href="#dips">Check the transit timing ↓</a></p>';
 if(t.id==='cd')g+='<p><a href="#cd">Check the line-shape alternatives ↗</a></p>';
 g+='<p><a href="'+escapeText(t.source)+'">Source table ↗</a> &nbsp; <a href="results/overview.csv">Selection ↗</a></p>';
 $('target').innerHTML=g;
}
function normal(s){return s.toLowerCase().replace(/β/g,'beta').replace(/ε/g,'epsilon').normalize('NFD').replace(/[^a-z0-9]/g,'')}
function survey(){
 const q=normal($('query').value),z=$('subset').value,k=$('sort').value;
 const rows=db.survey.filter(r=>[r.system,r.id,r.A_id,r.B_id||''].some(a=>normal(a).includes(q))&&(z==='all'||(z==='both'&&r.Gaia_B>0)||(z==='star'&&r.Gaia_B===0)||(z==='caution'&&r.B0!=null&&Number(r.numeric_check))||(z==='pairs'&&db.pairs.some(x=>x.key===r.id))||(z==='ranked'&&+r.scientific_rank===1)||(z==='special'&&+r.scientific_rank===0)||(z==='wide'&&db.added.wide[r.id])||(z==='sloan'&&(r.id==='w23'||db.added.field.some(a=>a.id===r.id)||db.added.optical.some(a=>a.id===r.id)))));
 if(k==='system')rows.sort((a,b)=>a.system.localeCompare(b.system));
 else if(k!=='index')rows.sort((a,b)=>b[k]-a[k]);
 $('count').textContent=rows.length+' of '+db.survey.length+' systems';
 let html='';
 for(const t of rows)html+='<tr data-id="'+t.id+'"><td><button type="button">'+escapeText(t.system)+(t.B0!=null&&Number(t.numeric_check)?' †':'')+(+t.scientific_rank?'':' ‡')+'</button></td><td>'+t.Gaia_A+' / '+t.Gaia_B+'</td><td>'+factor(t.A0)+'</td><td>'+factor(t.B0)+'</td><td>'+factor(t.AB_A)+'</td></tr>';
 if(!rows.length)html='<tr><td colspan="5">No matches. Change the name or coverage filter.</td></tr>';
 $('surveybody').innerHTML=html;
 if(!rows.length){$('target').textContent='No target selected.';return}
 const choose=t=>{
  picked=t.id;
  for(const el of $('surveybody').children){
   const active=el.dataset.id===picked;el.dataset.active=String(active);
   el.querySelector('button').setAttribute('aria-pressed',String(active));
  }
  target(t);
  if(typeof selectSurveyTest==='function'&&$('wideKey').value)selectSurveyTest(t.id)
 };
 [...$('surveybody').children].forEach((a,i)=>a.addEventListener('click',()=>choose(rows[i])));
 const prev=rows.find(t=>t.id===picked);
 choose(prev||rows[0]);
}
function benchmarks(){
 let s='',x=n=>15+(Math.log10(n)+.4)*47;
 db.curve.slice(0,3).forEach((a,i)=>{
  const y=18+i*56;
  s+=txt(3,y,['Straight line','Add correlations','Also allow curvature'][i])+txt(274,y,factor(a.BF_binary0),'end','bold')+rect(4,y+9,267,7,'#e1eae7')+rect(Math.min(x(1),x(a.BF_binary0)),y+9,Math.abs(x(a.BF_binary0)-x(1)),7,teal)+ln(x(1),y+5,x(1),y+21,muted);
 });
 s+=txt(3,181,'Tick marks ratio 1 · log scale');svg('k1plot',280,194,'Sensitivity of the binary interpretation of Königstuhl 1 B',s);
 const pos=m=>8+(m-66.0)*40.5,g=db.glOuter;
 s=rect(pos(g.MB16),4,pos(g.MB84)-pos(g.MB16),156,'#f9e9dd')+ln(pos(g.MB50),4,pos(g.MB50),160,orange,1.5,'4 4');
 db.gl.forEach((a,i)=>{
  const y=18+i*55;
  s+=txt(3,y,['Apr 2024','Dec 2024','Feb 2025'][i]+' · '+a.files+' files')+txt(204,y,fix(a.M50_mid),'end','bold')+ln(pos(a.M16_mid),y+17,pos(a.M84_mid),y+17,teal,3)+dot(pos(a.M50_mid),y+17,5,teal);
 });
 s+=txt(3,181,'Outer mass · '+fix(g.MB50,1)+' [ '+fix(g.MB16,1)+' – '+fix(g.MB84,1)+' ]');
 svg('glplot',280,194,'Inferred pair mass with the cumulative data through each date',s);
 const names={extended:'All HST visits',base:'Early HST visits, Gaussian',robust:'Early HST visits',replay:'Remeasured HST only',exstrict:'All visits, strict Gaia',strict:'Early visits, strict Gaia',gaia:'Gaia only',noRV:'Imaging and Gaia',mix:'Mixture for Gaia outliers',alias:'200–230 days',Bpeak:'43–49 days',Apeak:'27–30 days'};
 options('lumPick',Object.fromEntries(Object.entries(names).filter(([k])=>k in db.lum)),'extended');
 const update=()=>{let t=db.lum[$('lumPick').value];
 $('lumStats').innerHTML=def('Gaia A / B',t.n_A+' / '+t.n_B)+def('A / 0',factor(t.BF_A0))+def('B / 0',factor(t.BF_B0))+def('AB / A',factor(t.BF_AB_A))};
 $('lumPick').addEventListener('change',update);update();
}

function planning(){
 const rv=Number($('rvError').value),sz=Number($('imageError').value),q=db.forecast.find(r=>r.formal===rv&&r.sd===sz);
 const all=[...new Set([...q.dates,...q.images])].sort(),month='Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split(' ');
 $('dates').innerHTML=all.map(date=>{
  const v=db.calendar[date],sky=q.images.includes(date),spec=q.dates.includes(date),d=date.split('-');
  return '<div class="cal'+(sky?' astro':'')+'"><strong>'+Number(d[2])+' '+month[Number(d[1])-1]+'</strong><span>'+v.utc+' UTC</span><span>Alt ≥ '+fix(v.worst_alt,0)+'°</span><span class="type">'+(spec?(sky?'RV + sky':'RV'):'Sky only')+'</span></div>';
 }).join('');
 $('dates').style.setProperty('--count',all.length);
 function test(k,title){
  return '<div><div class="value">'+pct(q[k+'_TP1_mid'])+'</div><p>'+title+'</p><span class="minor">'+pct(q[k+'_TP1_lo'])+'–'+pct(q[k+'_TP1_hi'])+' across extractions<br>Simulated false-positive rate '+pct(q[k+'_FP1_mid'],2)+'</span></div>';
 }
 $('planning').innerHTML=test('B','Power against no satellite')+test('peak','Power against the short-period alternative');
 $('caution').textContent=(sz===.03?'The 30 µas target is optimistic. Some high-precision realizations rely on few effective samples. ':'')+'Results use the median across three extractions. Altitudes are minima in the one-hour windows at Paranal. These dates are forecasts.';
}
function predict(){
 const tag=['rawsegSpline','rawseg90','rawsegBT'][Number($('whichPred').value)],rows=db.reserved.filter(a=>a[0]===tag&&a[2]==='2027-03-05'&&a[3]==='2027-10-20'&&a[4]==='RV');
 const get=h=>rows.find(x=>x[1]===h),x=v=>34+483*(v+600)/1500;
 let g='';
 for(const k of [-600,-300,0,300,600,900])g+=ln(x(k),12,x(k),202,k===0?muted:grid,1,k===0?'4 3':'')+txt(x(k),222,fix(k,0),'middle');
 ['peak','alias','none'].forEach((t,i)=>{
  const a=get(t),j=24+i*65,c=[teal,orange,muted][i];
  g+=txt(34,j,['150–200 d','104–123 d','No satellite'][i],'start','bold')+txt(516,j,(a[7]>0?'+':'')+fix(a[7],0)+' m/s','end','bold')+ln(x(a[6]),j+24,x(a[8]),j+24,c,3)+dot(x(a[7]),j+24,6,c);
 });
 svg('rvpred',548,234,'Velocity forecasts for the October visit minus March',g);
 $('discussion').innerHTML='<p>Probability that B’s measured velocity rises between these dates</p>'+def('150–200 day orbit',pct(get('peak')[9]))+def('104–123 day orbit',pct(get('alias')[9]))+def('No satellite',pct(get('none')[9]))+'<p class="minor">The intervals overlap. Evaluate all visits jointly, allowing for the shared velocity reference.</p>';
}
function simulator(){
 const q=db.programs.find(a=>a[0]===$('simhost').value&&a[1]===+$('period').value&&a[2]===+$('mass').value&&a[3]===+$('visits').value&&a[4]===+$('noise').value);
 let s='';
 for(const p of [0,25,50,75,100])s+=ln(16+4.92*p,16,16+4.92*p,214)+txt(16+4.92*p,236,p+'%','middle');
 for(const [i,j] of [7,9,5].entries()){
  const y=10+69*i,d=q[j],r=q[j+1];
  s+=txt(16,y+10,['Relative astrometry','B velocities','Both measurements'][i],'start','bold')+txt(508,y+10,pct(d)+'  /  '+pct(r),'end')+rect(16,y+23,492,25,'#f1f5f3',3)+rect(16,y+23,492*d,25,'#c1ddd6',3)+rect(16,y+30,492*r,11,teal,2);
 }
 svg('simplot',541,248,'Detection and period recovery for astrometry, velocities and their combination',s);
 const diff=q[6]-Math.max(q[8],q[10]);
 $('simread').innerHTML='<small>Correct period with both measurements</small><div class="value">'+pct(q[6])+'</div><p>Interval '+pct(q[13])+'–'+pct(q[14])+'. False alarms up to '+pct(q[15],2)+'.</p><p>Change from the stronger individual method &nbsp; <b>'+(diff>=0?'+':'')+fix(diff*100,1)+' percentage points</b>.</p><p>Injected reflex scale '+fix(q[17],0)+' µas. Edge-on circular velocity '+fix(q[18],0)+' m/s.</p>';
}
function init(){
 extra();velocities();
 selector('cdPick',db.cd.map(x=>x.name),0,displayCD);$('prior').addEventListener('input',prior);
 selector('band',db.hd.map(x=>x.name),0,host);
 $('query').addEventListener('input',survey);
 for(const id of ['sort','subset'])$(id).addEventListener('change',()=>{picked='';survey();$('surveybody').parentNode.parentNode.scrollTop=0});
 survey();benchmarks();
 for(const id of ['rvError','imageError'])$(id).addEventListener('change',planning);
 options('whichPred',Object.fromEntries(db.cd.map((x,i)=>[i,x.name])),0);$('whichPred').addEventListener('change',predict);
 planning();predict();
 const list=k=>Array.from(new Set(db.programs.map(a=>a[k])));
 options('simhost',Object.fromEntries(list(0).sort().map(x=>[x,x])),'HD 206893');
 const periods=list(1).sort((a,b)=>a-b);
 $('period').innerHTML=periods.map(x=>'<option value="'+x+'">'+x+'</option>').join('');$('period').value='500';
 for(const id of ['simhost','period','mass','visits','noise'])$(id).addEventListener('change',simulator);
 simulator();
}
init();


