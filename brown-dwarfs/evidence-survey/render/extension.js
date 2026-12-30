;/* Host assignment and external checks. Each UI state maps to a computed row. */
function selectSurveyTest(key){
 const z=db.added;
 if(z.wide[key]){$('wideKey').value=key;showWide()}
 const ap=z.field.find(r=>r.id===key),op=z.optical.find(r=>r.id===key);
 if($('moreField').value&&(ap||op)){$('moreField').value=(ap?'a':'b')+key;showMore()}
}
function showWide(){
 const k=$('wideKey').value,s=$('wideNuisance').value,m=$('wideMass').value,p=$('widePeriod').value;
 const w=db.added.wide[k],r=w.trials[[s,p,m].join('_')];
 rates('widePlot',[['B over an equal wobble on A',r[2]],['B over no extra orbit',r[3]],['Right host and period in a blind search',r[5]]],'Comparison of host selection and blind recovery in '+w.system);
 $('wideRead').innerHTML='<h3>'+escapeText(w.system)+'</h3>'+def('Accepted A / B visits',w.a+' / '+w.b)+def('Assumed mass of B',fix(w.M_B,1)+' M<sub>J</sub>')+
  def('Injected mass',fix(r[0],2)+' M<sub>J</sub>')+def('Median sky wobble',fix(1000*r[1],1)+' µas')+
  def('Recovered periods',Math.round(2048*r[5])+' of 2,048')+def('With a stellar planet¹',Math.round(2048*r[7])+' of 2,048')+
  '<p>'+escapeText(w.note)+'</p>';
 $('wideSummary').innerHTML='<strong>'+escapeText(w.short)+'</strong> · In the original survey fit, B/0 is '+fix(w.B0,3)+' and AB/A is '+fix(w.AB_A,3)+'. The 95th percentile on satellite mass is '+pct(w.post_mB95/w.prior_mB95)+' of its prior value. '+
  (k==='w30'?'<strong>Blend control only.</strong> ':'')+
  '<p class="minor">¹ The last count uses an independently injected stellar planet and a B-specific detection threshold. The upper bars assume the true period, phase and geometry are supplied. <a href="results/cold_index.csv">Fitted systems ↗</a></p>';
}
function showAP(){
 const z=db.added,k=$('apInput').value,v=$('apVisits').value;
 const a=z.infra.find(r=>r.id===k&&r.vis===v),q=z.aliases.filter(x=>x.kind===k&&x.vis===v);
 const high=Math.max(...q.map(t=>t.initial_fraction),...q.map(t=>t.final_fraction))*1.1;
 let s='';
 for(const [i,t]of q.entries()){
  let y=19+i*111;
  s+=txt(12,y,t.period+' days','start','bold')+txt(528,y,pct(t.initial_fraction,3)+' → '+pct(t.final_fraction,3),'end','bold');
  for(const [j,f]of[t.initial_fraction,t.final_fraction].entries()){
   s+=rect(12,y+12+24*j,515,18,'#eef3f1')+rect(12,y+12+24*j,515*f/high,18,j?teal:'#bcd9d3');
  }
 }
 s+=txt(12,228,'0')+txt(528,228,pct(high,2),'end');
 svg('apPlot',540,239,'Period probability before and after the three stellar spectra',s);
 $('apRead').innerHTML='<h3>All trial periods</h3>'+def('A / 0 before',fix(a.Abefore,3))+def('A / 0 with APOGEE',fix(a.A,3))+
  def('B / 0 with APOGEE',fix(a.B,3))+def('AB / A with APOGEE',fix(a.AB,3))+
  '<p>A planet on A predicts a change in stellar velocity. Several orbital solutions that fit Gaia alone predict more change than APOGEE measures.</p>';
 $('apGlobal').innerHTML='<strong>At identical relative motion</strong> &nbsp; B / A = '+fix(a.match,2)+', B / 0 = '+fix(a.MB,3)+', A / 0 = '+fix(a.MA,4)+'. The preference comes from a penalty on A. '+
  (a.warn?'<span class="warn">The matched A fit has concentrated numerical weights.</span> ':'')+
  '<a href="results/sdss_focus_change.csv">Refined 1.26 d test ↗</a>';
}
function showMore(){
 const t=$('moreField').value,k=t.slice(1),host=t[0],z=db.added;
 const r=(host==='a'?z.field:z.optical).find(x=>x.id===k);
 let out='<h3>'+escapeText(r.name)+' '+host.toUpperCase()+'</h3>',note='';
 if(host==='a'){
  out+=def('New APOGEE visits',r.IR)+def('Gaia velocity visits',r.nrv)+def('A / 0 before → after',fix(r.before,3)+' → '+fix(r.BF_A0,3))+
  def('B / 0 after',fix(r.BF_B0,3))+def('AB / A before → after',fix(r.beforeMoon,3)+' → '+fix(r.BF_AB_A,3));
  note='<h3>Stellar noise matters</h3>'+def('A / 0 with free scatter',fix(r.alternatives.free.BF_A0,3))+
    def('A / 0 from line shifts',fix(r.alternatives.pixel_width.BF_A0,3))+
    '<p>'+(k==='w11'?'Nightly errors give A / 0 of 10.69, but 10 of 36 comparison stars are at least as discrepant.':k==='lp465'?'One weak visit affects the differences. A matched host comparison also penalizes A more than B.':k==='futau'?'Two of the three visits are flagged. Treat the results as a sensitivity check.':k==='w28'?'The two dates provide a single independent difference. The broad survey prior leaves little information on B.':'The primary has a close image. The companion also has three optical spectra, included in the B entry.')+'</p>';
 }else{
  out+=def('Coadds / red exposures',r.coadds+' / '+r.red)+def('AB / A before',fix(r.original_AB_A,4))+def('AB / A after optical spectra',fix(r.AB_A,4))+
    def('Multiplier from these spectra',fix(r.update_AB,5))+def('Bound for 1 Jupiter mass',fix(r.unit_low,3)+'–'+fix(r.unit_high,3));
  note='<h3>'+(k==='w32'?'Velocities on both sides':'An uncertain velocity')+'</h3><p>'+
   (k==='w32'?'The full-support fit with the primary’s APOGEE spectra gives AB / A of '+fix(r.prior_IR,5)+'. Adding the spectra of B gives '+fix(r.combined,5)+'. A close image complicates interpretation.':
    k==='w33'?'The corrected change of +1.25 ± 10.66 km/s is consistent with zero. The two stars inside B may both contribute to its lines.':
    k==='w12'?'The reference test omits a longer catalogue orbit of B. A blended spectrum may violate the assumptions behind the bound.':
    k==='lp216'?'The second spectrum is a questionable match. The numerical update also has large variation between calculations.':'Two spectra of B give a difference of −1.37 ± 5.10 km/s. A one-Jupiter-mass companion can cause only a small change to these odds.')+'</p>'+
    '<p class="minor">Bounds assume one moving spectrum, a free zero point, equally likely node signs, at least 10 days and eccentricity at most 0.8.</p>';
 }
 $('moreRead').innerHTML=out;$('moreNote').innerHTML=note;
}
function showTiming(){
 const d=db.added.timing.find(r=>r.id===$('dipKey').value),m=$('dipWeight').value;
 const z=d.sky[[m,$('dipOrbit').value,$('dipMass').value].join('_')],t=m==='flux'?d.tied:d.free;
 const x=v=>139+368*(v+1.2)/2.85;
 let s='';
 for(const u of [-1,-.5,0,.5,1,1.5]){
  s+=ln(x(u),13,x(u),190,u?grid:ink,u?1:1.5)+txt(x(u),212,fix(u,1),'middle');
 }
 for(const [i,[name,a,b]] of d.loss.entries()){
  const y=40+59*i,c=a<0?orange:teal;
  s+=txt(6,y+4,name,'start','bold')+ln(x(a-b),y,x(a+b),y,c,3)+dot(x(a),y,6,c,name+'  '+fix(a,3)+' ± '+fix(b,3));
 }
 s+=txt(136,238,'Brightening')+txt(510,238,'Loss, electrons/s','end');
 svg('dipPlot',540,248,'TESS changes and local uncertainties. Negative values are increases in brightness.',s);
 $('dipCaption').textContent=(d.id==='p9'?'Use the same time weights for B and its neighbour in the sum. The total loss is only 1.93 standard errors.':'The six original complete events and five newly restored windows are shown separately. The combined row includes a partially sampled event.')+' The errors omit period selection.';
 const rng=(a,n=3,scale=1)=>{const l=fix(scale*z[a+'_min'],n),h=fix(scale*z[a+'_max'],n);return l===h?l:l+'–'+h};
 $('dipRead').innerHTML='<h3>'+fix(d.period,5)+' days</h3>'+def('TESS search tails',fix(d.tail[0],3)+' / '+fix(d.tail[1],3))+
  def('ZTF evidence factor',fix(t.factor,3))+def('ZTF field tail',fix(t.field_p,3))+def('Gaia multiplier',rng('sky_bothA',5))+def('Combined factor',rng('joint_bothA',4))+
  '<p>The two TESS tails use 0.45 and 2 day blocks. The ZTF field tail allows any of eight locations.</p>';
 $('dipSummary').innerHTML='<strong>Expected signal on one member of B</strong> &nbsp; '+rng('amp50',2,1000)+' µas, '+rng('K50',1)+' m/s. '+
    (m==='free'?'The two optical filters share an unknown positive depth.':'The optical fractional depth assumes 24 electrons/s for the source in TESS.')+' The model allows an independent planet on A.';
}
function showSurface(){
 const r=db.added.contrast.find(x=>x.code===$('localTemplate').value&&x.cap===$('surfaceCap').value);
 const hi=Math.max(1.35,1.08*Math.max(r.zero.loss,r.published.loss)/r.zero.critical);
 const f=v=>19+500*v/hi;
 let s='';
 for(const [i,[label,z]]of [['No orbital shift',r.zero],['Published orbit',r.published]].entries()){
  const y=20+i*92;
  s+=txt(19,y,label,'start','bold')+txt(519,y,fix(z.loss/z.critical,2)+' × cutoff','end','bold');
  for(const [j,name] of ['blue','red'].entries()){
   const a=z[name]/z.critical;
   s+=rect(19,y+11+23*j,500,17,'#eef3f1')+rect(19,y+11+23*j,f(a)-19,17,j?orange:colors[1]);
  }
 }
 s+=ln(f(1),29,f(1),175,ink,1.7,'4 3')+txt(f(1),195,'1','middle','bold')+txt(15,221,'Blue and red wavelength groups');
 svg('surfacePlot',540,233,'Two-band discrepancy as a fraction of its cutoff',s);
 const state=z=>z.pass?'Inside':'Outside';
 $('surfaceRead').innerHTML='<h3>'+escapeText(r.name)+'</h3>'+def('No shift',state(r.zero)+' · '+fix(r.zero.loss,2))+def('Published shift',state(r.published)+' · '+fix(r.published.loss,2))+def('Boundary',fix(r.zero.critical,2))+
  '<p>'+(r.zero.pass&&r.published.pass?'Both velocities fit. The chosen surface can absorb the difference.':r.published.pass?'Only the published shift passes this particular surface test.':r.zero.pass?'Only the zero-shift model passes in this case.':'Neither map fits both intervals. The model of the local line spectrum matters.')+'</p>';
}
function extensionControls(){
 const z=db.added,map=(arr,fn)=>Object.fromEntries(arr.map(a=>[a.id,fn(a)]));
 function group(action,entries){for(const [k,t,v]of entries){options(k,t,v);$(k).addEventListener('change',action)}action()}
 group(showWide,[
 ['wideKey',map(Object.values(z.wide),r=>r.id.toUpperCase()+' · '+r.short),'w27'],
 ['wideMass',{'1MJ':'1 Jupiter mass',f3:'0.3% of B',f10:'1% of B',f30:'3% of B',f100:'10% of B',f200:'20% of B'},'1MJ'],
 ['widePeriod',{'10':'10–30 days','30':'30–100 days','100':'100–300 days'},'100'],
 ['wideNuisance',{shared:'Shared scan errors',solo:'Independent tracks',angle:'Scan-angle terms'},'shared']]);
 group(showAP,[['apInput',{pub:'Published velocities',gl:'Gl 752 spectrum'},'pub'],['apVisits',{all:'All 70 visits',clean:'57 selected visits'},'all']]);
 let fields={};
 for(const [letter,rows,label]of[['a',z.field,'A · APOGEE'],['b',z.optical,'B · SDSS / BOSS']])for(const r of rows)fields[letter+r.id]=r.name+' '+label;
 group(showMore,[['moreField',fields,'bw32']]);
 group(showTiming,[['dipKey',{'p9':'9.18769 d','p14':'14.32656 d'},'p9'],
  ['dipMass',Object.fromEntries([.01,.25,1,3,5,9,13].map(x=>[x.toFixed(x<1?2:1),x])),'1.0'],
  ['dipOrbit',{'0.0':'Circular','0.69':'At apocentre, e = 0.69'},'0.0'],
  ['dipWeight',{free:'Independent of TESS',flux:'Tied to TESS'},'free']]);
 group(showSurface,[['localTemplate',Object.fromEntries(z.contrast.map(a=>[a.code,a.name])),'emp'],
  ['surfaceCap',{'0.5':'50%','0.7':'70%'},'0.5']]);
}
extensionControls();
