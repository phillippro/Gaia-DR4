/* Reuse only the computed survey comparisons. No remote dependencies. */
function host(i){
 const r=db.hd[i],values=[r.gaia,r.hip,r.rv,r.image_c],a=Math.max(...values);
 const step=a<.5?.1:a<1?.2:.5,high=step*Math.ceil(a/step);
 const x=v=>177+v*303/high;
 let s='';
 for(let j=0;j<=Math.round(high/step);j++){
  const v=j*step;
  s+=ln(x(v),12,x(v),196,j===0?muted:grid,j===0?1.6:1)+txt(x(v),219,fix(v,1),'middle');
 }
 ['Gaia A','Hipparcos A','Stellar RV','Relative c−A'].forEach((name,j)=>{
  const y=35+44*j,v=values[j],digits=Math.abs(v)<.01?3:2;
  s+=txt(4,y+5,name)+rect(Math.min(x(0),x(v)),y-10,Math.abs(x(v)-x(0)),20,v>=0?teal:orange)
    +txt(x(v)+(v>=0?7:-7),y+5,(v>0?'+':'')+fix(v,digits),v>=0?'start':'end','bold');
 });
 svg('channels',552,234,'Contributions to the log evidence ratio. Total '+fix(r.lnBA,3),s);
 $('choice').innerHTML='<small>Same wobble assigned to B versus A</small><div class="value">'+factor(r.geometric_BA)+'×</div><p>Log ratio &nbsp; '+fix(r.lnBA,3)+'</p><div class="dualvals">'+
     ['A','B'].map(k=>'<div><small>'+k+' / 0</small><div class="vr">'+factor(r[k+'0'])+'</div></div>').join('')+
     '</div><p>'+(r.caution?'The ratio varies across numerical runs. Most of the preference comes from the poor fit on A.':'The known system alone has nearly the same support as adding a satellite.')+'</p>';
 $('hostNote').textContent=r.note+' An independent calculation including B spectroscopy gives B/A of '+factor(r.aug_BA)+' in the forward direction and '+factor(r.aug_revBA)+' in reverse.';
 const hd=db.survey.find(a=>a.id==='206893');
 $('hostPhysical').innerHTML='<b>Separate physical priors</b> &nbsp; With 22 GRAVITY fields, c in the model and spectroscopy of B, the reference fit gives A/0 = '+fix(hd.A0,3)+', B/0 = '+fix(hd.B0,3)+' and AB/A = '+fix(hd.AB_A,3)+'. There is little evidence that B needs an extra orbit. <a href="results/sky_velocity.csv">Fit table ↗</a>';
}
const scan=()=>db.hold.find(r=>r.hd===$('trackStar').value);
const swatch=(kind,t)=>'<span class="swatch '+kind+'"></span> '+t;
function traces(){
 const r=scan(),rows=r.trace,res=$('trackMode').value==='resid';
 const x=t=>71+490*(t-56900)/2150;
 const max=Math.max(...rows.map(v=>res?Math.abs(v[3])+v[4]:Math.max(Math.abs(v[1])+v[4],Math.abs(v[2]))));
 const nice=[.05,.1,.15,.2,.25,.3,.4,.5,.6,.8,1,1.5,2,3,4,5,6,8,10,20,40].find(v=>v>=max)||Math.ceil(max);
 const y=v=>144-113*v/nice;
 let s=txt(7,13,'mas','start','bold');
 for(const a of [-1,-.5,0,.5,1]){
  const v=a*nice;
  s+=ln(60,y(v),566,y(v),a===0?muted:grid,a===0?1.2:1)+txt(50,y(v)+5,fix(v,nice<.1?3:nice<=1?2:1),'end');
 }
 for(const v of [57023,57388,57754,58119,58484,58849]){
  s+=ln(x(v),262,x(v),267,muted)+txt(x(v),285,2015+Math.round((v-57023)/365.25),'middle');
 }
 for(const p of rows){
  const [t,b,m,d,e]=p,a=res?d:b,px=x(t);
  if(px<51||px>577)throw Error('Time range '+t);
  const label='MJD '+fix(t,3)+' · observed '+fix(b,3)+' · predicted '+fix(m,3)+' · residual '+fix(d,3)+' mas';
  s+=ln(px,y(a-e),px,y(a+e),'#659995',1.1)+dot(px,y(a),3.1,teal,label);
  if(!res){
   s+=ln(px,y(b),px,y(m),'#687982',.85)+dot(px,y(m),2.45,orange,label);
  }
 }
 svg('motion',581,302,r.system+' individual projected stellar measurements in mas, '+(res?'after subtracting the predicted orbit':'against the predicted motion'),s);
 $('motionKey').innerHTML=swatch('teal',res?'Residual':'Measured')+(res?'':' &nbsp; '+swatch('copper','Predicted'))+
     ' &nbsp; · &nbsp; Projected 1σ measurement errors. The markers follow the actual scan directions.';
 $('motionStats').innerHTML='<small>RMS after subtracting the known orbits</small><div class="value">'+fix(r.after*1000,0)+' µas</div>'+
 '<p>From '+fix(r.obs*1000,0)+' µas across '+r.n+' visits. '+r.rank+' independent sky coordinates remain after fitting the frame.</p>'+
 '<p>Noise and orbit simulations exceeded the largest residual peak '+pct(r.p_peak)+' of the time.</p>';
 $('motionNote').innerHTML='<b>'+escapeText(r.system)+'</b> &nbsp; The simulation tail fraction for total scatter is '+pct(r.p_chi)+
 '. The corresponding fraction for the peak divided by total scatter is '+pct(r.frac_tail)+'. These values describe the prediction under the reference model.'+
 (r.n!==r.ref?' This control uses '+r.n+' visits. The reference survey uses '+r.ref+'.':'')+
 ' <a href="results/held_gaia_curves.csv">Per-visit data ↗</a>';
}
function rates(target,rows,heading){
 let s='';
 for(const p of [0,25,50,75,100])s+=ln(20+p*5,21,20+p*5,233)+txt(20+p*5,254,p+'%','middle');
 for(let i=0;i<rows.length;i++){
  const [label,v,w]=rows[i],y=14+i*76;
  s+=txt(20,y+3,label,'start','bold')+txt(518,y+3,pct(v)+(w==null?'':' / '+pct(w)),'end','bold')
    +rect(20,y+13,500,w==null?22:34,'#f0f4f1',3)+rect(20,y+13,500*v,w==null?22:16,teal,2);
  if(w!=null)s+=rect(20,y+31,500*w,16,'#bcd9d3',2);
 }
 svg(target,548,266,heading,s);
}
function transfer(){
 const r=scan(),t=+$('trialP').value,u=+$('trialAmp').value,j=+$('trialNoise').value;
 const q=db.sweep.find(a=>a[0]===r.hd&&a[1]===t&&a[2]===u&&a[3]===j);
 rates('sweepPlot',[['Known waveform',q[4],q[5]],['Blind detection',q[6],q[7]],['Period recovered',q[8],q[9]]],'Recovery using individual transits or three time summaries of the same data');
 $('sweepRead').innerHTML='<h3>'+escapeText(r.system)+' · '+t+' d</h3><div class="value">'+pct(q[8])+'</div><p>Period recovery using individual visits, compared with '+pct(q[9])+' from summaries.</p>'+
 def('Same sky scale on A',fix(q[10])+' M<sub>J</sub>')+def('Same sky scale on B',fix(q[11])+' M<sub>J</sub>');
 let z=(!q[12]?'The stellar scale exceeds 13 Jupiter masses. ':'')+(!q[13]?'The companion scale exceeds 10% of the subsystem mass. ':'');
 $('trialWarning').textContent=z+(q[14]?'The results vary by over eight percentage points across repeated fits in at least one test. ':'')+
     'With three summaries, blind detection ranges from '+pct(q[15])+' to '+pct(q[16])+' across the fits.';
}
function profile(){
 const a=$('profilePick').value,d=db.profiles.find(t=>t.key===a);
 let s='';
 const x=v=>177+317*(Math.log10(v)+2)/5;
 for(const v of [.01,.1,1,10,100,1000]){
  s+=ln(x(v),13,x(v),278,v===1?muted:grid,v===1?1.6:1)+txt(x(v),300,v,'middle');
 }
 for(const [i,t]of db.profiles.entries()){
  const c=t.key===a?teal:'#70818b',y=29+i*33,z=x(t.mixed);
  if(t.key===a)s+=rect(0,y-14,593,28,'#006c67',4,.09);
  s+=txt(5,y+5,t.name,'start',t.key===a?'bold':'')+ln(x(t.lo),y,x(t.hi),y,c,2)
     +dot(z,y,t.key===a?6:4,c,t.name+' · '+factor(t.mixed)+'×')+txt(589,y+5,factor(t.mixed),'end','bold');
 }
 svg('profilesPlot',596,310,'Satellite factors with alternative line shape models, selected model '+d.name,s);
 $('profileRead').innerHTML='<div class="value">'+factor(d.mixed)+'×</div><p>'+d.note+'</p><p>Adding a satellite '+(d.mixed<1?'lowers':'raises')+' the model evidence, averaging over an extra planet on A.</p>'+
 '<p>B / 0 &nbsp; '+factor(d.B0)+' &nbsp; · &nbsp; AB / A &nbsp; '+factor(d.ABA)+'</p><small>Repeated runs range from '+factor(d.lo)+' to '+factor(d.hi)+'.</small>';
 prior();
}
function clockPanel(i){
 const d=db.templates[i],values=d.entries;
 const x=v=>164+318*(v+175)/735;
 let s='';
 for(const a of [-100,0,100,200,300,400,500]){
  s+=ln(x(a),10,x(a),239,a===0?muted:grid,a===0?1.5:1)+txt(x(a),260,fix(a,0),'middle');
 }
 for(const [k,t] of values.entries()){
  let y=28+38*k,c=k===2?orange:teal;
  s+=txt(4,y+5,t.name,'start',k===2?'bold':'')+ln(x(t.K_one-t.sd_one),y,x(t.K_one+t.sd_one),y,c,2)+dot(x(t.K_one),y,5,c,t.name+' · '+t.n+' visits')+
      txt(605,y+5,fix(t.K_one,0)+' ± '+fix(t.sd_one,0),'end','bold');
 }
 svg('clockPlot',612,271,'Signed velocity amplitudes at the published phase. '+d.name,s);
 const u=values[2];
 $('clockRead').innerHTML='<h3>Empirical line shapes</h3><div class="vr">'+fix(u.K_one,0)+' ± '+fix(u.sd_one,0)+' m/s</div>'+
   '<p>The correction uses '+u.n+' dates, with a response of '+fix(u.odd_one)+' to the asymmetry. It leaves the specified waveform free when learning the response.</p>'+
   '<p>Of the total uncertainty, '+fix(u.sd_noise_one,0)+' m/s comes from conditional noise and '+fix(u.sd_shape_one,0)+' m/s from varying the correction and noise parameters. These combine in quadrature.</p>';
}
function linePanel(i){
 const d=db.color[i],x=v=>181+306*(v+80)/130;
 let s='';
 for(let v=-80;v<=40;v+=20){
  s+=ln(x(v),10,x(v),252,v===0?muted:grid,v===0?1.7:1)+txt(x(v),274,fix(v,0),'middle');
 }
 for(const [k,r] of d.rows.entries()){
  const y=26+35*k,c=(k===6?orange:teal),a=r.temperature,b=r.temperature_sd;
  s+=txt(4,y+5,r.name,'start',k===6?'bold':'')+ln(x(a-b),y,x(a+b),y,c,2.5)+dot(x(a),y,4.7,c,r.name+' · '+r.dates+' dates')+
     txt(602,y+5,fix(a,0)+' ± '+fix(b,0),'end','bold');
 }
 svg('linePlot',612,286,'Signed velocity difference by line sensitivity. '+d.name,s);
 let r=d.rows[6];
 $('lineRead').innerHTML='<h3>Without the reddest order</h3><div class="vr">'+fix(r.temperature,1)+' ± '+fix(r.temperature_sd,1)+' m/s</div>'+
 '<p>'+r.dates+' nights. The evidence for a difference weakens when the three reddest segments are removed.</p>'+
 '<p>In a separate check on all 22 nights, '+d.exceed+' of '+d.trials+' deliberately displaced labels gave a stronger standardized effect. A blind search of the original score peaked at '+fix(d.peak,1)+' days. The difference is sensitive to wavelength coverage.</p>';
}
function pairPanel(){
 const a=db.pairs.find(q=>q.key===$('pairPick').value);
 rates('pairPlot',[['10–30 days',a.period_10],['30–100 days',a.period_30],['100–300 days',a.period_100]],'Satellite recovery by period interval for '+a.name);
 $('pairRead').innerHTML='<h3>'+escapeText(a.name)+'</h3>'+
  def('Period of peak',fix(a.period,2)+' d')+def('Assumed B mass',fix(a.m_host_Mj,1)+' M<sub>J</sub>')+
  def('Measured gain in χ²',fix(a.delta))+def('Physical upper bound',fix(a.interval_upper,3))+
  def('Noise exceeds this peak',pct(a.grid_p_normal))+'<p>'+(a.interval_cannot?'A dark satellite within the tested range cannot reproduce the full peak under these assumptions.':'An orbit in range can reproduce the gain. The Gaussian noise test gives little reason to require it.')+'</p>';
}
function extra(){
 const map=(list,f,g)=>Object.fromEntries(list.map(a=>[f(a),g(a)]));
 options('trackStar',map(db.hold,t=>t.hd,t=>t.system),'206893');$('trackMode').value='paired';
 for(const [k,i,v] of [['trialP',1,500],['trialAmp',2,100],['trialNoise',3,30]]){
  const ls=[...new Set(db.sweep.map(t=>t[i]))].sort((a,b)=>a-b);
  $(k).innerHTML=ls.map(t=>'<option value="'+t+'">'+t+'</option>').join('');
  $(k).value=String(v);$(k).addEventListener('change',transfer);
 }
 $('trackStar').addEventListener('change',()=>{traces();transfer()});
 $('trackMode').addEventListener('change',traces);
 options('profilePick',map(db.profiles,t=>t.key,t=>t.name),'joint');
 $('profilePick').addEventListener('change',profile);
 options('pairPick',map(db.pairs,t=>t.key,t=>t.name),'g210');$('pairPick').addEventListener('change',pairPanel);
 selector('clockPick',db.templates.map(t=>t.name),0,clockPanel);
 selector('linePick',db.color.map(t=>t.name),0,linePanel);
 traces();transfer();profile();pairPanel();
}
