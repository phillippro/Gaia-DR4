;(()=>{
 const o=db.measured;
 const on=(ids,f)=>ids.forEach(k=>$(k).addEventListener('change',f));
 const days=vals=>Object.fromEntries(vals.map(p=>[p,p==='band'?'60–650 d · log uniform':Number(p)+' days']));
 function bars(id,rows,accessible){
  const max=Math.max(...rows.map(r=>Math.max(r[1],r[2]||0))),w=288;
  const scale=v=>v*w/max;
  let s='';rows.forEach(([key,x,mark],i)=>{
   const y=22+i*36;
   s+=txt(3,y+4,key)+rect(195,y-9,w,18,'#eff3f2')+rect(195,y-9,scale(x),18,x>mark?orange:teal)
    +txt(548,y+5,fix(x,2),'end','bold');
   if(mark!=null)s+=ln(195+scale(mark),y-13,195+scale(mark),y+13,ink,2);
  });
  svg(id,555,rows.length*36+8,accessible,s);
 }
 function limits(){
  const p=$('boundPeriod').value,z=o.control[p],m=z[0];
  const names=['All measurements','Original images','Without Gaia A','Without stellar RVs','Double image errors','Drop MJD 60127','Nightly 0.1 mas error'];
  bars('boundFig',z.map((k,i)=>[names[i],k[1],k[2]]),'Upper mass at '+Number(p)+' days with a circular planet allowed on A');
  $('boundDetail').innerHTML='<h3>Revised images · '+Number(p)+' days</h3>'+def('Angular upper bound',fix(1000*m[5],1)+' µas')+
   def('Physical planet allowed',fix(m[1],3)+' Mⱼ')+def('A sky and velocity free',fix(m[4],3)+' Mⱼ')+
   def('No extra planet on A',fix(m[3],3)+' Mⱼ')+
   '<p>One example on the numerical boundary has a '+fix(m[7],2)+' Jupiter mass planet at '+fix(m[6],1)+' days on A. This illustrates how motion can hide. It gives no evidence for that planet.</p>'+
   '<p class="minor">Free stellar coefficients use the sampled periods and the same test statistic. The no-planet row uses a four-coefficient test. See Methods 119–123.</p>';
 }
 const sorted=Object.keys(o.scans).sort((a,b)=>o.scans[a].system.localeCompare(o.scans[b].system,undefined,{numeric:true}));
 const choice=Object.fromEntries(sorted.map(t=>['t'+t,o.scans[t].system+(['15','16'].includes(t)?' · original':'')]));
 function scan(){
  const id=$('peakTarget').value.slice(1),q=o.scans[id],v=q[$('peakChoice').value];
  rates('peakBars',[['Free mass · noise',v[2]],['Capped mass · noise',v[7]],['Capped mass · noise and planet on A',v[8]]],'Tail fractions for '+q.system);
  $('peakDetail').innerHTML='<h3>'+q.system+'</h3>'+def('Free period / mass',fix(v[0],2)+' d / '+factor(v[1])+' Mⱼ')+
   def('Mass ceiling',fix(v[3],2)+' Mⱼ')+def('Capped period / mass',fix(v[4],2)+' d / '+fix(v[5],2)+' Mⱼ')+
   def('Capped search, noise tail',pct(v[7],2))+def('With A planet injected',pct(v[8],2))+
   '<p>'+(v[1]>v[3]?'The unrestricted peak requires more than the allowed satellite mass. ':'The free solution is inside the mass range. ')+
   (Math.abs(v[5]/v[3]-1)<1e-4?'The revised peak lies at the upper mass boundary.':'The capped maximum is inside the allowed interval.')+'</p>';
 }
 function indi(){
  const side=$('indiSide').value,z=o.eps[$('indiVersion').value][$('indiDays').value][side],other=side==='Ba'?'Bb':'Ba';
  bars('indiChart',[['Only '+side+' wobbles',z[0]],[other+' at same period',z[1]],[other+' at any grid period',z[2]]],'Conditional upper bound on a satellite of '+side);
  $('indiInfo').innerHTML='<h3>ε Indi '+side+' · '+Number($('indiDays').value)+' days</h3>'+
   def('Free-period upper bound',fix(z[2],2)+' Mⱼ')+def('Weakest constraint near',fix(z[3],2)+' d on '+other)+
   '<p>A satellite of '+side+' changes that dwarf’s own absolute motion and the relative orbit. The 10–1,000-day grid on '+other+' allows a confounding second displacement.</p>';
 }
 const visits={three:'Original · 3 seasons',mix3:'Revised · 3 seasons',mix4:'Revised · 4 seasons',span3:'Even · 3 seasons',span4:'Even · 4 seasons'};
 function calendar(){
  const plan=$('aliasPlan').value,key=$('aliasName').value+'_'+plan;
  $('aliasDates').innerHTML='<strong>'+visits[plan]+'</strong> &nbsp; '+o.dates[key].join(' &nbsp;·&nbsp; ');
 }
 function compare(){
  const key=['aliasName','aliasMass','aliasPeriod','aliasShift'].map(id=>$(id).value).join('_');
  const q=o.sched[key],n=$('aliasCut').value==='14'?4:2;
  const enough=q.three[1]>=500;
  let summary='<h3>'+escapeText(db.sum.systems[$('aliasName').value])+'</h3>'+def('Eligible draws',pct(q.three[0]));
  const keys=Object.keys(visits).filter(k=>q[k]);
  if(enough){
   rates('aliasPlot',keys.slice(0,3).map(k=>[visits[k],q[k][n+1],q[k][n]]),'Simulated rate of correct period and significant peak');
   summary+=keys.map(k=>def(visits[k],pct(q[k][n+1]))).join('');
   if(q.mix4[8]>=500)summary+=def('Stellar copy · 4 seasons',pct(q.mix4[n===4?7:6],2));
   summary+='<p>Each percentage beside a schedule gives correct recovery among eligible trials. A planet on A in the copy test has exactly the same B − A trajectory.</p>';
  }else{
   $('aliasPlot').innerHTML='<p>Too few eligible injections for a reliable comparison. Try a shorter period.</p>';
   summary+='<p>The least populated contributing set has '+q.three[1]+' eligible orbits. At least 500 are required for this display.</p>';
  }
  $('aliasDetail').innerHTML=summary;
  $('relativePanel').hidden=$('aliasName').value!=='206893';
  if(!$('relativePanel').hidden){
   const v=o.diffs[['aliasMass','aliasPeriod','aliasShift'].map(id=>$(id).value).join('_')];
   $('relativeCompare').innerHTML=keys.map(k=>def(visits[k],v[k][1]>=500?pct(q[k][n+1])+' / '+pct(v[k][n+1]):'Too few trials')).join('');
  }
  const old=$('aliasPlan').value;
  options('aliasPlan',Object.fromEntries(keys.map(k=>[k,visits[k]])),keys.includes(old)?old:'mix4');calendar();
 }
 function orbit(){
  const id=$('orbitExample').value,q=o.examples[id],c=q.cost,d=q.duration,u=q.orbit;
  const labels=['B and c images','Gaia and Hipparcos','Stellar velocities','Stellar mass','B spectra','Combined score'];
  const x=310,s=137/Math.max(...c.slice(0,6).map(Math.abs)),signed=v=>(v>0.005?'+':'')+fix(Math.abs(v)<.005?0:v,2);
  let a=ln(x,4,x,209,muted,1.2);
  labels.forEach((title,i)=>{
   const y=i*35+17,v=c[i];
   a+=txt(3,y+5,title,'start',i===5?'bold':'')+rect(x+Math.min(v*s,0),y-9,Math.abs(v*s),18,v<=0?teal:orange)
      +txt(536,y+5,signed(v),'end','bold');
  });
  svg('orbitBars',543,215,'Signed contributions to the observed fit for example '+id,a);
  $('orbitGaia').innerHTML='Within the absolute motion term, Gaia contributes '+signed(c[6])+' and Hipparcos '+signed(c[7])+'. The two possible orders of adding the data are averaged.';
  const status=d[3]?(d[4]?'Passed both checks. All sampled pericentres exceeded 0.01 au.':'Passed both checks. A sampled pericentre fell below 0.01 au.'):(q.state[0]!==q.state[1]?'The two tolerances disagree. This case is excluded from the conservative subset.':'A small pericentre triggered the stop on '+(q.state[0]==='B1'?'B':'the stellar side')+' in both integrations.');
  $('orbitInfo').innerHTML='<h3>Case '+id+' · score '+signed(c[5])+'</h3>'+
   def('Planet on A',fix(u[0])+' Mⱼ · '+fix(u[1])+' d')+
   def('Satellite on B','1 Mⱼ · e = '+fix(u[2]))+
   def('Mean anomaly / depth sign',fix(360*u[3],0)+'° / '+(u[4]>0?'+':'−'))+
   def('Years at two tolerances',Math.round(d[0]).toLocaleString('en-US')+' / '+Math.round(d[1]).toLocaleString('en-US'))+
   def('Minimum pericentre',fix(d[2],5)+' au')+'<p>'+status+'</p>';
 }
 function precision(){
  const s=$('orbSigma').value,p=$('orbPlan').value;
  const q=o.sensitivity[p],index=[10,20,30,50,75,100,150].indexOf(+s)+1;
  const a=q.B,b=q['B-c'];
  rates('orbPower',[['Absolute A plus B − A',a[index]],['B − A minus c − A',b[index]]],'Conditional probability of excess motion');
  $('orbPowerInfo').innerHTML='<h3>Per-axis error for 90% power</h3>'+
    def('Absolute A plus B − A',fix(a[0],1)+' µas')+
    def('B − A minus c − A',fix(b[0],1)+' µas')+
    '<p>Each number gives the largest assumed error in each input that still reaches 90% in all four selected examples. The measurement errors add in quadrature.</p><p class="minor">'+visits[p]+' · '+s+' µas selected</p>';
 }
 function rv(){
  const k=$('rvDesign').value,v=o.velocity[k],z=v.rows[$('rvNoise').value],e=+$('rvEcc').value;
  const cases=[21,24,47,49],ecc=[0,.4,.75,.78,.8];
  rates('rvRates',[['Four cases · lowest power',z[4]],['Random geometry · e = '+fix(ecc[e]),z[7+e]],['No satellite · highest tail',z[3]]],'Probability of rejecting the no-satellite velocity contrast');
  $('rvDetail').innerHTML='<h3>One contrast in m/s</h3>'+def('Lower threshold',fix(z[1],1))+def('Upper threshold',fix(z[2],1))+
     def('Contrast error',fix(z[0],1))+def('Selected cases',pct(z[4])+' to '+pct(z[5]))+
     def('Validation tail',pct(z[3],2))+def('With 100 m/s seasonal step',pct(z[6],2));
  $('rvTimes').innerHTML=v.weights.map(t=>def(t[0],fix(t[1],6))).join('');
  $('rvValues').innerHTML=def('Nine controls',fix(v.score[0],0)+' to '+fix(v.score[1],0))+cases.map((j,i)=>def('Case '+j,fix(v.score[i+2],0))).join('');
  $('rvExplain').textContent='Multiply each velocity by its weight and add. All designs remove a constant offset and linear drift. '+(k==='shared'?'The three dates require a common velocity reference between seasons.':k==='split'?'Two measurements in each season remove a separate constant zero point each year.':'These three visits all fall in the same season.')+' The power model uses independent Gaussian errors. No time has been scheduled.';
 }
 options('rvDesign',{split:'Four · two zero points',shared:'Three · common zero point',first:'Three · 2027',second:'Three · 2028'},'split');
 options('rvNoise',Object.fromEntries(Object.keys(o.velocity.split.rows).map(v=>[v,Number(v)+' m/s'])),'150.0');
 options('rvEcc',{0:'0.00',1:'0.40',2:'0.75',3:'0.78',4:'0.80'},'4');
 on(['rvDesign','rvNoise','rvEcc'],rv);rv();
 function biased(){
  const b=$('biasD').value,n=$('biasNoise').value,p=o.bias[b],g=p.grid[n];
  $('biasCompare').innerHTML='<h3>If the bias is ignored</h3>'+def('Highest validation tail',pct(g[0],2))+def('Lowest power for four cases',pct(g[1]))+
    '<h3>With wider thresholds</h3>'+def('Highest validation tail',pct(g[4],2))+def('Lowest power for four cases',pct(g[5]));
  $('biasLimits').innerHTML='<h3>Allowing for the bias</h3>'+def('Lower threshold',fix(g[2],1)+' m/s')+def('Upper threshold',fix(g[3],1)+' m/s')+
    def('Error at 90% power',fix(p.error,1)+' m/s')+'<p>Move each boundary out by '+Number(b)+' m/s. Flag D only when it falls outside these limits.</p>';
  $('biasOutcome').textContent='At '+Number(n)+' m/s per visit and a bias of up to '+Number(b)+' m/s in D, the four selected cases '+(g[5]>=.90?'all reach':'do not all reach')+' 90% power. A bound on D applies to the weighted sum of the velocity errors across all four visits.';
 }
 const units=list=>Object.fromEntries(Object.keys(list).map(v=>[v,Number(v)+' m/s']));
 options('biasD',units(o.bias),'100.0');
 options('biasNoise',units(o.bias['0.0'].grid),'125.0');
 on(['biasD','biasNoise'],biased);biased();
 options('orbitExample',Object.fromEntries(Object.entries(o.examples).map(([j,v])=>[j,'Case '+j+' · e = '+fix(v.orbit[2])+' · '+(v.duration[3]?'passed both':'flagged')])),'24');
 on(['orbitExample'],orbit);orbit();
 options('orbSigma',Object.fromEntries([10,20,30,50,75,100,150].map(v=>[v,v+' µas'])),'50');
 options('orbPlan',visits,'mix4');on(['orbSigma','orbPlan'],precision);precision();
 options('boundPeriod',days(Object.keys(o.control)),'600.0');on(['boundPeriod'],limits);limits();
 options('peakTarget',choice,'t11');options('peakChoice',{same:'Allow the same period',absent:'No additional motion'},'same');
 on(['peakTarget','peakChoice'],scan);scan();
 options('indiSide',{Ba:'ε Indi Ba',Bb:'ε Indi Bb'},'Ba');
 options('indiVersion',{main:'Median Gaia · adopted',weighted:'Weighted Gaia',published:'Published NACO',full:'Fixed common term',legacy:'Earlier analysis',double:'Double image errors',withoutA:'Omit stellar parallax',Gaia:'No relative images',omitNaco:'Omit NACO',plates:'Larger plate uncertainty'},'main');
 options('indiDays',days(Object.keys(o.eps.main).sort((a,b)=>a-b)),'100.0');on(['indiSide','indiVersion','indiDays'],indi);indi();
 $('aliasName').innerHTML=Object.keys(db.sum.systems).sort((a,b)=>db.sum.systems[a].localeCompare(db.sum.systems[b],undefined,{numeric:true})).map(h=>'<option value="'+h+'">'+escapeText(db.sum.systems[h])+'</option>').join('');
 $('aliasName').value='206893';
 options('aliasPeriod',days(['band','30.0','100.0','171.4','277.59','365.25','500.0','800.0']),'800.0');
 options('aliasMass',{'0.4':'0.4 Jupiter masses','1.0':'1 Jupiter mass'},'0.4');
 options('aliasShift',{'0':'Common frame','1':'Each season free'},'0');
 options('aliasCut',{'1':'1% · one target','14':'1% · all 14 targets'},'1');
 on(['aliasName','aliasPeriod','aliasMass','aliasShift','aliasCut'],compare);on(['aliasPlan'],calendar);compare();
})();
