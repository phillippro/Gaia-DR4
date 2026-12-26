// The underlying series use independent nuisance fits and different units.
let otherMode='hip';
function missionFits(r){
 const [p,a,i,o,u]=r.inputs,hip=data.other.hip,lick=data.other.lick;
 function residual(v,Q){
  let y=v.slice();
  for(const row of Q){const s=dot(row,v);y=y.map((v,j)=>v-s*row[j])}
  return y
 }
 const ha=hip.t.map((y,j)=>{const [E,N]=r.sky(TAU*365.25*y/p+u*rad);return (E*hip.east[j]+N*hip.north[j])/hip.sigma[j]});
 const hp=residual(ha,hip.Q).map((z,j)=>z*hip.sigma[j]);
 const gr=hip.group_error,post=minus(gr,mat(hip.group_matrix,ha.map((v,j)=>v*hip.sigma[j])));
 const dGroup=dot(post,post)-dot(gr,gr);
 const groups=[],hipTimes=hip.t.map(y=>y+2017.5);
 let chi=0,baseChi=0;
 for(let j=0;j<hp.length;j++){
  const w=1/hip.sigma[j]**2,v=hip.res[j];
  chi+=w*(v-hp[j])**2;baseChi+=w*v*v;
  let g=groups.find(x=>x.id===hip.group[j]);
  if(!g){g={id:hip.group[j],time:0,y:0,o:0,w:0,n:0};groups.push(g)}
  g.time+=hipTimes[j]*w;g.y+=w*v;g.o+=w*hp[j];g.w+=w;g.n++
 }
 groups.forEach(g=>{g.time/=g.w;g.y/=g.w;g.o/=g.w;g.err=1/Math.sqrt(g.w)});
 const ph=lick.t.map(t=>t/p-Math.floor(t/p)),co=ph.map(f=>Math.cos(TAU*f)),si=ph.map(f=>Math.sin(TAU*f));
 const weighted=x=>x.map((v,j)=>v*lick.w[j]);
 const C=residual(weighted(co),lick.Q),S=residual(weighted(si),lick.Q),v=weighted(lick.res);
 const cc=dot(C,C),cs=dot(C,S),ss=dot(S,S),cv=dot(C,v),sv=dot(S,v),det=cc*ss-cs*cs;
 const b=(ss*cv-cs*sv)/det,d=(cc*sv-cs*cv)/det;
 const rvFit=f=>b*Math.cos(TAU*f)+d*Math.sin(TAU*f),rvPred=f=>r.k*Math.cos(TAU*f+u*rad);
 const rvObs=ph.map((f,j)=>lick.res[j]+rvFit(f)-(b*C[j]+d*S[j])/lick.w[j]);
 return {groups,hp,hipTimes,dGroup,baseChi,chi,delta:chi-baseChi,ph,b,d,rvFit,rvPred,rvObs}
}
function extraPlot(){
 const r=current,z=r.other,H=otherMode==='hip',el=$('missionPlot');
 const w=el.clientWidth<490?410:810,h=w<490?260:247,l=49,B=h-37,R=w-14,t=32;
 let extent=H?Math.max(...z.groups.map(g=>Math.max(Math.abs(g.y)+g.err,Math.abs(g.o)))):Math.max(...z.rvObs.map(Math.abs),r.k,Math.hypot(z.b,z.d));
 let step=H?500:extent>80?25:10,m=step*Math.ceil(extent/step);
 m=Math.max(step,m);
 const X=x=>l+(R-l)*(H?(x-1989.92)/2.73:x),Y=y=>t+(B-t)*(.5-y/(2*m));
 let s=label(l,15,H?'Hipparcos · µas':'Lick · m/s','start','key');
 for(let d=-2;d<=2;d++){
  const v=m*d/2;s+=line(l,Y(v),R,Y(v),d?'#d8e4e7':'#9fb7c1')+label(l-6,Y(v)+4,String(v),'end')
 }
 for(const x of H?[1990,1990.5,1991,1991.5,1992,1992.5]:[0,.25,.5,.75,1]){
  s+=label(X(x),B+21,x)
 }
 if(H){
  for(const g of z.groups){
   const x=X(g.time);
   s+=line(x,Y(g.y-g.err),x,Y(g.y+g.err),slate,1.3)+point(x,Y(g.y),3.1,teal);
   s+=line(x-4,Y(g.o),x+4,Y(g.o),amber,2.6)
  }
 }else{
  z.ph.forEach((x,j)=>{s+=point(X(x),Y(z.rvObs[j]),1.6,slate,slate,'opacity=".55"')});
  const curve=f=>Array.from({length:301},(_,j)=>[X(j/300),Y(f(j/300))]);
  s+=path(curve(z.rvPred),amber,1.8)+path(curve(x=>-z.rvPred(x)),amber,1.6,'stroke-dasharray="5 4"');
  s+=path(curve(z.rvFit),teal,2.2)
 }
 el.innerHTML=svg(w,h,H?'Hipparcos group averages and the selected orbital projection':'Lick phase curve with both possible node signs',s);
 press('hipmode',H);press('lickmode',!H);
 set('missionHeadline',H?'Hipparcos · Δχ² = '+sgn(z.delta,2):'Lick · fitted K = '+num(Math.hypot(z.b,z.d),2)+' m/s');
 set('missionLegend',H?'Teal points show the data by satellite orbit. Orange bars show the trial after the same refit. The horizontal axis is Julian year.':'Grey points are nightly velocities. Teal is the free sinusoid. Orange shows the selected orbit for both possible node signs. The phase starts at J2017.5.');
 set('missionText',H?'The 71 measurements in 24 groups give χ² = '+num(z.baseChi,2)+' without the orbit and '+num(z.chi,2)+' with it. Leaving out each satellite orbit in turn gives a change of '+sgn(z.dGroup,2)+' in the sum of squared standardized prediction errors. Each fit uses its own five astrometric parameters. The phase runs back from Gaia without adjustment. Error bars summarize formal measurement uncertainties before the refit. The score uses individual scans and omits the inferred rejection, row 27.':'The fit uses 608 nightly bins, four instrumental zero points, a slope and a free sinusoid at '+num(r.inputs[0],2)+' d. The points have the jointly fitted offsets and slope removed. The velocity convention can change sign with the node. A small fitted amplitude alone does not imply a detection.');
 set('otherExport',H?'Download 71 scans · TSV':'Download 608 bins · TSV')
}
function otherSave(){
 const z=current.other,H=otherMode==='hip',d=data.other.hip;
 const head=H?'IORB julian_year observed_uas projected_orbit_uas remaining_uas formal_sigma_uas':'jd_minus_J2017_5 phase rv_detrended_mps free_sinusoid_mps node1_mps node2_mps';
 const rows=H?z.hp.map((v,j)=>[d.group[j],z.hipTimes[j],d.res[j],v,d.res[j]-v,d.sigma[j]]):
   z.ph.map((f,j)=>[data.other.lick.t[j],f,z.rvObs[j],z.rvFit(f),z.rvPred(f),-z.rvPred(f)]);
 const fields=(head+' P_days alpha_uas inclination_deg node_deg latitude_deg').split(' ');
 const out=[fields,...rows.map(row=>[...row,...current.inputs])];
 const blob=new Blob([out.map(v=>v.join('\t')).join('\n')+'\n'],{type:'text/tab-separated-values;charset=utf-8'});
 const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download='tau-ceti-'+otherMode+'-'+num(orbit[0],2)+'d.tsv';
 document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),1500)
}
$('hipmode').onclick=()=>{otherMode='hip';extraPlot()};
$('lickmode').onclick=()=>{otherMode='lick';extraPlot()};$('otherExport').onclick=otherSave;

