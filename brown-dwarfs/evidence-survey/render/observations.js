;/* Independent A + relative B-A. All values precomputed. */
function showCDEpochs(){
 const o=db.sum,p=o.plans[$('sumDates').value],i=$('sumLoss').value,s=$('sumError').value;
 const v=p.data[s+'_'+i],r=v.target;
 $('sumWindow').innerHTML='<strong>Kept</strong> &nbsp; '+p.dates.filter(k=>k!==i).map(k=>o.dates[k]).join(' · ')+(i==='-1'?'':' &nbsp; <span class="warn">Lost '+o.dates[i]+'</span>');
 rates('sumCD',[['Target satellite on B',r[0]],['Broad orbit prior on B',v.coupled],['Matched planet on A',v.copy]],'CD−35 2722 probability of flagging sky motion');
 $('sumDetail').innerHTML='<h3>Target satellite on B</h3>'+def('Power with known errors',pct(r[0]))+
  def('Between two integrations',pct(r[4])+' – '+pct(r[5]))+def('Without a further planet on A',pct(r[2]))+
  def('With a further planet on A',pct(r[1]))+def('Scale from 24 paired controls',pct(r[3]))+
  def('Precision on the sum',fix(s*Math.SQRT2,1)+' µas')+def('Residual degrees of freedom',r[6])+
  '<p>Independent controls estimate an unknown common error scale. A gap must be identified independently of the signals.</p>';
}
function changeCDDates(){
 const o=db.sum,p=o.plans[$('sumDates').value];
 // Preserve the calendar order and keep “No loss” first.
 const choices=[['-1','No loss'],...p.dates.map(i=>[i,o.dates[i]])];
 $('sumLoss').innerHTML=choices.map(([k,d])=>'<option value="'+k+'">'+d+'</option>').join('');
 $('sumLoss').value='-1';showCDEpochs();
}
function showEach(){
 const o=db.sum,h=$('eachName').value,p=$('eachPeriod').value,m=$('eachMass').value;
 const z=o.grid[[h,$('eachDesign').value,$('eachError').value,p].join('_')],r=z[m==='04'?4:5];
 const [eligible,pair,n,k,alpha,copy,power,lo,hi,noA,withA,star,brown,alt]=r;
 const name=escapeText(o.systems[h]),ok=n>=500,paired=k>=500;
 $('eachTitle').textContent=o.systems[h]+' · '+Number(p)+' days';
 const bars=[['Eligible injections',eligible,pair]];
 if(ok)bars.push(['Satellite with / without planet on A',withA,noA]);
 if(paired)bars.push(['Same relative orbit on B / A',brown,star]);
 rates('eachPlot',bars,'Motion of B in '+o.systems[h]);
 $('eachNote').innerHTML='Each row gives the dark bar first. The eligibility row compares all allowed satellites with the subset that has a stellar copy. The second row uses all eligible orbits. The third compares the matched subset. Rows with fewer than 500 draws per validation set are omitted.';
 let html='<h3>Predicted sensitivity</h3>'+def('Sky wobble¹',fix(alpha,1)+' µas')+def('Equivalent planet¹',fix(copy,2)+' M<sub>J</sub>');
 if(ok)html+=def('Power for eligible satellites',pct(power))+def('Range over validation sets',pct(lo)+' – '+pct(hi));
 if(paired)html+=def('Matched planet triggers test',pct(star,2));
 if(alt!==null&&ok&&eligible>=.5)html+=def('Alternative orbit solution',pct(alt));
 html+=def('Largest mean null rate',pct(z[3],3))+def('Wide directions removed',z[0]===z[1]?z[0]:z[0]+'–'+z[1])+
       def('First mass at 80%²',z[2]?z[2]+' M<sub>J</sub>':'None on grid');
 $('eachDetails').innerHTML=html;
 $('eachText').innerHTML='<strong>'+name+'</strong> · '+(!ok?'<span class="warn">Too few eligible orbits to quote power.</span> ':eligible<.5?'<span class="warn">Fewer than half the injections pass the screen.</span> ':'')+
    (!paired?'The matched comparison has too few shared orbits. ':'')+
    '¹ Typical angular scale and equivalent mass before cuts, averaged over the integration medians. ² The smallest tested mass with ≥80% power in every main validation set, ≥50% eligibility overall and at least 500 eligible cases per set. This is a forecast for a specified period.';
}
function setupSums(){
 const o=db.sum,labels=(list,fn)=>Object.fromEntries(list.map(a=>[a,fn(a)]));
 options('sumDates',labels(Object.keys(o.plans),k=>o.plans[k].title),'protected7');
 options('sumError',labels([15,20,25,30,35,40,50,75,100],s=>s+' µas'),30);
 $('sumDates').addEventListener('change',changeCDDates);
 for(const id of ['sumLoss','sumError'])$(id).addEventListener('change',showCDEpochs);
 changeCDDates();
 const order=Object.keys(o.systems).sort((a,b)=>o.systems[a].localeCompare(o.systems[b],undefined,{numeric:true}));
 const t=$('eachName');
 t.innerHTML=order.map(h=>'<option value="'+h+'">'+escapeText(o.systems[h])+'</option>').join('');t.value='182488';
 options('eachDesign',{three:'16 visits · 3 seasons',two:'12 visits · 2 seasons',annual:'16 visits · season offsets'},'three');
 options('eachPeriod',labels(['30.0','100.0','171.4','277.59','365.25','500.0','800.0'],p=>Number(p)+' d'),'171.4');
 options('eachError',labels(['10_10','20_20','30_30','50_50','100_30','100_100'],v=>v.replace('_',' + ')+' µas'),'30_30');
 options('eachMass',{'04':'0.4 Jupiter masses','1':'1 Jupiter mass'},'04');
 for(const id of ['eachName','eachDesign','eachPeriod','eachError','eachMass'])$(id).addEventListener('change',showEach);
 showEach();
}
setupSums();
