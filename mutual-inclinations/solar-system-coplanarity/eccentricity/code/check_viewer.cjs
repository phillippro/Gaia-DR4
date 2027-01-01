// Exercise the actual offline script with a minimal in-memory DOM in Node.
// No browser API or network dependency is required. Layout is a separate check.
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const assert = require("node:assert/strict");
const file=process.argv[2] || path.join(__dirname,'..','output','Solar-comparison.html');
const text=fs.readFileSync(file,'utf8');
const ids=Array.from(text.matchAll(/\bid="([^"]+)"/g),a=>a[1]);
assert.equal(ids.length,new Set(ids).size);
assert(!text.includes('/*FROZEN*/null')&&!text.match(/<(script|link|img)[^>]*(src|href)=/i));
const els={};
for(const id of ids){
    els[id]={id,innerHTML:"",textContent:"",value:"",attr:{},handlers:{},
        setAttribute(k,v){this.attr[k]=String(v);},
        addEventListener(k,f){this.handlers[k]=f;}};
}
const c=vm.createContext({location:{hash:'#eight'},document:{
    getElementById(id){assert(Object.hasOwn(els,id),id);return els[id];},
    documentElement:{style:{setProperty(k,v){assert.equal(k,'--accent');assert(/^#/.test(v));}}}
}});
const script=text.match(/<script>([\s\S]*?)<\/script>/)[1];
vm.runInContext(script,c,{timeout:20000});
assert.equal(els.eight.open,true);
const data=vm.runInContext('DATA',c);
function check(show,n){
    const v=els[show].innerHTML;
    assert(v.length>20&&!/(undefined|NaN|Infinity|\[object Object\]|null)/.test(v),show);
    if(n!==undefined)assert.equal((v.match(/<tr>/g)||[]).length,n);
}
let lines=0,designs=0;
for(const [sample,page] of Object.entries(data.sets)){
    els.set.value=sample;
    els.set.handlers.change();
    for(const law of Object.keys(data.labels)){
        els.model.value=law;
        els.model.handlers.change();
        const v=page.options[law];
        const hasMassFit=['checked','checked_mass'].includes(sample);
        assert.equal(els.compareMass.hidden,!hasMassFit);
        if(hasMassFit){
            check('shapeRows',2);check('shapeExplain');
            for(const q of [v.adjustment.unadjusted,v.adjustment.one]){
                assert(q.eligible[0]>=q.coplanar[0]&&q.eligible[0]>=q.total[0]);
                for(const [mid,lo,hi] of Object.values(q))assert(0<=lo&&lo<=mid&&mid<=hi&&hi<=1);
            }
        }else{
            assert.equal(els.shapeRows.innerHTML,'');
            assert.equal(els.shapeExplain.innerHTML,'');
        }
        check('flexible',5);
        const scores=['total','planes','equal'];
        let lastCaps=[1,1,1];
        assert(v.eight.total.u[0]>=v.solar.total[0]);
        for(let q=1;q<=100;q++){
            els.qhost.value=q;
            const caps=els.qhost.handlers.input();
            assert.equal(els.qValue.textContent,q+'%');
            check('completionRows',3);check('completionQ');check('completionRange');
            for(const [j,k] of scores.entries()){
                const row=v.eight[k];
                assert(caps[j]<=lastCaps[j]+1.e-12);
                assert(Math.abs(caps[j]-Math.min(1,100*row.u[0]/q))<1.e-12);
                assert(0<=row.u[1]&&row.u[1]<=row.u[0]&&row.u[0]<=row.u[2]&&row.u[2]<=1);
                assert(row.count[2]<=page.n);
            }
            lastCaps=caps;
        }
        for(const share of ['solar','half','quarter']){
            els.wShare.value=share;
            els.wShare.handlers.change();
            for(const q of [1,10,30,100]){
                els.qhost.value=q;
                els.qhost.handlers.input();
                let last=0;
                for(const key of ['fixed','factor2','factor4','any']){
                    els.wRatio.value=key;
                    const cap=els.wRatio.handlers.change();
                    check('wResults');check('wMeasured');
                    assert(cap[0]>=last && cap[1]<=cap[0] && cap[0]<=cap[2] && cap[2]<=1);
                    assert(Math.abs(cap[0]-Math.min(1,100*v.shares[share].u[key][0]/q))<1.e-12);
                    last=cap[0];
                }
            }
        }
        els.qhost.value=1;els.qAll.handlers.click();
        assert.equal(+els.qhost.value,100);
        assert.equal(els.qValue.textContent,'100%');
        for(const [name,test] of Object.entries(page.inclusion)){
            els.family.value=name;els.family.handlers.change();
            assert.equal(els.strength.disabled,test.contrast<=1.000001);
            check('rankMinimum');
            let last=0;
            for(let value=0;value<=100;value++){
                els.strength.value=value;
                const [total,plane]=els.strength.handlers.input();
                check('rankCells',4);check('rankOutcome');
                assert(total>=last-1.e-9);last=total;
                if(value===0){
                    assert(Math.abs(total-test.cells[0]-test.cells[2])<1.e-8);
                    assert(Math.abs(plane-test.cells[0]-test.cells[1])<1.e-8);
                }
                if(value===100){
                    assert(Math.abs(total-test.limit[0])<1.e-8);
                    assert(Math.abs(plane-test.limit[1])<1.e-8);
                    assert(els.rankOutcome.innerHTML.includes('Both conditions hold.'));
                }
            }
            els.strength.value=0;els.attain.handlers.click();
            assert.equal(+els.strength.value,100);
        }
        check('massResult');check('withoutEarly');
        assert(data.nohip[0]>.05&&data.nohip[1]<.05);
        assert(els.withoutEarly.innerHTML.includes('4.1%'));
        assert.equal(page.mass.length,2);
        for(const [a,b,m,c,d,loss] of page.mass){
            assert(0<=a&&a<=b&&b<=m&&m<=c&&c<=d&&d<=1&&loss>=-1.e-5);
            assert(b-a<.000101&&d-c<.000101);
        }
        assert(els.massResult.innerHTML.includes(String(page.n)+' stars'));
        let previous=[1,1];
        for(let t=5;t<=200;t++){
            els.factor.value=t;els.factor.handlers.input();
            check('populationBound');
            const numbers=Array.from(els.populationBound.innerHTML.matchAll(/<b>([\d.]+)%<\/b>/g),a=>Number(a[1])/100);
            assert.equal(numbers.length,2);
            for(let j=0;j<2;j++){
                const p=page.mass[j][0];
                const implied=numbers[j]*(t/20)/(1+numbers[j]*(t/20-1));
                assert(implied<=p+1e-8&&numbers[j]<=previous[j]+1.e-8);
                assert(Math.abs(numbers[j]-p/(p+(1-p)*t/20))<.001001);
            }
            previous=numbers;
        }
        els.equalOdds.handlers.click();
        assert.equal(+els.factor.value,20);
        assert.equal(els.factorValue.textContent,'1.00×');
        for(const [lo,hi,...loss] of Object.values(page.profile)){
            assert(lo>=0&&lo<=hi&&hi<=1&&loss.length===3&&loss.every(x=>x>=-1e-5));
        }
        const [floor,lower,upper,left,right]=v.balance;
        assert(0<=floor&&floor<=lower&&lower<=upper&&upper<=page.n);
        assert(0<=left&&left<=right&&right<=page.n);
        for(let j=0;j<3;j++){
            const count=v.hosts.reduce((s,h)=>s+h.posterior.balance[j],0);
            assert(Math.abs(count-v.balance[j])<1e-6);
        }
        assert.equal(v.hosts.length,page.n);
        assert.equal(new Set(v.hosts.map(h=>h.star)).size,page.n);
        for(const kind of ['F15','Fjs']){
            els.cut.value=kind;
            els.cut.handlers.change();
            let last=-1;
            for(const [i,row] of v.curves[kind].entries()){
                assert(row[0]>last&&row[0]<=.94&&row[2]>=0&&row[2]<=row[1]&&row[1]<=row[3]&&row[3]<=1);
                last=row[0];els.cursor.value=i;
                els.cursor.handlers.input();
                for(const id of ['plot','here'])check(id);
                assert(els.plot.innerHTML.includes('<polygon')&&els.plot.innerHTML.includes('<polyline'));
                lines++;
            }
            for(const [k,x] of [['low',.10],['high',.40],['js',data.x]]){
                els[k].handlers.click();
                assert.equal(els[k].attr['aria-pressed'],'true');
                assert(Math.abs(v.curves[kind][+els.cursor.value][0]-x)<1e-7);
            }
        }
        check('orderRows',4);check('orderResult');check('sameFraction');
        assert(page.equality[4]-page.equality[3]<.00201);
        assert(els.orderResult.innerHTML.includes('HD 142'));
        assert(els.orderScore.textContent.includes('mean alone'));
        for(const field of ['F15_both_low','F15_inner_high','F15_outer_high','F15_both_high','swap']){
            const [a,b,c]=v.ordered[field];
            assert((field==='swap'?-1:0)<=b && b<=a && a<=c && c<=1);
        }
        for(const host of v.hosts){
            els.stars.handlers.click({target:{closest:()=>({dataset:{host:host.star}})}});
            assert.equal(els.which.value,host.star);
            assert(els.pairname.innerHTML.includes(host.star));
            assert.equal(els.pairname.innerHTML.includes('†'),host.warning);
            for(const prior of ['population','isotropic','H5']){
                els.prior.value=prior;
                const fit=prior==='population'?host.posterior:data.reference[host.key][prior];
                if(prior==='population')assert(Math.abs(host.both-fit.both)<2.e-6);
                assert.equal(fit.q.length,4);
                for(const [q,a,b,c,d] of fit.q)assert(0<=c&&c<=a&&a<=q&&q<=b&&b<=d);
                for(const axis of ['ecc','tilt']){
                    els.axis.value=axis;els.axis.handlers.change();
                    check('range',4);check('oneprob');check('cloud');check('balanceOne');
                    assert(els.balanceOne.innerHTML.includes(host.star));
                    assert(els.balanceAll.textContent.includes('all '+page.n+' pairs'));
                    const [any,lo,hi]=fit.balance;
                    assert(0<=any&&any<=lo+1e-8&&lo<=hi+1e-8&&hi<=1);
                    assert.equal(els.cloud.innerHTML.split('<circle').length,257);
                }
            }
        }
        for(const field of ['star','high','flat','both','unity','solar','rv']){
            els.sort.value=field;
            els.sort.handlers.change();
            check("stars",page.n);
        }
        els.search.value='nO-Host-123';
        els.search.handlers.input();
        assert(els.stars.innerHTML.includes('No matching'));
        els.search.value=v.hosts[0].star;
        els.search.handlers.input();
        assert(els.stars.innerHTML.includes(v.hosts[0].star));
        els.search.value='';
        els.search.handlers.input();
        for(const id of ['cards','delta','obs','single'])check(id);
        check('trials',6);
        assert.equal(els.cards.innerHTML.split('<article').length,7);
        const sum=v.hosts.reduce((a,b)=>a+b.both,0);
        assert(Math.abs(sum-v.event[0])<1e-6);
        designs++;
    }
}
for(const name of ['inner','outer']){
    const a=data.survey.bias[name];
    els.trigger.value=name;els.trigger.handlers.change();
    for(const f of [0,1,1900,5000,6551,9999,10000]){
        els.fraction.value=f;els.fraction.handlers.input();
        check('alignedRates');
        assert(els.bounds.textContent.includes('55.5%'));
        const [l,h]=a.rates.map(r=>f*r/(10000-f+f*r));
        assert(Math.abs(h-l)<=Math.abs(a.maximal)+1e-7);
        if(f===6551)assert(Math.abs(h-l-a.shift)<1.e-6);
    }
    els.refF.handlers.click();
    assert.equal(+els.fraction.value,6551);
}
let testedPower=0;
for(const sep of ['solar','five'])for(const floor of ['adopted','formal'])for(const method of ['free_sky','known']){
    const d=data.survey.power[[sep,floor,method].join('-')];
    for(const [id,setting] of [['separation',sep],['noise',floor],['kinematics',method]]){
        els[id].value=setting;
        els[id].handlers.change();
    }
    let prev=[0,0,0,0];
    for(let n=1;n<=160;n++){
        els.batches.value=String(n);els.batches.handlers.input();
        check('powerRead');check('powerBars');
        const spans=Array.from(els.powerBars.innerHTML.matchAll(/width:([0-9.]+)%/g),m=>Number(m[1])/100);
        assert.equal(spans.length,4);
        for(const [i,k] of ['present','more_rv','repeat_sky','both'].entries()){
            const [score,min,first]=d[k];
            assert(spans[i]>=prev[i] && spans[i]<=1 && spans[i]>=.05);
            assert.equal(spans[i]>=.8,n>=min);
            if(n===1)assert(Math.abs(spans[i]-first)<1.e-7);
        }
        assert(spans[0]<=spans[1]&&spans[0]<=spans[2]&&spans[1]<=spans[3]&&spans[2]<=spans[3]);
        prev=spans;testedPower++;
    }
    els.singleSurvey.handlers.click();assert.equal(+els.batches.value,1);
}
els.reset.handlers.click();
assert.equal(testedPower,1280);
assert(els.powerRead.innerHTML.includes('7.95%')&&els.powerRead.innerHTML.includes('141 sets'));
assert.equal(els.set.value,"checked");
assert.equal(els.model.value,"two_fisher");
check('stars',82);
assert.equal(els.prior.value,'population');
assert.equal(els.axis.value,'tilt');
assert.equal(+els.factor.value,20);
assert.equal(els.family.value,'transition');
assert.equal(+els.strength.value,100);
assert.equal(+els.qhost.value,10);
assert.equal(els.wShare.value,'solar');
assert.equal(els.wRatio.value,'fixed');
console.log('Verified',designs,'sample and model combinations,',testedPower,'survey power settings,',lines,'plotted points, 100 subgroup sizes, 12 weight choices, 196 deficit-ratio settings and 303 rank comparisons per design, sorting, filters, anchors and reset.');
