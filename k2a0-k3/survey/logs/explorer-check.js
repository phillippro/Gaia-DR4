const m={}; const document={getElementById:i=>m[i]||(m[i]={value:'',checked:false,dataset:{}})};
const html=require('fs').readFileSync('output/explorer.html','utf8');
const js=html.split('<script>')[1].split('</script>')[0];
eval(js);
console.log(m.counter.textContent);
m.tabs.onclick({target:{dataset:{index:'4'}}});
if(m.counter.textContent!=='1102 matching systems')throw Error('total');
m.search.value='2907602738096182784';m.search.oninput();
if(!m.details.innerHTML.includes('23.944')||m.counter.textContent!=='1 matching systems')throw Error('source filter');
m.search.value='';m.search.oninput();m.tabs.onclick({target:{dataset:{index:'3'}}});
console.log(m.counter.textContent);
m.head.onclick({target:{dataset:{key:'e3'}}});
m.list.onclick({target:{dataset:{sid:'6423735473686817664'}}});
if(!m.details.innerHTML.includes('1500.000')) throw Error('source detail');
console.log('Controls passed');

function tab(index,count){
 m.search.value='';
 m.tabs.onclick({target:{dataset:{index:String(index)}}});
 if(m.counter.textContent!==count+' matching systems')throw Error('count at '+index);
}
tab(5,48);
tab(6,6);
for(const [query,id,detail] of [
 ['StKM 1-1369','1310908754150989824','2.04'],
 ['gj490a','1515952176488267008','1.30'],
 ['HIP 56282','3797206978968367616','4.47'],
 ['V1096 Tau','163233981593016064','1.47'],
 ['HD 37430','2907602738096182784','1.64'],
 ['HD188164','6423735473686817664','2.04']
]){
 m.search.value=query;m.search.oninput();
 if(m.counter.textContent!=='1 matching systems'||!m.details.innerHTML.includes(id)||!m.details.innerHTML.includes('Summed error ratio '+detail+'.'))throw Error(query);
}
tab(0,47);
console.log('Archive filters and six prediction summaries passed');
