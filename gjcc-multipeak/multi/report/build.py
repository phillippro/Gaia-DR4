"""Render GJCC 0.5 from archived results. Run from the project root."""
import csv,json,math,html,sys,os
from pathlib import Path
from decimal import Decimal,ROUND_HALF_UP
D=Path(__file__).resolve().parent
H=D.parent;R=H.parent
os.chdir(H)
def read(f):return list(csv.DictReader(open(f)))
def js(f):return json.load(open(f))
def pick(rows,**k):return next(r for r in rows if all(r[a]==b for a,b in k.items()))
def n(x):return f'{int(x):,}'
def pc(x,j=2):
 if x=='' or x is None:return '—'
 if 0<float(x)<.01:j=3
 return str((Decimal(str(x))*100).quantize(Decimal(1).scaleb(-j),rounding=ROUND_HALF_UP))+'%'
def delta(x):return f'{float(x)*100:+.2f}'
def dp(x,j=2):return f'{float(x):,.{j}f}'
def count(v,k):return sum(r[k]=='True' for r in v)
def p(x):return '<p>'+x+'</p>'
def note(x):return '<div class="note">'+x+'</div>'
def h(x):return '<h2>'+x+'</h2>'
def tip(x,c=''):return f'<div class="tip {c}">{x}</div>'
def band(x):return f'<div class="band">{x}</div>'
def step(i,label,x):return f'<div class="step"><div class="st">{i:02d}</div><div><h3>{label}</h3>{p(x)}</div></div>'
def twocol(a,b):return '<div class="two">'+''.join(f'<div><h3>{t}</h3><p>{x}</p></div>' for t,x in [a,b])+'</div>'
def tab(keys,rows,cl='small',hi=-1):
 s=f'<table class="{cl}"><thead><tr>'+''.join('<th>'+k+'</th>' for k in keys)+'</tr></thead><tbody>'
 for i,row in enumerate(rows):
  s+=('<tr class="hl">' if i==hi else '<tr>')+''.join(f'<td>{k}</td>' for k in row)+'</tr>'
 return s+'</tbody></table>'
def cards(rows):
 return '<div class="stats">'+''.join(f'<div><strong>{x}</strong><span>{s}</span></div>' for x,s in rows)+'</div>'
def link(u,s):return f'<a href="{u}">{s} ↗</a>'
pages=[]
def page(k,t,lead,ct,cl=''):
 i=len(pages)+1
 pages.append(f'<section class="compact {cl}"><header><b>GJCC　/　Gaia 联合伴星搜寻</b><span>GAIA DR4　　　独立天区盲测　　　0.5</span></header><main><div class="kicker">{i:02d}　/　{k}</div><h1>{t}</h1><p class="lead">{lead}</p>{ct}</main><footer><span>2026 年 12 月 22 日　　　·　　　多峰开普勒　 /　 混叠检验　 /　 独立验证</span><em>{i:02d}　 /　 TOTAL</em></footer></section>')
def svg(h,s):return f'<svg viewBox="0 0 686 {h}" xmlns="http://www.w3.org/2000/svg">{s}</svg>'
def rect(x,y,w,h,c):return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}" rx="1.5"/>'
def tx(x,y,v,sz=13,c='#223f5b',a='start',wt=400):
 return f'<text x="{x}" y="{y}" text-anchor="{a}" fill="{c}" font-size="{sz}" font-weight="{wt}">{v}</text>'
names={'v5':'GJCC 0.5','v4':'GJCC 0.4','oo':'OpenOrbit'}
colors={'v5':'#0b7e77','v4':'#5674a0','oo':'#bf672b'}
order=['v5','v4','oo']
G=['G &lt; 12','12–14','14–15','15–16']
P=['10–100','100–365.25','365.25–1,000','1,000–2,000','2,000–4,000']
E=['0–0.3','0.3–0.6','0.6–0.8','0.8–0.9']
M=['1–13','13–80','80–200','200–500','500–1,000']
def group(key='all',tag='matched',s=None):
 return {m:pick(S if s is None else s,protocol=tag,group=key,method=m) for m in order}
def interval(col,met='recovery',mode='matched',cluster='region'):
 return pick(I,protocol=mode,cluster=cluster,comparison=col,metric=met)
def ci(d):return f"{delta(d['lo'])} 至 {delta(d['hi'])}"
def diff(r,k,m='v4'):return float(r['v5'][k])-float(r[m][k])
def stepbar(labels,vals,den):
 s=''
 for i,(title,x) in enumerate(zip(labels,vals)):
  y=i*34;s+=tx(0,y+21,title,13)+rect(155,y+5,359,21,'#ebf0f3')+rect(155,y+5,359*x/den,21,'#0d7d77' if i!=0 else '#426788')+tx(579,y+21,n(x),14,'#122e47','end',600)+tx(681,y+21,pc(x/den),13,'#365873','end')
 return svg(34*len(vals),s)
def scores(r):
 return tab(['方法','误报数','检出数','检出率','正确周期数','恢复率','检出后正确'],[[names[m],n(x['fp']),n(x['tp']),pc(x['detection'],3),n(x['correct']),pc(x['recovery'],3),pc(x['purity_P'])] for m,x in r.items()],'small',0)
def split(key,labels):
 rows=[]
 for j,k in enumerate(labels):
  r=group(key+'_'+str(j))
  rows.append([k,n(r['v5']['n_pos'])]+[pc(r[m][met]) for met in ['detection','recovery'] for m in order]+[delta(diff(r,'recovery'))])
 return tab(['区间','注入','0.5 检出','0.4 检出','原版检出','0.5 恢复','0.4 恢复','原版恢复','增益'],rows,'xmini')
def save():
 doc='<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><title>Gaia DR4 伴星多峰搜索与独立天区盲测 · GJCC 0.5</title><style>'+(D/'style.css').read_text()+'</style></head><body>'+''.join(pages).replace('TOTAL',f'{len(pages):02d}')+'</body></html>'
 (D/'report.html').write_text(doc)
def method():
 ct=step(1,'先运行冻结的 0.4 版','它以 ML4 原始周期图、去扫描角谐波的周期图各自的主峰为起点，得到两条局部开普勒轨道。再纳入原版 OpenOrbit 的候选轨道，保留有效解，即使它没有达到原版入表要求。')
 ct+=step(2,'给可疑信号增加 12 个轨道起点','只要 0.4 分数大于 −1，或两个旧局部解中较高的拟合信噪指标达到 6.2，就进行额外搜索。这个条件比正式入选门槛宽松。其余序列保留旧版首选周期，仍参与新版本打分和全部分母。')
 ct+=tab(['起点来源','数量','生成规则'],[['旧主峰再拟合','2','五参数与去扫描角谐波两路各一次'],['其他独立峰','2','离已有峰超过 0.60 / T 的两个强峰'],['半周期、倍周期','2','由旧首选周期 P 生成 P/2、2P'],['年混叠','2','频率取 1/P + 1/365.25 与 |1/P − 1/365.25|'],['长周期','4','0.85 T、1.30 T、1.87 T、2.57 T']],'small left')
 ct+=note('T 为本星观测跨度，周期与时间以天计。所有起点限制在 7–6,500 天。年差频接近零时取周期上限。新增起点可能重合，收敛后也可能落在相同轨道上。')
 ct+=step(3,'每个起点都显式搜索高偏心率','先从圆轨道和 e = 0.50 的 5 个相位中选出一条起始轨道，再从 e = 0.84 的 9 个相位中选出另一条。两支分别做最多 12 步阻尼迭代，取加权残差平方和较小的解。允许 e 达到 0.97。')
 ct+=p('每一步消去单星基线和四个 Thiele–Innes 线性系数，联合拟合无量纲频率 T/P 和偏心率的两个分量。去谐波通道另拟合扫描角的三次、五次正余弦项。各次迭代中无量纲频率相对初值的比例限制为 0.5–1.65，变化绝对值不超过 0.5。')
 a=js('fresh_receipt.json')
 ct+=p(f"本次新区共 {n(a['routed'])} 条序列触发扩展，涉及 {n(a['hosts'])} 颗宿主，执行 {n(a['fits'])} 个新增起点的双分支拟合。训练及校准合计另有 902,568 个新增起点。")
 ct+=tip('半周期、倍周期和年混叠提供新的起点。最后仍须命中真实周期，相对误差严格小于 5% 才计为正确。若最终停在整数倍或混叠峰，则计为失败。')
 page('搜索方法','保留原来的三个候选，再从 12 个起点求解','搜索同时考虑采样造成的混叠、非圆轨道的谐波和只覆盖部分轨道的长周期信号。最多得到 15 个候选解，最终只报一个首选周期。',ct)
def model():
 ct=h('保持训练区、校准区与复盘区的边界')
 ct+=tab(['用途','天区数','母星数','正例','配对对照','用途限制'],[['训练','9','4,192','67,862','67,862','训练模型'],['校准','4','2,175','32,138','32,138','确定门槛'],['旧区复盘','5','2,860','50,000','50,000','检查旧失败'],['新区盲测','5','3,478','100,000','100,000','仅最终评价']],'small',3)
 ct+=note('上两行为 0.4 开发数据。第三行是 0.4 的独立测试集，已经用于定位问题。只有第四行用于独立检验本次升级。未使用旧的发光伴星变体。')
 ct+=h('候选周期由同一个分类器排序')
 ct+=p('从 9 个训练区取有注入且触发多峰搜索的序列，把每个有效候选独立展开为一行。使用 48 项观测和拟合特征，按与真实周期是否相差小于 5% 训练梯度提升树。相差 1% 内的重复解按出现次数平方根的倒数降低权重。')
 ct+=p('候选的特征包括拟合优度、偏心率、轨道相位空隙、访次组预测改善、周期相对误差估计、与其他候选的一致性及起点来源。三路旧解与新解一起评分。报告前 3 或前 5 名时，跳过与已保留周期相差小于 2% 的解。')
 ct+=h('序列的入选分数独立于选峰次序')
 ct+=p('原有 89 项特征之外，加入多峰搜索标志和两个基线下最佳新轨道的拟合指标，合计 128 项。两个检测模型分别学习序列中是否有注入伴星、全部候选中是否有正确周期。沿用训练区内挖掘的 1,597 个困难负例，权重为普通样本的三倍。')
 ct+=band('新模型分数 = 0.65 × 存在伴星的对数几率 + 0.35 × 含正确周期的对数几率<br><strong>0.5 版入选分数</strong> = 0.5 × 0.4 版分数 + 0.5 × 新模型分数')
 ct+=tip('模型没有使用注入质量、真周期、真偏心率或天区编号作推断特征。两个混合版本都使用原版轨道诊断，原版是否给出拟合结果也会留下信息。该比较衡量增加计算后的收益，不能用于声称算法独立或计算更快。','amber')
 page('训练与冻结','分别判断是否检出、哪个周期最可信','采用固定触发条件与加权规则。分类分数用于排序，不能直接解释为全天单个候选的真实概率。原版入表决定不作为特征。',ct)
def samples():
 z=js('external/counts.json')
 ct=h('五个天区的真实母样本')
 rows=[[r,n(u['n_source']),n(u['n_ast']),n(u['n_selected'])]+[n(k) for k in u['by_g']] for r,u in [*z['grouped'].items(),('合计',z['overall'])]]
 ct+=tab(['区域','G &lt; 16','天测合格','注入宿主']+G,rows,'small',5)
 ct+=note('右四列是最终宿主分布。以 271227 为抽区种子，排除以往用过的区域及其一级父区。初抽区域 1202 含一颗早期光谱验证源，按同一随机序列换成 101。')
 ct+=p('在每区首个历元分片的完整源号范围内提取所有 G &lt; 16 的源。325,108 次原始过境中有 261,738 次通过质控，要求每星至少 30 次有效过境和 1 年跨度。主星质量取 FLAME，优先反演信噪比至少为 5 的正视差，缺少可靠视差时采用 GSP-Phot 距离。')
 ct+=p('新区与旧训练、校准、0.4 测试母星样本的最近角距依次为 12.79°、29.87°、25.94°。15 个原始分片通过 MD5 核对，另用 ESA 查询结果逐源复核主星参数。')
 ct+=h('50,000 套几何构型，100,000 次注入，100,000 个对照')
 ct+=p('在 4 个星等档、5 个质量档和 5 个周期档构成的 100 个格内各抽取 500 套轨道。质量与周期在档内按对数均匀抽取，轨道方向各向同性，相位均匀，偏心率在 0–0.9 均匀分布。按真实过境几何投影暗伴星光心运动。')
 ct+=twocol(('受控噪声','采用异方差白噪声、组内共同项与 1% 概率的离群扰动。每个正例配一个噪声完全相同、未加入轨道的对照。'),('实测残差','拟合五参数和扫描角三、五次谐波。残差经杠杆值修正，以 4 天间隔分组随机翻转符号，保留拟合出的扫描角项。'))
 ct+=tip('两种背景共用一套真实轨道参数。每颗星有多次模拟，20 万条输入不等于 20 万颗独立恒星。真实残差也可能含未建模多星信号。误报只表示对照在没有新增轨道的情况下入选。','amber')
 page('独立天区与配对设计','新天区每颗星只参与最终测试','验证用真实观测时刻、扫描角、视差因子和误差。三种算法逐条接收同一沿扫描位置向量，标签只在预测保存后用于计分。',ct)
def thresholds():
 ct=h('先在四个校准区冻结门槛')
 ct+=p('原版在 32,138 条校准对照中误报 5 次。将两个版本的分数门槛分别调至恰好产生 5 个误报，再固定门槛用于新区。校准区中 0.5 版与 0.4 版分别恢复了 8,691 和 8,633 个正确周期。这些数字不计入盲测。')
 ct+=tab(['方法','冻结门槛','等误报门槛','冻结误报数','冻结假阳性率','等误报假阳性率'],[[names[m],dp(c,7) if c else '原版规则',dp(g[m]['cut'],7) if c else '原版规则',n(d[m]['fp']),pc(d[m]['fpr'],3),pc(g[m]['fpr'],3)] for m,c in [('v5',js('lock.json')['cut']),('v4',js('../hybrid/lock.json')['cuts']['hy']),('oo',None)]],'small',0)
 ct+=note('等误报比较时，保留 OpenOrbit 的入表决定。两个模型各自按外区对照分数排序，匹配相同误报数。同分时使用预设源号与试验编号的哈希顺序。冻结门槛不使用测试区的对照标签。')
 ct+=h('直接应用冻结门槛的结果')
 ct+=scores(d)
 ct+=h('等误报下的配对增益和 95% 区间')
 rows=[]
 for m in ['v4','oo']:
  for metric,title in [('detection','检出'),('recovery','恢复至 5%'),('recovery1','恢复至 1%')]:
   c='v5-'+m;t=interval(c,metric)
   rows.append([names[m],title,delta(t['estimate']),ci(t),ci(interval(c,metric,cluster='source_id'))])
 ct+=tab(['0.5 版相对','指标','差值','按天区整组重抽','按宿主整组重抽'],rows,'row',1)
 ct+=note('单位为百分点。对天区及宿主分别成组配对重抽 2,000 次。每次三种方法使用相同的组权重，并按该轮对照重新匹配误报。区间是 2.5% 与 97.5% 分位，不含重训或变更注入分布的误差。')
 ct+=tip('新测试只有 5 个天区，按天区重抽的分布离散。若区间跨零，现有数据无法确定哪一版稳定占优。冻结门槛下的假阳性率也仅针对本次噪声混合。')
 page('统计口径','等误报比较能否迁移到新天区？','将同一批外区对照上对齐误报数的比较和直接套用门槛的结果分开。检出率和正确周期恢复率都以 100,000 次注入为分母。',ct)
def heat(metric):
 s=''
 for j,m in enumerate(order):
  x0=97+198*j;w=38
  s+=tx(x0+94,17,names[m],14,colors[m],'middle',600)
  for k,l in enumerate(['1–13','13–80','80–200','200–500','500+']):
   s+=tx(x0+(k+.5)*w,38,l,9.7,'#153750','middle')
  for pi,l in enumerate(P):
   if not j:s+=tx(90,64+pi*31,l,12.5,'#153750','end')
   for mi in range(5):
    v=float(group(f'pm_{pi}_{mi}')[m][metric])
    x=x0+mi*w;y=46+31*pi
    rgb='#%02x%02x%02x'%tuple(round(a*(1-v)+b*v) for a,b in zip((239,245,247),(6,98,108)))
    s+=rect(x,y,w-1.4,29,rgb)+tx(x+18,y+19,dp(100*v,1),11.7,'#14314b' if v<.56 else '#ffffff','middle',500)
 s+=tx(98,219,'纵轴为周期（天），横轴为质量（木星质量），最右一档为 500–1,000。',12.3)
 return svg(226,s)
def matrices():
 ct=h('检出率　/　%')+heat('detection')+h('检出且周期误差小于 5%　/　%')+heat('recovery')
 a=group('pm_2_1');b=group('pm_4_1')
 ct+=h('以褐矮星质量区间为例')
 ct+=p('13–80 木星质量、365.25–1,000 天时，0.5 版、0.4 版、原版分别恢复 '+ '、'.join(pc(a[m]['recovery']) for m in order)+'。把周期延长到 2,000–4,000 天，同一质量档的恢复率变为 '+'、'.join(pc(b[m]['recovery']) for m in order)+'。')
 ct+=tip('每个格有 4,000 个注入正例，混合了四档星等与两类噪声。按 G 再细分的 100 个格保存在 multi/results/summary.csv 中，行名形如 gpm_0_2_1。')
 page('周期与质量','相同的轨道范围内，三种方法分别恢复多少？','统一采用全局匹配误报的门槛。色阶从 0% 到 100%，上下两图共用同一色标。高质量档的暗伴星假设会高估部分发光双星的光心信号。',ct)
def old_failure():
 u=read('former/results/recovery_path.csv')
 v=pick(u,subset='lost3',group='all')
 assert int(v['n'])==4590 and int(v['right_match'])==259
 ct=h('正确周期出现在哪个位置？')
 ct+=stepbar(['任一候选正确','前五名内命中','前三名内命中','第一名正确','入选且周期正确'],[int(v[k]) for k in ['any_correct','top5','top3','top1','right_match']],4590)
 ct+=note('来自 1,705 颗恒星。4,587 条旧记录有三个有效候选，另 3 条缺原版轨道。图中各行互相包含。前五名和前三名按 2% 去重，第一名由模型选择。')
 ct+=h('只有首选正确且通过入选门槛才算恢复')
 ct+=p('对旧区全体 50,000 个对照，重新把 0.5 版的误报匹配到原版的 15 次。4,590 次中有 4,581 次仍然入选。259 个首选正确的全部入选。直接使用校准区冻结的门槛时有 4,549 次入选，正确恢复数同为 259。')
 ct+=p('按宿主整组重抽 2,000 次，首选恢复率为 5.64%，95% 区间为 4.97%–6.36%。另有 1,358 次存在正确候选但没有把它选为第一名，2,973 次仍没有一个正确候选。')
 ct+=h('收紧或放宽正确周期容差')
 rows=read('former/results/tolerance.csv')
 ct+=tab(['相对误差','新候选中命中','首选命中','入选且命中','占 4,590 次'],[[pc(r['tol'],0),n(r['any_new']),n(r['top1']),n(r['matched']),pc(int(r['matched'])/4590)] for r in rows if r['group']=='all'],'small',2)
 ct+=note('固定旧版 5% 失败集合，改变新版评价容差。10% 容差下的数字不能用于衡量相对旧版的新增正确解，因为部分旧解自身也可能达到 10%。')
 ct+=tip('“候选中命中”需要在事后查看真值，只能衡量候选覆盖率。报告中的 259 次是按模拟周期判据恢复的试验数，不是新发现的真实伴星数。','amber')
 page('旧区复盘　Ⅰ','4,590 次旧失败中，首选找回 259 次','逐条锁定 0.4 版等误报时已经检出、旧三路均未提供误差小于 5% 的周期。对全部旧测试序列应用同一个冻结模型，再取出这个子集。',ct)
def old_origin():
 u=read('former/results/recovery_path.csv')
 f=read('former/results/families.csv')
 ct=h('按真实注入周期追踪')
 ct+=tab(['周期（天）','旧失败数','任一候选正确','前三命中','首选恢复','恢复率'],[[l,n(r['n']),n(r['any_correct']),n(r['top3']),n(r['right_match']),pc(int(r['right_match'])/int(r['n']))] for j,l in enumerate(P) for r in [pick(u,subset='lost3',group='p_bin_'+str(j))]],'small',4)
 ct+=p('原失败集中只有 103 条周期短于 1,000 天。对于偏心率在 0.8 至 0.9 的 420 条旧失败，新增候选中 174 条命中，最终恢复 16 条。仅靠高偏心起点尚不足以消除短弧段的周期简并。')
 ct+=h('哪类起点贡献了正确解？')
 names_=['重新优化旧主峰','其他独立峰','半周期起点','倍周期起点','年混叠起点','长周期起点']
 ct+=tab(['起点类型','至少一个命中','仅此类命中','被选为第一','正确且入选'],[[l]+[n(r[k]) for k in ['hits','sole','chosen','recovered']] for l,r in zip(names_,f)],'small',5)
 ct+=note('一条注入可被多类起点命中，第二列不能相加。第一名来源只归于最终选中的起点。还有 2,018 次仍选旧候选，按该集合定义，这些周期均未命中。')
 ct+=h('候选增加也会带来偶然吻合')
 ct+=p('把每条失败记录与同一周期档、其他恒星的失败真周期逐一配对，仍要求原有三个候选都未命中。保持拟合和排序不变，按可用配对平均，预计约有 1,396 次任一候选吻合、200 次首选吻合。实际分别为 1,617 次、259 次。')
 ct+=tip('这项对照使用事后已知的周期档，衡量窄区间里碰巧对上的程度。不能将实际数减去对照数后当作已确认数量。在原失败集合中，年混叠起点未贡献独立的首选恢复。','amber')
 page('旧区复盘　Ⅱ','250 次首选恢复来自 2,000–4,000 天的轨道','长周期起点和倍周期起点贡献了 209 次恢复。起点仅用于启动优化，最终轨道并不固定在起点或其整数倍。',ct)
def change():
 ct=h('在旧区的全部 50,000 次注入中核算损益')
 ct+=scores(group(s=read('former/results/summary.csv')))
 ct+=note('每种方法均误报 15 次。4,590 条失败以外的注入也重新打分。下表用同一旧区的逐条入选标记说明净变化。')
 ct+=tab(['变化来源','相对 0.4 的正确周期数变化'],[['三个旧候选均未命中，新版命中并入选','+259'],['原来有正确候选但未选对，新版改正','+205'],['原来未检出，新版检出且周期正确','+105'],['两版均检出，原来正确的首选变错','−377'],['原来检出且正确，新版未入选','−42'],['合计','+150']],'small',5)
 ct+=p('旧区新增正确周期 569 个，同时损失了 419 个。等误报时正确恢复率从 33.272% 到 33.572%，净增 0.300 个百分点。直接套用冻结门槛，旧区只净增 18 个正确周期，0.4 和 0.5 版误报数分别为 13 和 9。')
 ct+=h('在未参与开发的新区，重复同一套核算')
 r=pick(read('results/decomposition.csv'),protocol='matched',subset='all')
 b=pick(read('results/decomposition.csv'),protocol='matched',subset='both')
 a=pick(read('results/decomposition.csv'),protocol='matched',subset='v4_only')
 c=pick(read('results/decomposition.csv'),protocol='matched',subset='v5_only')
 ct+=tab(['新区子样本','正例数','新增正确','丢失正确','净变化'],[[l,n(x['n']),n(x['gained']),n(x['lost']),f"{int(x['gained'])-int(x['lost']):+,}"] for l,x in [('共同入选',b),('仅新版入选',c),('仅 0.4 入选',a),('全部正例',r)]],'small',3)
 ct+=tip(f"共同入选的注入中，{n(r['lost3_recovered'])} 次从三个旧候选均失败变成正确，{n(r['misrank_fix'])} 次从旧版选错峰变成正确。评价升级效果还要扣除新版丢掉的旧正确解。")
 page('正确周期的增减','从单侧补救数算到全部注入的净变化','把每条注入在两个版本下的“检出且周期正确”逐一对照。只复盘以前的失败样本会漏掉相反方向的损失。',ct)
def recompute():
 ct=h('新测试区中，原来的三路候选还会全部落空吗？')
 u=read('results/recovery_path.csv')
 w=pick(u,subset='lost3',group='all')
 z=int(w['n'])
 ct+=p('在独立天区重新取出 0.4 版已经检出、全部有效候选均错的注入，共 '+n(z)+' 条。这是一批新的失败样本，与旧区 4,590 条没有重复源。')
 ct+=stepbar(['任一候选正确','前五名内命中','前三名内命中','首选正确','入选且周期正确'],[int(w[k]) for k in ['any_correct','top5','top3','top1','right_match']],z)
 ct+=note('首选正式恢复率为 4.84%，按宿主重抽的 95% 区间为 4.33%–5.33%。同档跨宿主对照预计约 300 次偶然首选吻合。若将容差收紧到 1%，正式恢复数降至 74 次。')
 ct+=h('额外要求选峰分数较高会怎样？')
 rows=read('results/reliability.csv')
 ct+=tab(['选峰分数下限','误报数','检出数','正确周期数','正确恢复率','检出后正确率'],[[dp(a['minimum_rank']),n(a['fp']),n(a['tp']),n(a['correct']),pc(a['recovery'],3),pc(a['fraction'])] for a in rows if a['protocol']=='deploy'],'small')
 ct+=note('先使用校准区冻结的门槛，再筛选最大选峰分数。四行互相包含，误报数重新变化，不能与全局等误报比较混用。分数反映模拟分布下的排序能力。')
 a=pick(u,subset='v5_selected',group='all')
 err=int(a['n'])-int(a['right_match'])
 rank=int(a['any_correct'])-int(a['right_match'])
 ct+=h('剩余的错误来自哪里？')
 ct+=p(f"新区等误报下，0.5 版有 {n(err)} 次检出正例的周期不正确。其中 {n(rank)} 次有正确候选但排序未选中，{n(err-rank)} 次所有候选都落在真值容差外。保持当前入选集合不变，如果总能挑中集合内的正确解，恢复率上限为 {pc(int(a['any_correct'])/100000,3)}。")
 ct+=tip('对候选分歧大或未覆盖完整轨道的目标，建议同时保留多组拟合和加速度解，利用更长时间基线或独立 RV 决定轨道。将不确定的长周期信号单列，避免把弧段曲率解释为精确周期。')
 page('新区困难样本与可靠性','增加候选之后，还能从排序上得到多少？','首选命中衡量真实使用时能选对多少，候选集合命中只衡量后续可以尝试的范围。分数筛选的结果用于安排复核。',ct)
def observed():
 ct=h('对 3,489 颗未注入实测恒星直接应用冻结门槛')
 ct+=cards([('427','0.5 版入选'),('418','0.4 版入选'),('210','OpenOrbit 入选')])
 ct+=p('两个混合版本共同入选 417 颗。全部 210 颗原版入选都在交集中。仅 0.5 版入选的 10 颗中，9 颗有 NSS 加速度解，1 颗在所查表中没有记录。仅 0.4 版入选的 1 颗没有查询到 NSS 解。')
 ct+=h('用 Gaia DR4 NSS 主表与增补表核对')
 u=read('nsscheck/brief.csv')
 ct+=tab(['样本','源数','有 NSS','加速度','核心轨道','含辅助轨道','独立光谱'],[[l,n(x['n']),x['any_nss'],x['acceleration'],x['core'],x['ast_any'],x['spectro']] for k,l in [('both_agree','周期相符'),('both_changed','周期改变'),('v5_only','仅新版'),('v4_only','仅旧版'),('all','全部母星')] for x in [pick(u,group=k)]],'small',1)
 ct+=note('共同入选且 |P₀.₅ / P₀.₄ − 1| &lt; 5% 为相符。核心轨道包含天测、VIMO 和天测光谱联合解，辅助轨道包含约束较差或备选解。各类可能重叠，不能横向相加。')
 ct+=h('改变周期的 110 个源中，缺少能独立裁决的光谱解')
 ct+=p('其中 99 颗在新版的周期达到 2,000 天，109 颗的选峰分数低于 0.5。对 16 个有 NSS 天测周期的源，0.5 版吻合 2 个，0.4 版吻合 3 个。只计 10–4,000 天，分别为 2/12 和 1/12。对共同入选的 11 个有独立光谱周期的源，两版都吻合 7 个。')
 ct+=p('例如源 2116706878728545024 的周期由 1,794.13 天变为 1,665.63 天，接近 NSS 的 1,675.84 天。另两个原本吻合辅助解的源在新版失去吻合，这两个辅助解的周期均超过 4,000 天，超出本次注入范围。')
 ct+=tip('NSS 天测解复用了同一批 Gaia 观测。加速度支持非线性运动，却不能确认某个周期。实测入选增加不等于新发现，也无法据此给出星表真实纯度。完整变化表见 multi/nsscheck/changed110.csv。','amber')
 page('真实观测交叉核查','共同入选的 417 颗星中，有 110 颗改变周期','预测评分不使用 NSS。冻结后对双体、多轨道、加速度共六张表按整数源号查询并处理增补解。实测核对与注入试验分开计数。',ct)
def replication():
 ct=h('归档文件的查阅顺序')
 ct+=tab(['相对项目根目录的路径','主要内容'],[
 ['README.md · multi/README.md','环境、命令、字段和复现步骤'],
 ['multi/cases4590.csv · retrospective.csv','原始失败键、逐条周期与峰来源'],
 ['multi/former/results/','旧区复盘，含跨宿主偶然匹配检查'],
 ['multi/external/','母星、过境、配对布局、原版逐条输出'],
 ['multi/predictions.parquet','两版模型的分数与冻结判定'],
 ['multi/results/summary.csv · intervals.csv','主要统计、分组和配对区间'],
 ['multi/results/migration.csv · switches.csv','新增和损失的正确解'],
 ['multi/observed.csv · multi/nsscheck/','实测评分和 NSS 六表回执'],
 ['multi/protocol.sha256 · lock.json','揭示结果前的主代码与冻结模型指纹']],'small left')
 ct+=h('在项目根目录执行核查')
 ct+='<div class="band"><code>sha256sum --check --quiet SHA256SUMS.txt<br>sha256sum --check --quiet multi/protocol.sha256<br>python -B multi/test_paths.py<br>python -B multi/test_refine.py --historical<br>python -B multi/test_eval5.py<br>python -B multi/verify5.py --regenerate</code></div>'
 ct+=p('主包可独立核对决定、主结果和所有新区注入向量。另提供可选的轨道中间结果包，解压到相同根目录可直接重新评分。也可以从归档的过境数据和原版拟合结果重建这些文件。')
 ct+=p('先在旧区诊断过程中修正 32 位与 64 位试验编号比较的兼容性，再对新区计分。此修正未改变模型、候选、门槛和旧区预测。此次仅实行程序内的输入隔离与打分冻结，没有第三方托管。')
 ct+=h('观测与软件来源')
 ct+='<div class="ref">'+p(link('https://users.flatironinstitute.org/~gaia/dr4/','Flatiron Gaia DR4 镜像')+'　　 '+link('https://gea.esac.esa.int/archive/','ESA Gaia Archive')+'　　 '+link('https://www.cosmos.esa.int/web/gaia-users/credits','Gaia 数据致谢'))+p(link('https://arxiv.org/abs/2612.30798','OpenOrbit 方法论文')+'　　 '+link('https://github.com/kareemelbadry/gaiamock','gaiamock 公开实现'))+'</div>'
 page('数据与复现','从汇总表回到每条注入的输入和决定','程序使用 Python、C++17、gaiamock 1.1.0 与原版 OpenOrbit v2.4 的公开实现。保留全部入表规则，仅关闭入表后的 jackknife 诊断。',ct)
def delta3(x):return f'{float(x)*100:+.3f}'
def summary():
 a=g['v5']
 r=pick(read('results/decomposition.csv'),protocol='matched',subset='all')
 t=interval('v5-v4');e=interval('v5-v4','detection')
 test='按天区重抽的恢复率差值区间跨过零，尚不能断言新版稳定优于 0.4 版。' if float(t['lo'])<=0<=float(t['hi']) else '按宿主重抽的恢复率差值区间为 −0.19 至 +0.68 个百分点，跨过零。五个天区还不足以证明新版稳定优于 0.4。'
 ct=cards([('259 / 4,590','旧失败中正式恢复'),(pc(a['detection'],3),'新版伴星检出率'),(pc(a['recovery'],3),'新版正确周期恢复率')])
 ct+=h('五个新天区　/　同一假阳性率 '+pc(a['fpr'],3))
 ct+=scores(g)
 ct+=note('分母为 100,000 次注入，另有 100,000 个配对对照。正确周期要求通过检出门槛且首选周期相对误差小于 5%。末列以已检出的注入正例为分母。原版决定保持不变。')
 ct+=h('新版改进了多少？')
 ct+=p(f"与 0.4 版相比，检出率相差 <b>{delta3(e['estimate'])}</b> 个百分点，正确周期恢复率相差 <b>{delta3(t['estimate'])}</b> 个百分点。逐条核对后，新增 {n(r['gained'])} 个正确周期，同时损失 {n(r['lost'])} 个。恢复率差值的天区配对 95% 区间为 {ci(t)} 个百分点。")
 ct+=p(f"与原版 OpenOrbit 相比，检出率和正确周期恢复率分别相差 {delta3(diff(g,'detection','oo'))} 和 {delta3(diff(g,'recovery','oo'))} 个百分点。在已检出的正例中，新版选对周期的比例低于另外两种方法。")
 ct+=tip(test+f"若直接使用独立校准区冻结的门槛，新版、0.4 版和原版在同一批对照中分别误报 {n(d['v5']['fp'])}、{n(d['v4']['fp'])} 和 {n(d['oo']['fp'])} 次。")
 w=read('results/failures.csv')
 ct+=note(f"原版 200,000 条输入中有 {len(w)} 条明确报告数值失败，其中 {sum(i['positive']=='True' for i in w)} 条为注入。保留所有失败行，按原版未入表处理。")
 ct+=h('哪一步仍然最难？')
 ct+=p('旧区 4,590 次失败中，扩展搜索找到 1,617 次正确候选，但只有 259 次选为第一并通过检出。其中 251 次的观测跨度短于真实周期。将周期容差收紧至 1% 后，全部旧失败只恢复 53 次。长周期候选仍需保留备选解。')
 ct+=note('第 2–3 页复盘旧失败。第 4–6 页说明方法与数据。第 7–16 页报告盲测、误差来源与稳健性。第 17–18 页给出实测交叉核查和复现方法。')
 page('研究摘要　/　GJCC 0.5','多峰开普勒搜索能找回多少伴星周期？','在新的 Gaia DR4 天区，对 G &lt; 16 的 3,478 颗恒星进行暗伴星注入。冻结模型后，比较两代混合管线和原版 OpenOrbit。旧测试区仅用于复盘。',ct,'hero')
def param():
 ct=h('按注入周期分组　/　天')+split('p_bin',P)
 ct+=note('末列为 0.5 恢复率减 0.4 恢复率，单位为百分点。所有分组沿用同一个全局等误报门槛，没有逐档重新选择门槛。星等与质量的分布在各周期档相同。')
 r=group('p_bin_4')
 sw=read('results/switches.csv')
 a=pick(sw,dimension='p_bin',bin='4')
 ct+=p(f"2,000–4,000 天的正例中，0.5 版检出 {n(r['v5']['tp'])} 次，恢复 {n(r['v5']['correct'])} 次，即已检出者中有 {pc(r['v5']['purity_P'])} 的周期正确。与 0.4 相比，该档新增 {n(a['gained'])} 个正确周期、丢失 {n(a['lost'])} 个，净变化为 {int(a['net']):+,} 个。")
 ct+=h('按注入伴星质量分组　/　木星质量')+split('m_bin',M)
 a=group('m_bin_0')
 ct+=p(f"在 1–13 木星质量档，三种方法分别恢复 {n(a['v5']['correct'])}、{n(a['v4']['correct'])}、{n(a['oo']['correct'])} 次，分母各为 20,000。低质量伴星的天测振幅还受主星质量和距离影响。这一档的统计不能直接等同于近邻样本的行星完备率。")
 ct+=tip('所有注入采用暗伴星近似。对贡献显著光通量的伴星，光心位移与质量分数和光通量分数之差有关。两者接近时，光心轨道可能很小，尤其应谨慎解读最高质量档。','amber')
 page('物理参数分层','检出伴星和测准周期之间差多少？','较长的周期可以产生较大的轨道位移，但在有限基线内也可能只看到曲率。两项指标共用各行全部注入作为分母，不能互相替代。',ct)
def brightness():
 ct=h('按宿主 G 星等分组')+split('g_bin',G)
 a=group('g_bin_0');b=group('g_bin_3')
 ct+=p('从 G &lt; 12 到 15 ≤ G &lt; 16，0.5 版检出率由 '+pc(a['v5']['detection'])+' 变为 '+pc(b['v5']['detection'])+'，正确周期恢复率由 '+pc(a['v5']['recovery'])+' 变为 '+pc(b['v5']['recovery'])+'。这同时反映了距离、观测误差和母星构成的变化。')
 ct+=h('按真实轨道偏心率分组')+split('e_bin',E)
 ct+=note('两表末列均为 0.5 版相对 0.4 版正确恢复率的差值，单位为百分点。按真偏心率分组只用于事后评价。每一档的假阳性率可能不同。')
 rows=read('results/period_e.csv')
 ct+=h('真偏心率达到 0.8 时，各周期档的表现')
 ct+=tab(['周期（天）','注入数','0.5 恢复','0.4 恢复','原版恢复','差值（百分点）'],[[l,n(a['n'])]+[pc(a[k]) for k in order]+[delta(float(a['v5'])-float(a['v4']))] for i,l in enumerate(P) for a in [pick(rows,p_bin=str(i),e_bin='3')]],'row')
 ct+=note('高偏心轨道在近心点附近运动很快。少数访次刚好覆盖近心点的程度会影响拟合。第 14 页的选峰实验单独检验是否值得增加高偏心率初值。')
 page('母星亮度和轨道形状','较暗的恒星与高偏心率轨道','四档星等均分试验数，亮星数量较少，每颗亮星重复使用的次数更多。所有分组均采用全局等误报门槛。',ct)
def background():
 ct=h('固定全局等误报门槛，在各天区分别计数')
 rows=[]
 reg=list(js('external/counts.json')['grouped'])
 for k in reg:
  a=group('region_'+k)
  rows.append([k,n(a['v5']['n_pos']),' / '.join(n(a[m]['fp']) for m in order)]+[pc(a[m]['recovery']) for m in order]+[delta(diff(a,'recovery'))])
 ct+=tab(['天区','注入数','误报数（三法）','0.5 恢复','0.4 恢复','原版恢复','差值'],rows,'detail')
 ct+=note('斜线分隔的误报数依次对应 0.5、0.4 和原版。末列为 0.5 减 0.4，单位为百分点。各区域只覆盖所抽历元分片的完整源号范围。')
 ct+=h('误报集中在哪些宿主和背景？')
 u=read('results/false_hosts.csv')
 ct+=tab(['方法','不同宿主','天区数','单星最多误报','实测残差误报','受控噪声误报'],[[names[m],n(a['hosts']),n(a['fields']),n(a['maximum']),n(a['empirical']),n(int(a['n'])-int(a['empirical']))] for m in order for a in [pick(u,method=m,protocol='matched')]],'small',0)
 ct+=h('在两类背景内重新分别匹配假阳性率')
 rows=[]
 for k,l in [('synthetic','受控噪声'),('empirical','实测残差')]:
  a=group('noise_'+k,'within')
  for m in order:
   x=a[m]
   rows.append([l,names[m],n(x['fp']),pc(x['fpr'],3),pc(x['detection'],3),pc(x['recovery'],3),pc(x['recovery1'],3)])
 ct+=tab(['背景','方法','误报','假阳性率','检出率','恢复至 5%','恢复至 1%'],rows,'row')
 ct+=note('每个背景有 50,000 次注入和同数对照。原版每组误报数保持原样，两个混合版本分别重新对齐。因门槛与主表不同，不能将两个恢复数直接相加还原第 1 页。')
 ct+=tip('实测重采样保留了观测误差和部分系统结构，同时会破坏长时间的相位相干性。它只是一项接近真实背景的压力测试，不能替代经过独立确认的单星样本。','amber')
 page('稳健性','同样多的误报，分布在相同的天区吗？','总体误报数对齐，并不保证在每个子样本也相同。这里同时检查误报在宿主上的聚集，以及只比较相同噪声背景时的结果。',ct)
def windows():
 t=read('results/window.csv')
 ct=h('按观测跨度 T 与真周期 P 的比值分组')
 rows=[]
 for k,l in [('lt_0.5','不足半周'),('0.5_1','半周至一周'),('1_2','一至两周'),('ge_2','两周及以上')]:
  a=[pick(t,window=k,method=m) for m in order]
  rows.append([l,n(a[0]['n'])]+[pc(x[z]) for z in ['detection','recovery'] for x in a])
 ct+=tab(['轨道覆盖','注入','0.5 检出','0.4 检出','原版检出','0.5 恢复','0.4 恢复','原版恢复'],rows,'row')
 ct+=note('每颗星按有效过境首末时刻确定 T。“周”指一个完整轨道。四档以 T/P = 0.5、1、2 为界，左闭右开。这里没有要求相位覆盖连续。')
 ct+=p('旧区 4,590 次失败中，3,797 次观测未覆盖一个完整轨道。259 次首选恢复中有 251 次来自这一组，包括 21 次覆盖不到半周。在这类短弧段上，要区分多种相似周期尤其困难。')
 ct+=h('错误周期与混叠位置的距离')
 ct+=tab(['方法','周期错误数','落在半周期','落在倍周期','落在年混叠','三类并集','占错误数'],[[names[m]]+[n(a[k]) for k in ['wrong','half','double','annual','any_alias']]+[pc(int(a['any_alias'])/int(a['wrong']))] for m in order for a in [pick(t,window='all',method=m)]],'small',0)
 ct+=note('仅对每种算法已检出、但首选周期错误的正例检查。将错误周期同真周期的一半、两倍、年和频或差频对应的周期比较，容差 5%。三类可重叠，接近这些位置也有偶然性。')
 ct+=h('真实周期接近一年时')
 rows=[]
 for m in order:
  a=pick(t,window='annual',method=m)
  rows.append([names[m],n(a['n']),n(a['tp']),n(a['correct']),pc(a['recovery']),pc(int(a['correct1'])/int(a['n']))])
 ct+=tab(['方法','注入','检出','正确周期','恢复至 5%','恢复至 1%'],rows,'small',0)
 ct+=tip('末表取真周期与 365.25 天相差小于 5% 的注入。真周期接近一年与采样产生年混叠是两种情况。前者涉及与视差运动的区分，后者可在其他真周期上出现。')
 page('观测基线与混叠','错误周期有多少恰好是谐波或年混叠？','以下是新天区等误报样本的事后诊断。命中一个特殊频率本身不能证明错误机制，尤其当只观测到很短一段轨道时。',ct)
def sensitivity():
 u=read('results/choices.csv')
 ct=h('每次屏蔽一类候选，其他候选分数保持不变')
 labels=['重新优化旧主峰','其他独立峰','半周期','倍周期','年混叠','长周期','全部新增候选']
 rows=[ [l,n(a['masked']),n(a['full_only']),n(a['masked_only']),f"{int(a['net']):+,}"] for l,a in zip(labels,[r for r in u if r['subset']=='v5_selected'])]
 ct+=tab(['屏蔽的起点','屏蔽后正确','仅完整时正确','仅屏蔽后正确','保留该类净增'],rows,'row',6)
 ct+=note('每次只在输出阶段屏蔽一类候选。重复峰与其他特征中的关联信息仍在，结果不能直接解释为删除该模块并重训后的收益。各行净增量不可相加。')
 a=pick(u,subset='v5_selected',origin='additional')
 ct+=p(f"如果用相同的新版排序分数，只在三路旧候选中取第一名，正确数为 {n(a['masked'])}。恢复全部新候选后正确 {n(a['full'])} 次。这个变化只反映固定入选后的选峰效果。")
 ct+=h('去掉高偏心率初值后，重新拟合和排序')
 v=read('results/e_sensitivity.csv')
 rows=[]
 for j,l in enumerate(['全部']+E):
  a=pick(v,subset='v5_selected',group='all' if j==0 else 'e_bin_'+str(j-1))
  rows.append([l,n(a['n']),n(a['recovery_low']),n(a['recovery_full']),n(a['recovery_gain']),n(a['recovery_lost']),f"{int(a['recovery_net']):+,}"])
 ct+=tab(['真偏心率','入选正例','仅中低起点正确','双起点正确','增加','损失','净增'],rows,'row',0)
 a=pick(read('former/results/e_sensitivity.csv'),subset='lost3',group='all')
 ct+=p(f"同样检查旧区 4,590 次失败。只从中低偏心率出发时正式恢复 {n(a['recovery_low'])} 次，加入 e = 0.84 的独立起点后为 259 次，增加 {n(a['recovery_gain'])} 次并损失 {n(a['recovery_lost'])} 次。两种初值都允许迭代到 e = 0.97。")
 ct+=tip('两支都运行时按较小的 χ² 留下一解。高偏心率起点在新区全部入选正例中净增 25 个正确周期，在旧区全部入选正例中净少 21 个。后续可同时保留两支解，让留出访次的预测能力参与选择。','amber')
 page('选峰对照试验','每类候选对最终周期有多少净贡献？','保留新版等误报下已检出的全部正例，只改变周期选择。两个实验均在主评估结束后进行，未用于选择模型或门槛。',ct)
def stability():
 u=read('results/stability.csv')
 ct=h('依次剔除一个天区，重新匹配剩余对照中的原版误报数')
 rows=[]
 for a in u:
  if a['omitted']=='none':continue
  rows.append([a['omitted'],n(a['n']),a['fp']]+[pc(int(float(a[m+'_correct']))/int(a['n']),3) for m in order]+[delta3(a['delta_correct'])])
 ct+=tab(['剔除区','剩余注入','各法误报','0.5 恢复','0.4 恢复','原版恢复','恢复差值'],rows,'row',0)
 ct+=note('末列为 0.5 减 0.4，单位为百分点。每次剔除一个天区后重新计算两版的门槛，原版的入表规则不变。五组高度重叠，不能作为五次独立试验。')
 ct+=p('原版 12 个误报有 11 个来自 101 区。去掉该区后，仅剩 1 个误报用于门槛匹配，恢复率差值仍为正。五个天区逐一剔除时，差值范围为 +0.298 到 +0.600 个百分点。')
 ct+=h('改变允许误报数后，两代混合管线的差距')
 rows=[]
 for a in u:
  if a['omitted']!='none' or int(a['fp']) not in [1,3,5,10,12,15,24,50,100]:continue
  rows.append([a['fp'],pc(a['fpr'],3),pc(int(a['v5_correct'])/100000,3),pc(int(a['v4_correct'])/100000,3),delta3(a['delta_tp']),delta3(a['delta_correct']),delta3(a['delta_correct1'])])
 ct+=tab(['误报数','假阳性率','0.5 恢复','0.4 恢复','检出差值','恢复差值','1% 恢复差值'],rows,'row',4)
 ct+=note('每行都使用全部 10 万个对照。恢复率按周期误差小于 5% 计算，最后一列收紧至 1%。差值单位均为百分点。只有 12 个误报这一行对应原版的实际决定。')
 ct+=tip('如果只允许 3 个误报，0.5 版检出更多，却少恢复 89 个正确周期。按宿主重抽时，主比较的恢复率差值区间也跨过零。部署前应扩大独立对照样本，特别是实测残差中易产生误报的天区。','amber')
 page('门槛敏感性','新版的优势是否依赖少数误报？','这个问题对低假阳性率搜寻尤其重要。以下是事后敏感性检验，不用来挑选最有利的门槛。独立校准的实际表现仍见第 7 页。',ct)
if __name__=='__main__':
 S=read('results/summary.csv');I=read('results/intervals.csv');g=group();d=group(tag='deploy')
 summary();old_failure();old_origin();method();model();samples();thresholds();change()
 param();matrices();brightness();background();windows();sensitivity();stability();recompute();observed();replication()
 assert len(pages)==18
 save()
