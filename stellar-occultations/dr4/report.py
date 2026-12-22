"""Static narrative and figures for the 22 Dec 2026 snapshot. Needs WeasyPrint 70 and Noto Sans CJK SC."""
from pathlib import Path
import html,json,math
import pandas as pd,numpy as np
root=Path('results')
out=Path('Gaia_DR4_Occultations_v3.pdf')
summary=json.loads((root/'summary.json').read_text())
a,b,c=[summary[k] for k in ('A','B','control')]
q=pd.read_csv(root/'contact.csv');img=pd.read_csv(root/'image_samples.csv')
r=pd.read_csv(root/'recovery.csv');ev=pd.read_csv(root/'audit_events.csv')
n=summary['noise'];sham=summary['sham']
C='#103447'; T='#077567'; O='#bc552b'; S='#506c7b'; B='#316ba0'
def svg(w,h,body):return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" style="display:block;width:100%">{body}</svg>'
def line(x,y,u,v,c='#d3dee1',sw=1):return f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{c}" stroke-width="{sw}"/>'
def rect(x,y,w,h,c):return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>'
def label(x,y,z,c=S,fs=13,anchor='start',weight=400):return f'<text x="{x}" y="{y}" fill="{c}" font-size="{fs}" text-anchor="{anchor}" font-weight="{weight}">{z}</text>'
def table(head,rows,cls=''):
    return '<table class="'+cls+'"><thead><tr>'+''.join('<th>'+str(i)+'</th>' for i in head)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(i)+'</td>' for i in row)+'</tr>' for row in rows)+'</tbody></table>'
def box(title,s):return f'<div class="box"><b>{title}</b><div>{s}</div></div>'
def section(txt):return f'<h2>{txt}</h2>'
def note(s):return f'<div class="note">{s}</div>'
def p(s):return '<p>'+s+'</p>'
def metric(items):return '<div class="metrics">'+''.join(f'<div><strong>{k}</strong><span>{s}</span></div>' for k,s in items)+'</div>'
def chart1():
    arr=[90,352,1144,6353,12678,19065,57660,81624,104579];edges=[0,.10,.25,.5,1,1.5,2,3,4,5]
    body=label(2,19,'配对面密度  /  4–5″ 环带面密度',C,14,'start',600)
    for v in [0,.5,1]:
        y=174-115*v
        body+=line(38,y,676,y)+label(30,y+5,f'{v:.1f}',S,12,'end')
    for j,k in enumerate(arr):
        val=k/(edges[j+1]**2-edges[j]**2)/(104579/9)
        x=44+j*70.5;y=174-115*val
        body+=rect(x,y,56,174-y,T if j<4 else '#7ca2b1')+label(x+28,y-6,f'{val:.2f}',C,13,'middle',600)+label(x+28,193,f'{edges[j+1]:g}″',S,12,'middle')
    return svg(680,217,body+label(676,214,'每个环带的外边界',S,12,'end'))
def points(data,ymin,ymax,yticks,unit,series,shade,ht=178):
    x=lambda j:72+(j-1)*72
    y=lambda v:ht-30-(ht-68)*(v-ymin)/(ymax-ymin)
    body=label(2,16,unit,C,14,'start',600)
    for i,(k,s,c,scale) in enumerate(series):
        body+=line(365+141*i,10,387+141*i,10,c,3)+label(392+141*i,15,s,c,13)
    for j in shade:
        body+=rect(x(j)-22,29,44,ht-56,'#fdebdc')
    for v in yticks:body+=line(48,y(v),674,y(v))+label(41,y(v)+4,f'{v:g}',S,12,'end')
    for j in range(1,10):body+=label(x(j),ht-8,'AF'+str(j),O if j in shade else S,12,'middle')
    for k,s,c,scale in series:
        last=None
        for j,v in zip(data.af,data[k]/scale):
            if not np.isfinite(v):last=None;continue
            px=x(j);py=y(v)
            if last:body+=line(*last,px,py,c,2.1)
            last=(px,py)
            body+=f'<circle cx="{px}" cy="{py}" r="4" fill="{c}" stroke="white" stroke-width="1"/>'
    return svg(680,ht,body)
def pixels(num):
    sid=4071609209744126720 if num==1527 else 4066583685674458112
    z=img[img.star==sid]
    cm=np.array([[241,245,246],[161,204,198],[38,142,136],[8,79,88],[13,43,63]])
    body=''
    for j in range(1,10):
        im=z[z.af==j]
        if num==10:
            if j==1:continue
            a=im[[f'ac{i}' for i in range(12)]].to_numpy().T
            w=4.40;h=4.3;origin=4+(j-2)*84
        else:
            a=im.rate.to_numpy()[None,:];w=3.88;h=21;origin=4+75*(j-1)+(18-a.shape[1])*w/2
        for (row,col),v in np.ndenumerate(a):
            v=np.sqrt(np.clip(v/(125000 if num==10 else 5900),0,1))*3.9999
            k=int(v);color='#%02x%02x%02x'%tuple(np.rint(cm[k]*(1-v+k)+cm[k+1]*(v-k)).astype(int))
            body+=rect(round(origin+col*w,2),round(1+row*h,2),w+.05,h+.05,color)
        body+=label(origin+w*a.shape[1]/2,h*a.shape[0]+17,f'AF{j}',S,12,'middle')
    return svg(680,75 if num==10 else 44,body)
def recoveryplot():
    body=label(2,15,'新增触发率  /  %',C,14,'start',600)
    for i,(s,c) in enumerate([('单点测光',B),('单点与影像',T),('相邻双点与影像',O)]):
        body+=rect(226+i*138,4,12,12,c)+label(244+i*138,15,s,c,13)
    for v in [0,25,50,75,100]:
        y=197-1.52*v;body+=line(42,y,675,y)+label(34,y+5,str(v),S,12,'end')
    for i,t in enumerate(r[r.ratio==1].itertuples()):
        for j,(k,c) in enumerate([('single_new',B),('single_image_new',T),('pair_image_new',O)]):
            val=100*getattr(t,k)/t.trials
            x=68+i*126+j*26
            body+=rect(x,197-1.52*val,22,1.52*val,c)
        body+=label(105+i*126,218,f'{t.duration:g} 秒',S,13,'middle')
    return svg(680,232,body)
css="""
@page {size:A4;margin:0}*{box-sizing:border-box}body{font:15.5px/1.63 'Noto Sans CJK SC',sans-serif;color:#183a48;margin:0;background:white;-webkit-print-color-adjust:exact;font-variant-numeric:tabular-nums}
.page{width:210mm;height:297mm;padding:13mm 15.5mm 13mm;position:relative;break-after:page}.page:last-child{break-after:auto}
header,footer{display:flex;justify-content:space-between;align-items:center;color:#476371;font:600 12.8px/1.5 'Noto Sans CJK SC';letter-spacing:1.2px}
header{border-top:4px solid #113a4e;padding-top:10px;margin-bottom:24px}header b{color:#06786a}footer{position:absolute;left:15.5mm;right:15.5mm;bottom:10mm;padding-top:8px;border-top:1px solid #bccfd3;font-size:11.6px;letter-spacing:.65px}
h1{font-size:30px;line-height:1.35;color:#103447;margin:0 0 10px;font-weight:700;letter-spacing:-.5px}
.lead{color:#41606f;font-size:16.3px;line-height:1.65;margin:0 0 17px}
h2{color:#0b7168;margin:20px 0 7px;font-size:18.7px;line-height:1.45;letter-spacing:.2px}
p{margin:7px 0 10px}b{color:#103447}.note{font-size:13.1px;color:#4f6874;line-height:1.62;margin:6px 0 11px}.box{padding:12px 17px 13px;border-left:4px solid #10796e;background:#edf6f4;margin:17px 0 0;font-size:14.7px;line-height:1.62}.box b{display:block;color:#086556;margin-bottom:3px;font-size:16px}
.metrics{display:flex;margin:16px 0 19px;padding:12px 0 14px;border-top:1px solid #bdced3;border-bottom:1px solid #bdced3;gap:12px}.metrics>div{flex:1}.metrics strong{display:block;color:#0b7267;font:700 30px/1.35 'Liberation Sans',sans-serif}.metrics span{color:#446471;font-size:13.4px}
table{border-collapse:collapse;width:100%;font-size:14px;line-height:1.52;margin:9px 0 10px}th{background:#173d50;color:white;font-weight:500}td,th{padding:8px 9px;text-align:right;vertical-align:middle}td{border-bottom:1px solid #d6e3e5}td:first-child,th:first-child,.left td,.left th{text-align:left}tbody tr:nth-child(even){background:#f1f6f6}.tiny td,.tiny th{font-size:13px;padding:6px 8px}
svg{margin-top:10px}svg text{font-family:'Noto Sans CJK SC',sans-serif}.id{font-family:'Liberation Mono',monospace;letter-spacing:-.2px;font-size:13.3px}
.page:nth-of-type(5) p,.page:nth-of-type(6) p{font-size:14.6px;line-height:1.53}.page:nth-of-type(5) h2,.page:nth-of-type(6) h2{margin-top:14px}.page:nth-of-type(6) svg{width:92%!important;margin:0 auto}.page:nth-of-type(5) .box{margin-top:10px}
a{color:#126c79;text-decoration:underline;text-underline-offset:2px}ol{padding-left:23px;margin:8px 0 0}li{margin:6px 0;font-size:14px;line-height:1.5}
"""
pages=[]
def page(subject,title,lead,body):
    k=len(pages)+1
    pages.append(f'<section class="page"><header><span>GAIA DR4　 /　 小行星掩星</span><b>{subject}</b></header><main><h1>{title}</h1><div class="lead">{lead}</div>{body}</main><footer><span>天体测量与时域测光　 ·　 2026 年 12 月 22 日　 ·　 实测更新</span><span>{k:02d}　/　10</span></footer></section>')
def labelrate(t):
    k,m,lim=t
    if not m:return '暂无可检验窗口'
    return f'{k}/{m}（{100*k/m:.2f}%）'
def rate3(t,f=1,col='single_image_new'):
    row=r[(r.ratio==f)&(r.duration==t)].iloc[0]
    return f'{100*row[col]/row.trials:.2f}%'
def numtext(t):
    return f'{t[0]}/{t[1]}' if t[1] else '—'
tmp=pd.read_csv(root/'strata.csv')
rateA=f'{100*tmp[(tmp.duration==3)&(tmp.cohort=="A")].efficiency.iloc[0]:.2f}%'
ia=q[q.number_mp==1527];ib=q[q.number_mp==10]
page('01　/　主要结果','百万次过境中，哪些交会值得复查？',
'两条搜索路径找到三次标称轨迹穿过恒星方向的交会。两次有同步恒星记录，但预测降幅都远小于实测误差。现有数据尚不能确认掩星。',
metric([('1,045,761','完成恒星匹配的真实过境'),('44','方案 A 进入复核的配对'),('2,176','方案 B 回算的扫描窗口')])+
section('最值得保留的三次几何交会')+
table(['小行星及日期（UTC）','最小角距 / 角半径','弦时长','实测判读'],[
['1527　2015-10-01','3.53 / 4.76 mas','0.34 秒','AF1 部分重叠，约 0.11σ'],
['10　　2017-03-19','49.71 / 101.58 mas','16.15 秒','恒星无同步窗口'],
['10　　2017-08-09','36.11 / 134.91 mas','125.65 秒','预报入掩，合计约 0.06σ']],'left')+
note('数值来自 Gaia 视角的 JPL 星历及 SBDB 圆盘直径。σ 表示按背景星基线和已发布误差估计的预期测光信噪比。点源与圆盘的标称相交不能确证通量下降。')+
section('两条路径各自回答什么问题')+
p('<b>方案 A　从已记录的轨迹找星。</b> 以 41,598 颗小行星的 1,045,761 次合格过境为分母。交叉匹配得到 283,545 对，44 对在估计曝光区间内进入 20 mas 范围。已对这 44 对全部请求并取得 JPL 星历。')+
p('<b>方案 B　从轨道回算历史交会。</b> 独立选择 30 颗小行星，用 JPL 轨迹和 Gaia 指令扫描律反推。675 个窗口未找到同期小行星记录，其中 47 个属于 10 号小行星，1 个预报穿越恒星。该试验覆盖范围小于方案 A，两者有重叠。')+
section('目前可以量化的灵敏度')+
p(f'真实恒星噪声上的 150 万次注入显示，若等亮混光、全掩 3 秒，单点测光并要求同一 CCD 影像支持时，新增触发率为 <b>{rate3(3)}</b>。只取 A 组恒星时为 {rateA}。两者均以满足质量条件的过境为限。')+
box('为什么还不能估计掩星发生率',f'百万次过境是几何筛选的样本量。近距离混光会改变窗口归属和门控，未取回的历元也不能计作未触发。错位对照的几何配对数与真实轨迹相近，目前不宜据此推算总体掩星发生率。'))
page('02　/　样本与选择效应','从 904 万行 CCD 记录到 104.6 万次过境',
'按小行星编号与过境编号去重，保留分片边界处的完整轨迹。每次合格过境都完成了背景星查询，包括没有找到恒星的过境。',
table(['筛选步骤','数量','统计单位'],[
['ESA 的 00、01、02 三个分区','9,042,028','太阳系天体 CCD 行'],
['与 sso_source 合并，只取 type = 3','9,036,455','小行星 CCD 行'],
['按 source_id 与 transit_id 分组','1,236,427','实际过境'],
['至少 5 个可用位置，跨度 15–60 秒','1,045,761','完成匹配的独立过境'],
['5″ 圆内至少有一颗恒星','125,965','有背景源的过境'],
['传播后距轨迹段不超过 100 / 50 / 20 mas','217 / 116 / 44','过境与恒星配对']],'tiny')+
p('每条短弧同时拟合观测位置和扣除轨道残差后的位置。两者的中心角距中位数为 146 mas，主要来自垂直扫描方向。初筛采用 Gaia 轨道重建中心，外部复核再用 JPL。')+
section('越靠近轨迹中心，星表配对越少')+chart1()+
note('图 1　以 J2017.5 星表位置和轨迹中点计算静态角距，按环带面积归一化。0.5″ 内与 4–5″ 环带的面密度之比为 0.546，按小行星分组重抽 2,000 次得到 95% 区间 0.518–0.573。')+
box('近距离选择效应限制了错位对照的解释','混光、窗口冲突、星表识别及小行星能否进入已发布样本都可能影响这个比值。它提示近轴配对不足，尚不能把缺少的 45.4% 归因于某个单独机制或解释为漏检率。')+
note('36 个查询批次均通过覆盖、ID 唯一性和圆锥半径检查。分区按文件顺序选取，未按直径或天区随机化。5″ 搜索半径可能遗漏极快运动源。'))
page('03　/　方案 A 的重点个例','1527 号交会时，窗口变暗晚了约 27 秒',
'2015-10-01 11:19:36.214 UTC　·　背景星 Gaia DR4 4071609209744126720<br>小行星与恒星产品共享过境编号 38852592271270149。',
metric([('0.340 s','预报全掩弦时长'),('0.110 s','落入首块 CCD 的时间'),('0.047%','按星等估算的降幅')])+
points(ia,0,16,[0,5,10,15],'通量  /  千电子每秒',[('flux','逐 CCD 测光',B,1000),('window_rate','窗口求和',T,1000)],[1],173)+
points(ia,-50,420,[0,100,200,300,400],'沿扫描方向的光心  /  mas',[('al_mas','天测位置',B,1)],[1],154)+pixels(1527)+
note('图 2　浅橙色标出预报覆盖的 AF1。下方是 AF1–9 实测一维窗口，采用统一平方根色阶，深色对应较多电荷。AF8、AF9 的光心解失效。AF9 的低测光点仍画出供诊断。')+
p('AF1–6 光心漂移为 15.02 mas/s，与预报投影速度 14.96 mas/s 接近。AF7 的窗口通量才显著下降，中心时刻已比预报晚 26.90 秒，符合移动亮源逐渐离开窗口的表现。')+
p('目录星等给出 0.047% 预测降幅。用其他过境的 273 电子/秒与 AF1 实测总光归一化，降幅为 0.050%，相当于损失 6.8 电子/秒，误差约 63 电子/秒。窗口类别不同，缺少同类基线。')+
box('几何概率对额外系统误差敏感','50 万次抽样纳入恒星五参数协方差、JPL 误差椭圆和直径误差。仅用标称误差时穿越概率为 99.74%，额外加入 1、2、5 mas 的各向同性误差后，分别降至 87.18%、72.85%、54.85%。'))
page('04　/　方案 B 的重点个例','10 号小行星在没有 SSO 记录时仍可回算',
'2017-08-09 20:03:08.430 UTC 预报入掩　·　Gaia DR4 4066583685674458112<br>恒星过境编号 76363365151028450。该次扫描前后 60 秒内没有对应的小行星观测行。',
points(ib,1.53,1.68,[1.54,1.58,1.62,1.66],'通量  /  百万电子每秒',[('flux','逐 CCD 测光',B,1e6),('window_rate','窗口求和',T,1e6)],[8,9],186)+pixels(10)+
note('图 3　AF8–9 名义上位于掩内。下方展示 AF2–9 每块 CCD 的 18 × 12 实测窗口，统一平方根色阶，负值仅在图中截为零。AF1 的跨扫描合并不同，未并入影像序列。')+
section('轨道几何允许发生，恒星贡献却极小')+
p('9 次曝光均使用门控 8，每块积分约 0.252 秒。相对视场中心时刻，预报入掩在 +2.12 秒，AF7、AF8、AF9 的中心在 +0.41、+5.27、+10.13 秒。20 万次误差抽样中，AF8 和 AF9 均完全被覆盖的比例为 95.3%，加 5 mas 后为 83.1%。换用恒星完整协方差，两者为 95.5% 和 83.5%。')+
p('其他过境的恒星约 254 电子/秒，这次约 160 万电子/秒。若完全混光，最大相对降幅约 159 ppm，AF8 与 AF9 合计预期信噪比约 0.064。后两点的测光均值较前七点高 0.53%，窗口求和则低 0.44%，均不足以分离微弱的恒星贡献。')+
section('另一次穿越缺少同步恒星数据')+
p('2017-03-19 00:53:18.949 UTC，预报 10 号小行星掩过 Gaia DR4 4076997946254180352。已查到 4 条小行星 CCD 记录，但恒星最近的时刻距预报扫描中心约 1.77 小时，无法验证。')+
box('两次交会都说明了反向预报的价值','3 月只有 4 条小行星记录，8 月无同期记录，都不会通过要求至少 5 条位置的短弧筛选。两例均未取得可确认的独立恒星减光信号。'))
from scipy.stats import binomtest
null=pd.read_csv(root/'null3.csv')
ss=pd.read_csv(root/'sensitivity.csv')
ph=pd.read_csv(root/'phase_null.csv')
sens=ss[ss.duration==3].iloc[0]
eff=null[null.effective]
pos=eff[eff.single_image]
sub=eff[eff.stable_outside]
def fmt(k,m):
    if m==0:return '—'
    lo,hi=binomtest(int(k),int(m)).proportion_ci(confidence_level=.95,method='wilson')
    return f'{k}/{m}（{100*k/m:.2f}%）',f'{100*lo:.2f}–{100*hi:.2f}%'
def nullrow(title,g,field):
    return [title,*fmt(int(g[field].sum()),len(g))]
def detailsrow(title,g):
    return [title,g['targets'],g['data'],g['coincident'],g['scored'],numtext(g['single_image'])]
aearly=summary['time_shift']['A_single_image']
def status(num):
    t=ev[(ev.number_mp==num)&(ev.route=='A')].iloc[0]
    return {'tested':'可评分','insufficient_quality':'质量不足','outside_good_exposure':'曝光未覆盖','incomplete':'产品未齐','no_joint_epoch':'无同步记录'}[t.status]
page('05　/　误报检验','把轨迹移开，近距离配对并没有减少',
'同一批 1,045,761 次过境中，保持扫描时刻和速度不变，把预报轨迹沿法向分别平移 ±1.5″。三组均使用 20 mas 的有限轨迹距离阈值。',
metric([('48','负向错位配对'),('44','原轨迹配对'),('52','正向错位配对'),('0.88','实际配对数 / 对照均值')])+
p('原轨迹每百万次过境有 42.1 对，对照均值为 47.8 对。几何筛选没有出现明显超额。三组共用 5″ 搜索圆和星场，且原轨迹附近存在选择效应，不能用 50 除以 44 来估计污染比例。')+
section('逐 CCD 核查覆盖了多少配对')+
table(['搜索路径','送检','三类齐全','同步','可评分','联合触发'],[
detailsrow('A　原轨迹',a),detailsrow('B　近距复核',b),detailsrow('A　两侧错位',c)],'tiny')+
note(f'同步要求在预测参考时间 ±60 秒内有且仅有一个过境同时含测光、天测和影像。A 中 {a["shared"]} 次与小行星共用过境编号。可评分还要求满足第 6 页的质量条件，且 3 秒诊断窗覆盖有效曝光。横线表示没有可评分窗口，单独分析的门控案例见第 4 页。')+
p(f'A 的最近时刻前后各移 12 秒，测光与影像联合触发 {numtext(aearly)} 次。真实和错位组都用短弧最近时刻及统一 3 秒模板检查异常，单个物理事件另用 JPL 接触时间。')+
section('真实噪声中，偶然触发有多常见')+
table(['3 秒伪事件，限有效重叠','触发数及比例','95% Wilson 区间'],[
nullrow('单块 CCD 测光',eff,'single'),nullrow('同一 CCD 测光与影像',eff,'single_image'),
nullrow('相邻两块均获影像支持',null[null.two_effective],'pair_image')],'tiny')+
note(f'每个非目标过境仅在片段中点随机偏移 +12 或 −12 秒一次。共有 {len(null):,} 次，{len(eff):,} 次有有效曝光。区间按独立过境计算，重复恒星及固定相位会限制其适用性。')+
box('检查伪事件的窗外通量',f'联合触发来自 {len(pos)} 次过境、{pos.star.nunique()} 颗恒星。其中一例整段偏暗。事后要求窗外至少有三点，且两路通量中位数均在基线的 5% 内，剩 {len(sub)} 个窗口、{int(sub.single_image.sum())} 次联合触发。这一附加条件未用于主结果。'))
page('06　/　注入恢复','短于一次曝光的掩星最容易漏检',
f'从 {n["stars"]} 颗恒星的 {n["transits"]:,} 次非目标过境抽样，保留 {n["samples"]:,} 个有效 CCD 的实际时刻和噪声。每组 10 万次，共 150 万次。对同一组时刻，先测原有触发，再统计注入后新增的触发。',
recoveryplot()+note('图 4　前景与恒星等亮时的条件恢复率。随机选择过境，再将全掩中心均匀置于首、末曝光界定的区间内。保留曝光空隙和坏点。')+
table(['全掩时长','无前景','等亮','前景亮 3 倍','等亮双点'],[[f'{t:g} 秒',rate3(t,0),rate3(t),rate3(t,3),rate3(t,1,'pair_image_new')] for t in [.5,1,3,5,10]],'tiny')+
note('前三个百分比均要求同一块 CCD 有测光和影像触发。最后一列要求相邻两块同时通过，分母仍是全部注入，已包含不跨越两块 CCD 的情形。')+
section('如何从实测序列得到这些数字')+
p('仅使用未门控曝光，每次过境至少 6 块 CCD 可用。逐 CCD 比对 Gaia 处的 TCB 与扣除重心改正的测光时刻，差值小于 0.03 秒。每块 CCD 同类别至少需有 5 个其他过境建立稳健基线。')+
p('按全掩与 4.417 秒曝光的重叠比例扣减恒星通量，并用前景光稀释。测光及背景扣除后的窗口求和都须下降至少 10%，单点要求 5σ，双点每点 3σ。两者来自同一窗口，显著性不能相乘。')+
box('样本差异比模拟抽样误差更重要',f'等亮、3 秒时的联合恢复率为 {rate3(3)}。按恒星整组重抽 2,000 次，95% 区间为 {100*sens.cluster_low:.1f}%–{100*sens.cluster_high:.1f}%。固定实测噪声的注入未模拟前景额外光子噪声、光心变化、重新分配窗口或门控。它不能换算为百万次过境的总体检出率。'))
zst=pd.read_csv(root/'strata.csv')
def strow(k,dur=3):
    return zst[(zst.duration==dur)&(zst.cohort==k)].iloc[0]
def fstr(k,dur):return f'{strow(k,dur).efficiency*100:.1f}%'
def stratum(k,title):
    zz=strow(k)
    return [title,int(zz.stars),f'{zz.transits:,}',fstr(k,1),fstr(k,3),fstr(k,5)]
def plot_strata():
    body=label(4,16,'等亮混光、3 秒全掩的新增联合触发率',C,14,'start',600)
    X=lambda v:128+484*v
    for f in [0,.25,.5,.75,1.]:
        body+=line(X(f),30,X(f),183)+label(X(f),203,f'{int(f*100)}%',S,12,'middle')
    for j,(k,title) in enumerate([('G<18','G < 18'),('18-19','18 ≤ G < 19'),('19-20','19 ≤ G < 20'),('G>=20','G ≥ 20')]):
        z=strow(k)
        y=49+39*j
        body+=label(112,y+4,title,C,14,'end')+line(X(z.star_q025),y,X(z.star_q975),y,T,3)+label(675,y+5,fstr(k,3),C,14,'end',600)
        for val in [z.star_q025,z.star_q975]:body+=line(X(val),y-5,X(val),y+5,T,1.8)
        body+=f'<circle cx="{X(z.efficiency)}" cy="{y}" r="6" fill="{T}" stroke="white" stroke-width="1.3"/>'
    return svg(680,212,body)
page('07　/　亮度与灵敏度','平均恢复率高估了近遇样本的灵敏度',
f'方案 A 的 44 颗背景星有 37 颗在 G ≥ 20 的暗端。仅用 A 组恒星的其他过境，在等亮、3 秒全掩时，联合恢复率为 {fstr("A",3)}，比整个噪声样本低 {(strow("all").efficiency-strow("A").efficiency)*100:.1f} 个百分点。',
plot_strata()+note('图 5　按 Gaia 星表平均 G 星等分组，横线为按恒星整组重抽的 95% 区间。亮端恒星很少，区间只反映已有样本内的波动。')+
table(['背景恒星','恒星数','噪声过境','1 秒','3 秒','5 秒'],[stratum('G<18','G < 18'),stratum('18-19','18 ≤ G < 19'),stratum('19-20','19 ≤ G < 20'),stratum('G>=20','G ≥ 20'),stratum('A','仅 A 组'),stratum('control','仅错位对照')],'tiny')+
note('前四行按星等分箱，后两行按搜索路径重新分组，不能相加。B 组可用恒星较少，仅纳入总体及星等统计。各组均复用第 6 页的抽样，未增加独立试验。')+
section('为什么优先找背景星更亮的交会')+
p(f'等亮、1 秒全掩在单次未门控曝光中最多造成约 11.3% 的降幅，只略高于 10% 阈值。A 组此时只恢复约 {fstr("A",1)}。暗星的测光噪声和影像求和误差使 5σ 要求更难满足。')+
box('筛选时应先估算可观测的恒星损失','先用星历误差抽样确定弦时长与每块 CCD 的交叠，再按星等估计背景星对总光的贡献。对完全未分辨的混合光，若前景亮度超过恒星的 9 倍，即使遮挡整次曝光，也无法产生 10% 的真实降幅。'))

page('08　/　预报与排序','三个标称交会之外，还有哪些不确定性？',
'若星历、恒星自行或直径缺失，几何筛选无法直接给出遮挡结论。这里把实测直径、假设反照率及错位对照分开处理。',
section('方案 A 的 44 对中，12 对能直接比较角距和半径')+
p('44 对均有 Gaia 视角的 JPL 位置，34 对有完整恒星自行和视差，17 对有 SBDB 直径，两者兼有 12 对。只有 1527 号的轨迹在标称半径内。初筛最接近的 831948 号从约 0.53 mas 变为约 471 mas，说明短弧排名不能替代外部复核。')+
table(['小行星','角距 / 半径（mas）','几何判断','恒星资料'],[
['55324','3.38 / 2.58','标称未穿越',status(55324)],['1747','5.49 / 4.56','标称未穿越',status(1747)],
['27332','1.37 / 1.76','仅低反照率情景',status(27332)],['100948','1.73 / 1.93','仅低反照率情景',status(100948)]],'tiny')+
p('34 颗具有完整传播参数的恒星中，22 颗被 Gaia 标记为天测不可靠，包括 55324 和 100948 号对应的背景星。1527 号对应恒星未被标记。')+
p('55324 号采用各向同性恒星误差时，5 万次模拟约 35% 穿越，完全混光下无一次预计降幅达 10%。用完整协方差重算，穿越概率降到 26.4%。天测标志限制了这些形式概率的可信度。')+
p('另有 22 对具备恒星传播参数但缺少直径。按绝对星等与几何反照率 0.03、0.14、0.50 换算，只有上表后两例在 0.03 时标称穿越，对应弦时长约 0.11、0.23 秒。两例都没有可靠直径支持。')+
section('方案 B 的独立扫描回算')+
p('对编号 1–20、120–129 的小行星，用 12 小时间隔的 Gaia 视角 JPL 轨道插值，结合指令扫描律的两视场方向，先按 100 秒步长粗搜，再用 10 秒网格细化。横向容许偏差为 0.36°。')+
p('2,176 个窗口中，1,501 个与已发布过境相差不到 60 秒。对这 30 颗小行星的 1,626 次已发布过境，预测扫描覆盖率为 92.3%。其余 675 个预测窗口可能包括停机、漏配或未获取窗口的时段。')+
box('804 对背景源中有 2 次标称穿越','328 个窗口内有 804 个配对，其中 221 对无同期小行星记录。按圆盘半径检查全部配对，66 对缺少完整恒星传播参数。对距离最近的 4 对重新计算逐时刻 JPL 星历。两次标称穿越均来自 10 号小行星。'))
from scipy.stats import spearmanr
motion=pd.read_csv(root/'motion.csv')
ma=motion[motion.route=='A'];mc=motion[motion.route=='control']
def stats_motion(m):
    x=m.expected_mas_s
    y=m.slope_mas_s
    return [len(x),int((x*y>0).sum()),f'{spearmanr(x,y).statistic:.3f}',f'{np.median(abs(y-x)):.2f}']
def plot_motion():
    width=680;ht=325
    mu=min(-12,math.floor(motion.expected_mas_s.min()/4)*4,math.floor(motion.slope_mas_s.min()/4)*4)
    mx=max(16,math.ceil(motion.expected_mas_s.max()/4)*4,math.ceil(motion.slope_mas_s.max()/4)*4)
    span=mx-mu
    body=label(3,16,'实测光心漂移  /  mas s⁻¹',C,14,'start',600)
    for k,(title,frame,color) in enumerate([('原轨迹　·　JPL',ma,T),('错位轨迹　·　短弧',mc,O)]):
        x0=43+k*337
        x=lambda v:x0+245*(v-mu)/span
        y=lambda v:284-245*(v-mu)/span
        body+=label(x0+125,33,title,color,14,'middle',600)
        for v in np.arange(mu,mx+1,4):
            col='#a7b8bc' if v==0 else '#e0e7e9'
            body+=line(x(mu),y(v),x(mx),y(v),col)+line(x(v),y(mu),x(v),y(mx),col)
            body+=label(x0-7,y(v)+4,int(v),S,12,'end')+label(x(v),300,int(v),S,12,'middle')
        body+=line(x(mu),y(mu),x(mx),y(mx),'#84a3ab',1.6)
        for j in frame.itertuples():
            u,v=x(j.expected_mas_s),y(j.slope_mas_s)
            body+=f'<circle cx="{u}" cy="{v}" r="4.3" fill="{color}" fill-opacity=".77" stroke="white" stroke-width=".65"/>'
            if j.number_mp==1527:body+=label(u-10,v-1,'1527',C,12,'end',600)
    return svg(width,ht,body+label(338,321,'小行星预报投影速度  /  mas s⁻¹',C,14,'middle',600))
page('09　/　天测交叉检查','恒星窗口的光心在跟随谁移动？',
'把每次交会前六块 CCD 上的光心位置拟合为直线，与小行星沿扫描方向的预报速度比较。原轨迹配对有明显相关性，错位配对则更接近静止星的表现。',
plot_motion()+note('图 6　每点代表一个过境。对角线为速度相等。原轨迹采用 JPL 速度，错位轨迹保留 Gaia 短弧速度。两个面板采用相同坐标范围。重合点未加人为偏移。')+
table(['样本','过境数','同号','秩相关系数','绝对差中位数（mas/s）'],[['原轨迹',*stats_motion(ma)],['错位对照',*stats_motion(mc)]],'tiny')+
section('光心漂移能否独立确认掩星？')+
p('A 有 39 对唯一同步，均与小行星共用过境编号。其余 4 对无同步，311120 号对应两个窗口，未评分。34 个过境的光心漂移方向与 JPL 一致，速度绝对差的中位数为 0.44 mas/s。这表明许多恒星窗口受到移动前景影响。')+
p('拟合只用 AF1–6 中至少 4 个有效的未门控光心，按位置误差加权。表中秩相关使用 Spearman 系数。配对以 Gaia 短弧为条件，两个样本的亮度和扫描速度分布未严格匹配，相关性只作诊断。')+
box('预期的掩星光心偏移远小于移动前景的漂移','假设两源未分辨、单块曝光内窗口响应恒定。用其他过境的星光与实测总光估算，1527 号 AF1 因遮挡额外偏移约 0.018 mas，误差 1.29 mas。10 号 AF8、AF9 仅约 0.0020 和 0.0013 mas，误差分别为 0.37 和 0.51 mas。现有天测无法单独证实遮挡。'))

def link(url,txt):return f'<a href="{url}">{txt}</a>'
gh='https://github.com/phillippro/Gaia-DR4/tree/main/stellar-occultations/dr4'
def availability():
    missing=148-a['data']-b['data']-c['data']
    if missing==4:return '剩余 4 个错位对照的三类产品均未取回。主表中 3 个来自局部环境处理，1 个来自拥挤场处理，均未计入未检出。'
    if missing:return f'仍有 {missing} 个错位对照未取齐三类产品，未计入未检出。'
    return '经过分批重试，48 个轨道复核对象和 100 个错位对照的三类产品均已取回。没有同步观测的配对未计入未检出。'
page('10　/　复算与局限','如何复算结果并继续寻找可靠事件',
'当前证据支持保留几何候选。要将某次交会认定为掩星，还需在独立预测时刻分离背景星信号，排除移动前景、截窗与共同像素误差。',
section('轨道、时间与影像处理')+
p('A 用 Gaia 观测坐标减去轨道残差后拟合短弧，匹配 J2017.5 位置，加入自行、Gaia 处视差和近似太阳引力偏折，缺失的自行及视差暂以零初筛。B 在预测视场中心前 35 秒至后 11 秒内先筛查。两组各端外扩 2.21 秒。固定的 20 mas 门槛只用于 A，大角半径天体可能漏选。')+
p('复核时把 Gaia 处 TCB 转为 TT，在中心和前后 15 秒请求 Horizons 的 Gaia 本地 ICRF 星历，用相对速度和太阳偏折求冲击参数。JPL 解可能包含 Gaia 的历史观测，尚未剔除交会过境重新定轨。图中时间换算为 UTC，展示的小数位不代表预报精度。')+
p('误差抽样采用圆盘和点源近似。10 号采用 407.12 ± 6.8 km 直径、JPL 误差椭圆与各向同性恒星误差，未计形状和自转。影像为发布的 CCD 窗口，采用全窗背景扣除，没有对每个样本重新拟合双源点扩散函数。')+
section('扩大错位范围，检验结果是否依赖对照位置')+
p(f'向两侧各平移 0.25″–2.50″，步长 0.25″。偏移 0.25″–0.50″ 时仅得 15–29 对，偏移 0.75″–2.50″ 时得到 42–58 对，平均 46.8 对。另在每次非目标过境内均匀移动 3 秒模板 128 次，测光与影像联合误触发率为 {100*ph.single_image_3s.mean():.3f}%。各相位复用相同观测，不增加独立样本量。')+
section('复算入口与数据缺口')+
p(f'{link(gh,"GitHub · Gaia-DR4 / stellar-occultations / dr4")} 提供 36 批查询核验记录、星历、逐 CCD 对照、实际影像样本及噪声矩阵。运行 <b>python validate.py --replay</b> 可离线重放 150 万次注入。')+
p(availability()+'下一步优先把 B 扩展到更多直径已知、与背景星亮度相近的天体，并做包含窗口分配的像素级注入。')+
section('数据来源及方法文档')+
'<ol><li>'+link('https://cdn.gea.esac.esa.int/?prefix=Gaia/gdr4/Solar_system/','ESA Gaia DR4 太阳系表')+'　·　'+link('https://dc.g-vo.org/tableinfo/gaia.dr4lite','GAVO gaia.dr4lite 恒星表')+'</li><li>'+link('https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_auxiliary/ssec_dm_commanded_scan_law.html','Gaia 指令扫描律')+'　·　'+link('https://gaia.aip.de/metadata/gaiadr4/','Gaia DR4 数据字典与逐历元产品')+'</li><li>'+link('https://ssd.jpl.nasa.gov/horizons/manual.html','JPL Horizons 观测者星历')+'　·　'+link('https://ssd-api.jpl.nasa.gov/doc/sbdb.html','JPL SBDB 物理参数')+'</li></ol>'+
note('本研究使用欧洲空间局 Gaia 任务数据，由 Gaia 数据处理与分析联盟（DPAC）处理。感谢 ESA、DPAC、GAVO 及 NASA/JPL Solar System Dynamics 提供数据和计算服务。'))
ht=Path('report.html').resolve()
ht.write_text('<!doctype html><html lang="zh"><title>Gaia DR4 小行星掩星搜索｜百万次实测过境与注入恢复</title><meta charset=utf-8><style>'+css+'</style><body>'+''.join(pages)+'</body></html>')
from weasyprint import HTML
doc=HTML(filename=str(ht)).render()
for pg in doc.pages:
    z=[x for x in pg._page_box.descendants() if x.element_tag in ['main','footer']]
    print('margin',[(x.element_tag, round(x.position_y),round(x.position_y+x.height)) for x in z[:2]])
doc.write_pdf(str(out))
