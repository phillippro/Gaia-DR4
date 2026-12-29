import matplotlib as mpl, matplotlib.pyplot as plt, numpy as np,pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
font='/usr/share/fonts/opentype/noto/NotoSansCJK-'
mpl.rcParams.update({'pdf.fonttype':3,'mathtext.fontset':'stix','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#93a9b6','xtick.color':'#39576e','ytick.color':'#39576e'})
ink='#112f48';teal='#087970';red='#ba4c2b';mut='#49647a';pale='#eaf5f4'
pdf=PdfPages('appendix.pdf',metadata={'Title':'Gaia 沿扫描零点与周年轨道的几何简并'})
def tx(x,y,s,sz=11,c=ink,b=False,ha='left'):
 f.text(x/600,1-y/850,s,fontproperties=FontProperties(fname=font+('Bold' if b else 'Regular')+'.ttc'),size=sz,color=c,va='center',ha=ha)
def box(x,y,w,h,col):f.add_artist(Rectangle((x/600,1-(y+h)/850),w/600,h/850,color=col,lw=0,zorder=-1))
def page(i,title,sub):
 global f
 f=plt.figure(figsize=(600/72,850/72))
 tx(40,32,'GAIA  /  DR4     •     天体测量讲义',10,teal,True);tx(560,32,'2026.12.29     /     %02d'%i,10,mut,False,'right')
 box(40,49,520,1,teal);tx(40,83,title,21,ink,True);tx(40,116,sub,10,mut)
 box(40,804,520,.7,'#bfd2d8');tx(40,823,'Gaia 天测研究笔记  ·  扫描几何与轨道拟合',9,mut);tx(560,823,f'{i}   /   21',9,mut,False,'right')
def end():pdf.savefig(f);plt.close(f)
def h(y,s):tx(40,y,s,13,teal,True)
def para(y,s):
 for j,line in enumerate(s.split('|')):tx(40,y+j*19,line,10.6)
def eq(y,s,sz=16):f.text(.5,1-y/850,'$'+s+'$',size=sz,color=ink,va='center',ha='center')
def note(y,a,b):
 box(40,y,520,64,pale);tx(52,y+18,a,11,teal,True);tx(52,y+42,b,10)
def table(y,rows,xs,dy=28):
 for i,row in enumerate(rows):
  box(40,y+i*dy,520,dy,ink if not i else ('#eff4f7' if i%2 else '#fafbfc'))
  for x,v in zip(xs,row):tx(x,y+(i+.5)*dy,v,10,'white' if not i else ink,not i)
def ax(x,y,w,hh):return f.add_axes([x/600,1-(y+hh)/850,w/600,hh/850])
from scipy.stats import binomtest
x=pd.read_csv('control_results.csv')
q=x[x.model==0];n=len(q);nf=sum(q.G>16)
c=pd.read_csv('coverage.csv')
s=pd.read_csv('rates.csv').set_index(['subset','model'])
a=s.loc['all'];d=s.loc['faint']
p=pd.read_csv('paired.csv').set_index(['subset','metric','vs'])
def pct(v):return f'{100*v:.2f}%'
def count(v,N=n):return f'{round(v*N)} / {N}'
def ci(v,N=n):
 l,r=binomtest(round(v*N),N).proportion_ci()
 return f'{100*l:.2f}–{100*r:.2f}%'
def delta(m):
 r=p.loc['all',m,2];return f'{100*r.delta:+.2f} 个百分点（95% 区间 {100*r.lo:+.2f} 至 {100*r.hi:+.2f}）'
page(17,'独立控制星能检验什么？','样本外验证   /   同时检查无注入触发、周年轨道恢复与暗端外推')
h(155,'样本与标定完全按源编号隔离')
para(183,f'从 191,831 条近邻星记录出发，要求视差大于 10 mas、视差信噪比大于 40、RUWE 在|0.8 至 1.1 之间、IPD 多峰比例为零。排除 97 个目标、16,606 颗参考星、1,000 颗标定星|及已有交叉表中的轨道候选。保留 {n} 颗控制星的 {q.n.sum():,} 次过境，其中 {nf} 颗 G > 16。')
ax1=ax(74,285,460,206)
ax1.scatter(q.G,q.c,s=16,c=teal,alpha=.56,edgecolors='none')
ax1.scatter(c.G,c.c,s=35,facecolors='none',edgecolor=red,lw=.9)
ax1.axvline(16,ls='--',c=mut,lw=1);ax1.set(xlabel='G  (mag)',ylabel='BP − RP  (mag)')
tx(40,545,'绿色为控制星，橙圈为候选体。竖线标出此前公共零点标定的暗端边界。',10,mut)
h(583,'可比性取决于实际 gate')
para(611,f'同侧暗端分组、星等差 < 0.5 mag、颜色差 < 0.3 mag 时，{sum(c.phot>0)}/97 个目标有邻近控制星。|再要求主 gate 一致为 {sum(c.gate_match>0)}/97，同时要求切换状态一致为 {sum(c.strict>0)}/97。这里允许复用邻星，|统计检验中每颗控制星仅计算一次。主 gate 按累计有效权重定义，次 gate 至少占三次|过境等效权重才计为切换。实测有 {q.switch.sum()} 颗切换星，覆盖的主 gate 为 {', '.join(map(str,sorted(q.gate.unique())))}。')
note(715,'低 RUWE 只能降低污染','星表筛选与天测残差相关。未知伴星、噪声和标定误差都可能触发，不能逐个认定为假行星。')
end()
page(18,'真实控制星的周年触发率','先固定每颗星的模拟零假设阈值，再搜索保留原始时间结构的无注入数据')
h(152,'统一搜索 300–450 天，取最高峰')
para(179,'先在无轨道 M2 下估计过境噪声，校正杠杆值，按相邻间隔不超过一天的观测块随机翻号。|每星 3,000 次定全带 1% 阈值，另 1,000 次检验。真实序列不翻号。最高峰在 345–385 天|且超过全带阈值记为周年触发。模拟周年比例通常小于全带的 1%。')
table(247,[['模型','模拟全带','模拟周年','实测全带','实测周年','实测周年 95% 区间']]+[[f'M{i}',pct(r.null),pct(r.nullAnn),count(r.flag),count(r.annual),ci(r.annual)] for i,r in a.iterrows()],[48,101,182,261,349,427])
r=p.loc['all','annual',2]
h(478,'同一颗星在 M2 和 M3 下是否同时触发？')
para(508,f'M3 有 {int(r.plus)} 颗新增周年触发，另有 {int(r.minus)} 颗 M2 触发在 M3 下消失。配对精确检验 p = {r.sign_p:.3f}。|实测周年率差为 {delta("annual")}。|表内区间用二项精确法，差值区间按控制星重抽 5,000 次。稀少事件使差值区间不稳定。')
h(594,'暗星子样本')
para(624,f'在 {nf} 颗暗星中，M0、M2、M3 分别有 {round(d.annual[0]*nf)}、{round(d.annual[2]*nf)}、{round(d.annual[3]*nf)} 颗周年触发。M3 的 95% 区间为|{ci(d.annual[3],nf)}。重复注入不会增加独立控制星的数量，暗端风险仍有较大不确定性。')
note(715,'这里的实测比例是报警率','置信区间仅反映独立抽样波动，未含共同扫描系统误差、控制星污染或观测包缺失的偏差。')
end()
page(19,'把周年轨道直接加回实测序列','所有模型共享相同的过境、相位、倾角、偏心率和注入振幅')
h(151,'两个振幅方案')
para(179,f'每星生成 1,200 组轨道，周期均匀分布于 345–385 天，偏心率均匀分布于 0–0.6，方向|各向同性。每组注入两次，共 {2400*n:,} 条注入序列。固定振幅方案取半长轴为单次噪声的|0.5、1、1.5、2 倍。类比方案用配对目标的主星质量和视差，随机取 1、3、5、10 木星质量。')
table(246,[['模型','固定振幅','类比方案','暗星固定','暗星类比','无触发子集']]+[[f'M{i}',pct(r.recovery),pct(r.analog),pct(d.recovery[i]),pct(d.analog[i]),pct(s.loc[('quiet',i),'recovery'])] for i,r in a.iterrows()],[48,112,200,293,381,466],26)
para(453,'全带盲搜圆轨道，最高峰过阈且相对周期误差不超过 5% 计为恢复。固定振幅列对四档|等权平均。最后一列剔除任何模型在无注入时已触发的星，仅作敏感性检查。')
h(517,'分层约束保留了多少信号？')
para(548,f'M3 相对 M2 的固定振幅增益为 {delta("recovery")}。|类比方案的差值为 {delta("analog")}。|以 M0 与 M2 的恢复率差为分母，M3 找回 {pct((a.recovery[3]-a.recovery[2])/(a.recovery[0]-a.recovery[2]))}。此前的 91.1% 来自候选星翻号残差，|本次基线、样本和注入振幅均有变化。两者不能当作同一总体的重复测量。')
para(650,f'将同一配对目标下的控制星先平均再对目标等权，M3 固定振幅恢复率为|{pct(s.loc[("balanced",3),"recovery"])}。实际有 {q.target.nunique()} 个目标获得直接配对，覆盖数另见第 17 页。')
note(715,'注入类比的含义','类比振幅检验的是候选体角信号在控制星噪声下的可辨性，不能据此估计控制星的行星发生率。')
end()
page(20,'实测报警率配平后的取舍','补充比较   /   用控制星的无注入峰值重新排序，并在留出目标上验证阈值迁移')
para(154,'用最大对数残差改善除以各自模拟阈值对应的改善，形成可跨星比较的分数。在实测全带|报警率 1% 处对相邻次序统计量线性插值。再将配对到同一目标的控制星整组留出，仅用|其他组定阈值。下表前三列为样本内比较，后三列为留组测试。')
table(221,[['模型','配平周年','恢复率','类比恢复','留组全带','留组周年','留组恢复']]+[[f'M{i}']+[pct(r[k]) for k in ['annROC','roc','rocAnalog','cvFlag','cvAnn','cvRecovery']] for i,r in a.iterrows()],[47,102,178,248,332,412,485],26)
h(437,'配平值不能代替独立检验')
para(467,f'1% 只对应 {n*.01:.2f} 颗控制星。插值得到的是期望触发数，阈值由极少数源决定。留组检验中|M3 和 M2 全带报警率分别为 {pct(a.cvFlag[3])} 和 {pct(a.cvFlag[2])}，并不保证恰为 1%。对其他天区和更暗星|需要独立验证。M5 保留 M3 的协方差而将均值归零，可检查均值标定的实际收益。')
h(553,'实际筛选建议')
para(584,'同时记录 M2、M3、M4 的峰值、周期、gate 切换及分年稳定性。M3 独有的周年峰应优先|做标定敏感性检验，并与外部 RV 或 Hipparcos 约束交叉验证。单凭恢复率无法保证纯度。|真实无注入触发的逐源记录见 triggers.csv，完整统计和差值分别见 rates.csv、paired.csv。')
para(669,'数据来源为 Gaia DR4 epoch_astrometry 及项目 OpenOrbit_DR4_NSS 近邻控制表。|代码目录为 tau-ceti/annual-candidates/hierarchical/controls。')
note(715,'结论边界','相对于自由 gate 模型，分层约束提高了周年灵敏度。现有独立控制星不足以排除额外假阳性。')
end()
page(21,'哪些周年峰依赖零点先验？','逐年剔除   /   逐一检查 M3 触发、M2 未触发的五颗控制星')
para(155,'每颗星从其首次过境起按 365.25 天分块。每次删去一块，重新估计噪声、构造分层协方差|并按剩余采样重算模拟阈值。末块可能不足一年。各次检验共享观测，次数不可视为独立概率。')
z=pd.read_csv('stability.csv')
rows=[]
for sid,v in z[z.new_vs_M2].groupby('source_id'):
 r=x[(x.source_id==sid)&(x.model==3)].iloc[0];u=v[v.omit>=0]
 rows.append([str(sid),f'{r.G:.2f}',f'{r.period:g}',f'{r.strength:.3f}',f'{u.annual.sum()} / {len(u)}'])
table(211,[['Gaia DR4 source_id','G','周期 / 天','相对阈值','删块后仍触发']]+rows,[48,235,302,389,472],29)
para(414,'相对阈值为最大对数残差改善与临界改善之比，超过 1 即触发。五颗源均未在每次剔除后|维持周年显著性。删块同时降低信噪比，单凭这一结果不能判为仪器伪信号。')
h(483,'暗星的总数相同，触发对象发生了变化')
para(516,'M3 的暗星触发为 445483701689186816，G = 17.43，周期 365.25 天。M2 的暗星触发为|2615549531811036416，G = 16.20，周期 372 天。两者均应保留在标定复查名单中。')
h(584,'如何解释这次检验')
para(616,'M3 保留了绝大部分灵敏度，但按模拟阈值筛选时，控制星的实测周年触发率仍高于模拟值。|控制星的低 RUWE 筛选、未剔除的真实天体信号和跨年相关误差都能改变结果。建议将|零点先验敏感性与分年检验作为质量标记，并用更大规模、独立天区的单星样本校准阈值。')
note(715,'复核记录','stability.csv 中 omit = −1 为全数据，其余行为各次删块结果，包含删去的过境数与新阈值。')
end()
pdf.close()
import fitz
doc=fitz.open('../prev/Gaia_AL_Annual_CN.pdf')
toc=doc.get_toc()
for i,P in enumerate(doc):
 P.draw_rect(fitz.Rect(509,811,576,839),fill=(1,1,1),color=None)
 P.insert_text((530,826),f'{i+1}  /  21',fontsize=9,color=(.29,.39,.48))
doc.insert_pdf(fitz.open('appendix.pdf'))
doc.set_toc(toc+[[1,title,k+17] for k,title in enumerate(['独立控制星','周年触发率','实测序列注入','报警率配平','逐年剔除'])])
doc.save('Gaia_AL_Annual_CN.pdf',garbage=4,deflate=True)
