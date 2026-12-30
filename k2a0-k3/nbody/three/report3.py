import fitz,numpy as np,pandas as pd,os
from pathlib import Path
from pull import ids
D=fitz.open();navy=(.06,.16,.26);teal=(.01,.42,.42);red=(.73,.26,.13);mut=(.25,.36,.45);pale=(.93,.96,.97)
cn=fitz.Font(fontfile='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
def t(x,y,s,size=10,col=navy,right=557):
 s=str(s);width=cn.text_length(s,fontsize=size)
 if width>right-x:size*=(right-x)/width
 if size<7:print('small',size,s[:28])
 obj=fitz.TextWriter(p.rect);obj.append((x,y),s,font=cn,fontsize=size);obj.write_text(p,color=col)
def page(n,title,sub):
 global p
 p=D.new_page(width=595,height=842)
 t(40,39,'GAIA  DR4    /    MULTIPLE SYSTEMS                                      2026.12.30      |      K2A0',10,teal)
 p.draw_line((40,52),(554,52),color=teal,width=1.4)
 t(40,92,title,21);t(40,119,sub,10,mut)
 t(40,808,'冯发波课题组     /     Gaia DR4 多星系统研究             三个四体候选的联合检验',8,mut)
 t(501,808,f'{n:02d}   /   05',9,teal)
def para(y,title,lines):
 t(40,y,title,13,teal)
 for j,l in enumerate(lines):t(40,y+24+18*j,l,10.3)
def tab(y,w,rows,h=25):
 for j,row in enumerate(rows):
  p.draw_rect((40,y,555,y+h),fill=navy if not j else pale if j%2 else (.98,.99,.99),color=None)
  x=40
  for txt,b in zip(row,w):
   t(x+6,y+h*.65,txt,9.3,(1,1,1) if not j else navy,x+b-4);x+=b
  y+=h
E=pd.read_csv('evidence.csv');A=pd.read_csv('posterior.csv');R=pd.read_csv('residual.csv');I=ids.split(',')
def val(i,k,s):return A[(A.source_id==int(I[i]))&(A.model==k)&(A.parameter==s)].iloc[0]
S=pd.read_csv('stability.csv',header=None).sort_values(4).drop_duplicates([0,1,2],keep='last')
def count(i,k):return str(len(S[(S[0]==i)&(S[1]==k)&(S[5]==0)]))+'/3'
nm=['三体','2+2','3+1'];K=[3,22,31]
page(1,'三颗 K2A0 候选均未确认第四颗星','联合分析覆盖 239 次天测、59 次速度与对应光谱，以及 255 次 Gaia 测光过境。')
t(40,158,'现有数据允许部分长寿命四体构型，但没有一种能稳定地解释原先的短周期峰。',12,red)
tab(182,[154,80,73,74,70,64],[['目标与 Gaia source_id','候选周期 / 天','2+2 ΔlnZ','3+1 ΔlnZ','2+2 存活','3+1 存活']]+[[f'{i+1}    '+s,f'{[20.639,10.211,27.458][i]:.3f}',*[f'{E.delta[3*i+j]:+.2f}' for j in [1,2]],count(i,22),count(i,31)] for i,s in enumerate(I)],29)
t(40,320,'相对三体模型，各取三次 lnZ 中位后相减。存活列取较细步长的代表解，目标 1、2 各有一例步长敏感。',9,mut)
para(363,'01    1183288920550744576   |   20.64 天',['3+1 中有代表解在两档步长下均达到十万年。其短周期光心运动的后验中位数约 80 微角秒，','小于初筛的 692 微角秒。三体模型仍有约 0.26 mas 额外散布，值得优先复查天测残差来源。'])
para(460,'02    6127163858734511488   |   10.21 天',['2+2 在三次证据计算中有两次优于三体，一次落后。短周期子双星对总光心贡献极小。','有一组初始条件在粗步长下于约 9.92 万年触发停止，细步长下通过。无法据此判定四体成立。'])
para(557,'03    5655205639330731520   |   27.46 天',['3+1 的证据跨次波动最大，三个高似然代表解均提前停止。两组 2+2 解可达到十万年，','但解释不了原天测峰。附近另有亮源，光谱混合及测光污染值得复查。'])
para(666,'阅读范围',['本次使用牛顿多体积分和局部先验。采样分散度不足以支持精确的全局贝叶斯因子。','第 2–5 页给出诊断与数据来源。其后附上原 23 页报告，研究对象为 1310908754150989824，','其中的结论与参数仅适用于原目标。'])
page(2,'从过境观测到联合似然','按第 1 页的顺序简称目标 1、2、3。每颗星使用独立的参考场与速度零点。')
tab(147,[63,59,65,69,70,90,99],[['目标','AL','RV / 谱','测光','参考星','同 gate','改正 RMS / μas'],[1,79,14,83,36,36,'26.6'],[2,96,32,101,36,35,'2.35'],[3,64,13,71,21,7,'9.36']],26)
para(285,'邻近恒星如何约束扫描角误差',['以 DR3 位置为中心查找 0.65 度内 RUWE 低于 1.15、G 星等相差不超过 1.1 的邻星，按颜色、','亮度与位置排序。每颗参考星去掉五参数天测项，在 DR4 过境数据上共同拟合扫描角的 2–7 阶','正弦与余弦项，采用 0.05 mas 高斯先验。主要 gate 不同者权重为 1/4。将改正均值从目标','扣除，协方差投影到其观测历元。目标 3 的 gate 匹配较弱，场平均模型无法排除目标自身的混像。'])
para(414,'视向速度和谱形共用同一批光子',['每个有效 RV 都匹配一条 961 像素的 Gaia RVS 过境光谱。根据平均谱构造展宽模板，投影去除','连续谱、斜率、线深和一阶速度位移，再按各分量的相对速度和 RP 权重预测线宽变化。','将压缩谱形似然与积分步长修正一并用于后验重加权。模板来自同一批数据，仍有相关误差。','此法不提供独立的第二套速度。未做逐像素多恒星大气模型拟合。'])
para(541,'测光、外部历元和主星先验',['使用逐历元 G、BP、RP 的中位数、2MASS J 与 Ks、DR4 XP 温度和消光估计。目标 3 的 Ks','品质标记为 E，约 5 角秒外有 J = 8.71 的近邻。测光仅约束平均能量分布，未拟合食变时序。','Hipparcos 新归算表 12 角秒内无匹配。6 角秒内未从 APOGEE DR17、LAMOST DR5、RAVE DR6','和 GALAH+ DR3 速度表取得额外观测。未加入虚拟 Hipparcos 点或重复使用 Gaia 汇总 RV。'])
para(672,'数据出处',['ESA Gaia / DPAC，Gaia@AIP DR4，RVS 过境谱 DOI 10.17876/gaia/dr.4/120。','CDS VizieR 交叉表与 2MASS。经验恒星序列采用 E. Mamajek 的 EEM_dwarf_UBVIJHK_colors_Teff。','参考星、过境提取、光谱、代码与抽样结果见 K2A0_Three.zip。'])
page(3,'证据差异能否跨采样重复？','以下 lnZ 省略同一目标各模型共有的常数。不同恒星之间不能直接比较绝对值。')
tab(144,[65,67,74,114,95,100],[['目标','模型','lnZ 中位','三次最小至最大','校正均值置零','去掉谱形项']]+[[1+j//3,nm[j%3],f'{r.logZ:.2f}',f'{r["min"]:.2f} – {r["max"]:.2f}',f'{r.zero_mean:.2f}',f'{r.no_shape:.2f}'] for j,r in E.iterrows()],23)
t(40,398,'三次独立运行的 ΔlnZ    /    每次扣除同种子三体模型的 lnZ',11,teal)
F=pd.read_csv('runs.csv')
def xx(x):return 150+(x+20)*9.5
for j in [-20,-15,-10,-5,0,5,10,15,20]:
 p.draw_line((xx(j),418),(xx(j),562),color=mut if j==0 else (.83,.87,.9),width=.8)
 t(xx(j)-6,580,str(j),8,mut)
for i,s in enumerate(I):
 f=F[F.source_id==int(s)]
 for a,k in enumerate([22,31]):
  y=430+24*(2*i+a);t(43,y+3,f'目标 {i+1}     '+nm[a+1],9)
  dx=f[f.model==k].logZ.values-f[f.model==3].logZ.values
  c=teal if a==0 else red
  p.draw_line((xx(min(dx)),y),(xx(max(dx)),y),color=c)
  for j,x in enumerate(dx):p.draw_circle((xx(x),y+(j-1)*2),2.6,color=c,fill=c)
para(617,'采样与收敛限制',['每组 160 粒子、三个随机种子。温度按有效样本量自适应，每步系统重采样及六次 Metropolis 更新。','采用各自的局部先验，未对盲搜、多节点分支或 1,102 颗样本选择作全局校正。二次重加权的有效','权重数最低为 81.7，不能当成独立样本数。三次 lnZ 的跨度最高达 24.35，模型排序尚未收敛。','图示同种子差值，首页展示中位数之差，两者统计量不同。星场均值置零时保留标定协方差。'])
page(4,'短周期信号与物理光心运动','振幅均为微角秒。初筛采用自由圆轨道，物理模型要求质量、亮度及速度同时相容。')
tab(142,[48,61,86,94,100,126],[['目标','初筛','三体后残差','2+2 后残差','2+2 短轨道','3+1 短轨道']]+[[i+1,[692,115,152][i],*[f'{1000*R.residual_mas[3*i+j]:.1f}' for j in [0,1]],*[f'{1000*val(i,k,"short_alpha_mas").q50:.2f}' for k in [22,31]]] for i in range(3)],26)
para(274,'短周期子系统能带动多少总光心运动？',['对分量 i、j，将相对半长轴乘以视差及 |Fᵢ mⱼ − Fⱼ mᵢ| / (mᵢ + mⱼ)，其中 F 为全系统 G 波段','光分数。2+2 中让 CD 承担短周期，若它们在总光中很暗，即使其轨道稳定，对天测的贡献也很小。','用 AB 承担短周期的交换试验，各做一次 112 粒子探索，lnZ 分别为 −42.92、−5.02、32.52。','该试验沿用局部初始方向和调整后的质量先验，不能排除其他光度分支或致密伴星。'])
para(401,'三体基准解的质量后验    /    太阳质量',['列出 16%、50%、84% 分位，三个种子等权汇总。质量依赖经验质量–光度关系和自转、混谱假设。'])
def mass(i,h):
 r=val(i,3,'mass'+h);return f'{r.q50:.3f}  [{r.q16:.3f}, {r.q84:.3f}]'
tab(452,[47,156,156,156],[['目标','A','B','C']]+[[i+1,*[mass(i,h) for h in 'ABC']] for i in range(3)],24)
para(578,'模型约定和局部先验',['三体为 (AB)C，2+2 为 (AB)(CD)，3+1 为 ((AB)D)C。三体与 2+2 中 AB 承担中周期。3+1 中','AB 承担短周期。直接抽样各体质量、光度偏移、轨道根数、视差、消光、混合比例和两项额外噪声。','主星质量对数宽度 0.22，中心分别为 0.51、0.76、1.26 太阳质量。外、中周期对数宽度 0.055、','0.006，短周期为 0.4 P / 1730，短轨道偏心率均匀取 0–0.65。参考时刻为 J2017.5。','残差栏按每个种子重抽 40 组，在原候选周期投影四个天空系数，同时释放五参数。未再优化轨道，','与原初筛的条件不同。残差振幅不代表独立检出。后验详情及光度权重见 posterior.csv。'])
page(5,'十万年动力学检验','牛顿点质量，层级坐标漂移与引力扰动交替积分。未包含潮汐、广义相对论或恒星演化。')
def duration(d):
 if int(d[5])==0:return '通过'
 return f'{d[6]:,.1f}'
tab(145,[57,64,104,104,104,82],[['目标','模型','种子 11 / 年','种子 22 / 年','种子 33 / 年','通过数']]+[[i+1,nm[j],*[duration(r) for _,r in S[(S[0]==i)&(S[1]==k)].sort_values(2).iterrows()],count(i,k)] for i in range(3) for j,k in enumerate(K)],22)
para(397,'哪些解对积分步长敏感？',['每个种子选谱形重加权前似然最高的一个样本，起始每个最短周期 32 步，有复算时表中取 64 步。','2+2 的目标 1 种子 22 从通过变为 36,559 年停止，目标 2 种子 11 从 99,183 年预警变为通过。','两档均通过的 2+2 分别为 0、0、2 例。混沌轨道的停止时间不应视为准确寿命。'])
d=pd.read_csv('refined31.csv',header=None)
txt='，'.join('目标 %d %s'%(i+1,'通过' if int(r[3])==0 else '于 %.1f 年停止'%r[4]) for i,r in d.iterrows())
para(513,'另抽 36 个 3+1 后验样本',['每星按重加权后验有放回抽取 12 个样本，每个最短周期 48 步。达到十万年的分别为 1、1、0 个。','对存活样本使用 96 步复核，'+txt+'。小样本不宜估计精确存活率。','证据未乘以存活比例。光心残差和数值存活分别检验，不将长期存活视为信号真实的证明。'])
para(630,'数值复核与停止条件',['当距离小于 0.005 au、超过 20 au，或层级半长轴偏离初值超过 50% 时停止。该标志表示近遇或','层级变化，不能直接判为抛射。两档停止时间和能量误差见 stability.csv 与 refined31.csv。','观测跨度内对 27 组代表解另用 REBOUND IAS15 交叉验证。相对约每周期 46 步计算，沿扫描方向','和主星 RV 差值标准差的最大值约为 0.50 微角秒及 0.095 km/s。此核对不延伸至十万年。'])

D.insert_pdf(fitz.open('Gaia_K3_CN.pdf'))
Path('new').mkdir(exist_ok=True)
D.save('new/Gaia_K3_CN.pdf',garbage=4,deflate=True)
print(len(D))
