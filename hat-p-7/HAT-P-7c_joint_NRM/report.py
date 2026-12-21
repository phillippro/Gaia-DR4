import pandas as pd,numpy as np,matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from scipy.ndimage import gaussian_filter1d
font=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
teal='#08796e';navy='#14324b';red='#a5401a';grey='#778898'
def line(y,txt,size=10,c=navy,x=.073):f.text(x,y,txt,fontsize=size,fontproperties=font,color=c)
def page(n,title):
 global f
 f=plt.figure(figsize=(8.27,11.69))
 line(.945,'HAT-P-7c    /    RV  +  TTV  +  GAIA DR4  +  KECK NRM                                  2026-12-19    /    0'+str(n),10,teal)
 line(.89,title,20)
def paragraph(y,txt):
 for j,s in enumerate(txt.split('|')):line(y-.024*j,s,9.8)
pdf=PdfPages('HAT-P-7c_joint_NRM.pdf')
page(1,'2014 年的干涉数据偏好伴星模型，仍不足以确认')
line(.842,'主模型给出 BF = 20.65。若只比较轨道方向与随机方向，证据比降到约 2.8。',12,red)
paragraph(.806,'基准数据包括 130 个历史 RV 点、677 个凌星时刻和 80 次 Gaia 过境的 700 个沿扫描测量。|干涉部分使用 2014 年 8 月 13 日的 8 帧 Keck/NIRC2 九孔掩模数据。2012 年相位噪声过大，未纳入。')
a=pd.read_csv('weighted.csv.gz');a=a[a['sample']!='KPF'];w=a.wt*np.exp(a.log_gaia_lr);w/=w.sum()
for j,(col,lo,hi,label) in enumerate([('mass',0,800,'Companion mass (Jupiter masses)'),('inc',20,160,'Inclination (deg)')]):
 ax=f.add_axes([.10+j*.46,.525,.355,.195])
 for weight,color,l in [(w,grey,'Without NRM'),(a.weight,teal,'With NRM')]:
  h,b=np.histogram(a[col],np.linspace(lo,hi,71),weights=weight);x=(b[1:]+b[:-1])/2;h=gaussian_filter1d(h,1)
  ax.plot(x,h,color=color,label=l);ax.fill_between(x,0,h,color=color,alpha=.10)
 ax.set(xlabel=label,yticks=[],xlim=(lo,hi),ylim=(0,None));ax.spines[['top','right','left']].set_visible(False)
 if not j:ax.legend(frameon=False,fontsize=8)
line(.445,'真实质量收窄，顺行与逆行分支仍并存',14,teal)
for j,row in enumerate([['模型','质量（木星质量）','倾角（度）','P(i > 90°)'],['暗伴星，未加 NRM','286  [161, 478]','93  [55, 128]','52.5%'],['修正光心，未加 NRM','291  [162, 498]','93  [55, 128]','52.4%'],['修正光心并加入 NRM','324  [281, 364]','63  [45, 100]','23.1%'],['再加入 3 个试验性 KPF 点','327  [279, 367]','63  [47, 99]','21.9%']]):
 for x,s in zip([.074,.412,.666,.848],row):line(.404-j*.03,s,9.4,teal if j in (0,3) else navy,x)
line(.244,'方括号给出 16%–84% 分位数。主模型 95% 区间为 201–399 木星质量、38°–133°。',9.5)
paragraph(.201,'联合解的周期中位数为 115 年 [76, 199]，偏心率 0.63 [0.44, 0.82]。2014 年角距约 75.4 mas，|位置角 231.5°，K′ 通量比 0.92%。原弱峰（84 mas、238°）周围 5 mas 内的后验占比仅 2.55%。|光心修正后，主星天测轨道振幅的中位缩减约 0.48%。质量区间收窄主要来自干涉与光度约束。')
line(.069,'所有结果均以已有外伴星为条件。系统误差与光度模型尚待独立验证。',9.5,red)
pdf.savefig(f);plt.close(f)
page(2,'证据如何计算，哪些因素会改变结论')
paragraph(.842,'两个假设均保留外伴星的 RV、光时效应和 Gaia 光心信号。H0 只含标定后的闭合相位噪声，|H1 再加入轨道与主序星光度预测的双星干涉信号。对光心修正后的轨道样本积分，在 28 维正交|闭合相位坐标中，条件 ln Z0 = 53.54，ln Z1 = 56.57。归一化密度以弧度计，差值为 3.03。')
r=pd.read_csv('rotation.csv').groupby('angle').bf.mean();x=(r.index.to_numpy()+180)%360-180;ix=np.argsort(x)
ax=f.add_axes([.124,.525,.78,.185]);ax.semilogy(x[ix],r.values[ix],color=teal);ax.scatter(0,r.loc[0],color=red,zorder=3);ax.axhline(1,ls=':',c=grey);ax.axhline(r.mean(),ls='--',c=grey);ax.set(xlabel='Rotation of orbital predictions (deg)',ylabel='Bayes factor',xlim=(-180,180));ax.spines[['top','right']].set_visible(False)
line(.455,'旋转对照保持角距和亮度不变。虚线为 36 个方向的平均 BF（7.33），红点为未旋转的抽样估计。',9)
paragraph(.412,'方向整体旋转 −20° 时 BF 约 90，高于原方向。旋转对照表明相位结构有多种解释，不能由此|认定轨道需要旋转。6 颗参考星逐一作为假目标时 BF 为 0.14–0.93，样本不足以估计低假警率。')
line(.338,'稳健性与复核要点',14,teal)
paragraph(.301,'•  主模型采用自由度 6 的多元 Student-t 噪声，协方差收缩比例 0.65。改用高斯噪声 BF 为 5.91，|   误差放大 50% 时为 5.84。改变收缩比例可得 6.37–134.49。逐一移除参考星得到 9.16–23.06。|•  采用主序星表估计 G 和 Ks 光度，Ks 近似 K′。假定星等散布 0.4 和 0.3，相关系数 0.8。若将|   K′ 通量比独立设为对数均匀分布（0.03%–6%），BF 为 5.94。采用系统总星等，忽略消光。|•  以旧轨道后验作重要性抽样，重算逐历元 Gaia 似然。3 次基准采样的 BF 为 18.7–21.7，|   合并后有效样本约 1,802。HIRES 部分点从图中提取。未对 Gaia 同次过境误差作完整相关建模。')
line(.092,'资料   ESA/Gaia/DPAC   ·   Keck Observatory Archive   ·   Pecaut & Mamajek (2013)   ·   Kraus et al. (2016)',8)
line(.065,'方法与输入详见分析压缩包。干涉似然未重复使用文献探测限，未对原弱峰限定搜索位置。',8.5)
pdf.savefig(f);pdf.close()
