import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
font=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
f=plt.figure(figsize=(8.27,11.69))
teal='#04786e';navy='#173147';red='#a14721'
def line(y,txt,size=10,c=navy):f.text(.077,y,txt,fontsize=size,fontproperties=font,color=c)
line(.943,'KECK II    /    NIRC2    +    K′    /    9-HOLE MASK                                      2012 & 2014',11,teal)
line(.889,'HAT-P-7c 干涉数据复核',22)
line(.849,'两次观测没有给出可信的共同轨道信号。2012 年的噪声太大，无法验证 2014 年的弱峰。',11,red)
line(.812,'两晚各有 8 帧 20 秒曝光。2012 年的 OBJECT 字段沿用了 KOI0268，但 TARGNAME 均为 KOI0002。')
line(.789,'同夜指向序列和文献成像时间支持这一归属。两晚逐帧闭合相位标准差的中位数分别为 52.0°、2.25°。',9.6)
for j,yr in enumerate([12,14]):
 g=pd.read_csv('map%d.csv'%yr)
 ax=f.add_axes([.135+.445*j,.544,.29,.188]);v=[8,1.2][j]
 im=ax.imshow(100*g.target.values.reshape(41,26),origin='lower',aspect='auto',extent=[49,101,229.5,270.5],cmap='RdBu_r',vmin=-v,vmax=v)
 ax.plot([80,74][j],250,'k+',ms=11);ax.plot([90,84][j],[237,238][j],'ko',mfc='none',ms=9)
 ax.set(xlabel='Separation (mas)',ylabel='PA (deg)',title=['2012 Aug 14','2014 Aug 13'][j])
 f.colorbar(im,cax=f.add_axes([.437+.445*j,.544,.012,.188]))
line(.477,'颜色表示线性拟合通量比（%），两图色标不同。十字为轨道预测中位数附近，圆圈为原弱峰及回推位置。',9)
line(.431,'2014 年信号是否可信？',14,teal)
for i,s in enumerate([
'在 74 mas、250° 处，拟合通量比为 0.30%，参考星留一散布为 0.31 个百分点。原弱峰位置',
'（84 mas、238°）为 0.80%。改变权重后最强峰位于 72 mas、230°，约 1.11%。6 颗参考星中',
'有 2 颗在相同范围产生更强峰。旧峰为事后选点，不能用局部散布直接给出检出显著性。',
'从原轨道样本中选出 2014 年距旧峰小于 5 mas 的 614 组解，回推至 2012 年约 90 mas、237°。',
'该处拟合值为 1.19%，帧间标准误约 2.68 个百分点。前后四帧分别为 2.79% 和 −0.40%。']):line(.399-.024*i,s,9.7)
line(.255,'注入测试与局限',14,teal)
for i,s in enumerate([
'对 2014 年 6 颗参考星逐一留出，在图像上叠加平移的主星，搜索 50–100 mas、230–270°。',
'在预测中心和原弱峰分别注入 0.8% 通量时，最高峰落在注入点 10 mas 内的次数为 2/6 和 3/6。',
'注入 2% 时均为 5/6。该指标只衡量定位表现。样本小，未建立带假阳性控制的完备度曲线。',
'84 个闭合相位投影到 28 维子空间，采用收缩协方差及小通量线性模型。2012 年存在相位缠绕，',
'结果仅作质量诊断。未做完整暗场、平场、带宽和光心建模，未将这些数据用于更新质量或倾角。']):line(.224-i*.024,s,9.7)
line(.078,'档案   Keck Observatory Archive  ·  253 帧（16 帧目标及 237 帧其他视场）   /   基准   Kraus et al. 2016, Table 2',8)
line(.055,'文献的 2014 年 6σ 方位角平均极限为 ΔK′ = 4.81 mag（40–160 mas）。本次分析使用上一版试验轨道后验。',8)
f.savefig('HAT-P-7_NRM.pdf')
