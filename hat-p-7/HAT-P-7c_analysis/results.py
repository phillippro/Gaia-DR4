from predict import *
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
import matplotlib
matplotlib.rcParams['pdf.fonttype']=3
s=pd.read_csv('sky.csv');s['facility']=['Subaru']*4+['Keck']*8
s['mode']=['HiCIAO','HiCIAO','IRCS','HiCIAO','AO','ID uncertain','AO','AO','coronagraph','AO','NRM','AO long']
s['bands']=['H','H',"J K L'",'H',"J H K′","K′","H Ks","H Ks","K′","Ks","K′","Ks"]
for b in mag:
 for k,val in zip([16,50,84],q(mag[b])):s['delta_'+b+'_'+str(k)]=[val if b in band else np.nan for band in s.bands]
s.round(4).to_csv('HAT-P-7c_epochs.csv',index=False)
g=pd.read_csv('grid.csv');x,y,r,pa=sky('2014-08-13')
font=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
navy='#12344a';teal='#007f7b';orange='#bf4b26'
def label(x,y,st,sz=10,c=navy):fig.text(x,y,st,fontproperties=font,fontsize=sz,color=c)
def page(n,title):
 global fig
 fig=plt.figure(figsize=(8.27,11.69))
 label(.07,.946,'HAT-P-7c     /     ARCHIVAL IMAGING                                           2009 – 2014     /     0'+str(n),11,teal)
 label(.07,.89,title,21)
def save():
 pdf.savefig(fig);plt.close(fig)
pdf=PdfPages('HAT-P-7c_imaging.pdf')
page(1,'历史成像能否看到 HAT-P-7c？')
label(.07,.845,'没有可信检出。2014 年 Keck 掩模数据最有约束力，主要检验较亮的大质量解。',12,orange)
label(.07,.81,'沿用 KPF 试验后验的 30,000 个样本。假设伴星为普通主序星，预测 ΔK 中位数为 5.24 等，',10)
label(.07,.787,'比已发表的 6σ 平均极限暗约 0.43 等。亮于分离度对应极限的样本占 33%，不能直接视为排除率。')
ax=fig.add_axes([.11,.515,.35,.207]);ax.scatter(x[::7],y[::7],s=1,c=teal,alpha=.13);ax.plot(0,0,'*',color=orange,ms=12);ax.set(xlim=(30,-150),ylim=(-105,75),xlabel='East (mas)',ylabel='North (mas)',title='2014 Aug 13   /   Keck');ax.set_aspect('equal')
ax=fig.add_axes([.592,.515,.33,.207]);ax.scatter(r[::7],mag['K'][::7],s=1,c=teal,alpha=.14);ax.plot([15,20,30,40,160],[2.9,3.63,4.56,4.81,4.81],color=orange);ax.set(xlim=(0,160),ylim=(8,2),xlabel='Separation (mas)',ylabel='Contrast (mag)',title='K′   /   Kraus et al. 2016')
label(.07,.435,'左图为相对主星的位置，北上东左。右图橙线为方位角平均探测限，上方较亮。',9)
label(.07,.386,'逐历元位置与观测模式',15)
for j,st in enumerate(['UT','模式','波段','东 / 北 (mas)','角距及 68% 区间 (mas)','PA (°)']):label([.07,.214,.345,.445,.60,.852][j],.354,st,9,teal)
for k,z in s.iterrows():
 for j,st in enumerate([z.date,z['mode'],z.bands,f'{z.E_mas_50:.1f} / {z.N_mas_50:.1f}',f'{z.rho_mas_50:.1f}   [{z.rho_mas_16:.1f}, {z.rho_mas_84:.1f}]',f'{z.PA_deg_50:.1f}']):label([.07,.214,.345,.445,.60,.852][j],.329-.021*k,st,8.6,orange if k==10 else navy)
label(.07,.05,'前四行为 Subaru，其余为 Keck。各列为边缘中位数。PA 自北向东，2012-08-14 仅作历元预测。',8.5)
save()
page(2,'近星信号与参考星对照')
label(.07,.842,'Keck / NIRC2   ·   2014-08-13   ·   8 × 20 s   ·   K′ 九孔掩模',13,teal)
ax=fig.add_axes([.115,.581,.32,.205]);im=ax.imshow(g.target.values.reshape(41,26)*100,origin='lower',extent=[49,101,229.5,270.5],aspect='auto',cmap='RdBu_r',vmin=-1.2,vmax=1.2);ax.plot(74,250,'k+',ms=10);ax.plot(84,238,'ko',mfc='none',ms=10);ax.set(xlabel='Separation (mas)',ylabel='PA (deg)',title='Fitted flux ratio (%)')
ax=fig.add_axes([.585,.581,.34,.205]);ax.bar(range(7),g.iloc[:,[2,5,6,7,8,9,10]].max()*100,color=[orange]+[teal]*6);ax.set_xticks(range(7),['HAT','44','137','984','3194','3663','3891'],fontsize=8,rotation=45);ax.set(ylabel='Peak flux ratio (%)',title='Same search window')
for k,st in enumerate([
'十字处（74 mas、250°）拟合通量比为 0.095%，预期约 0.80%。圆圈处（84 mas、238°）为',
'网格最大值 1.04%，按时间分半为 1.17% 和 0.91%。六颗同夜参考星逐一留出，同一探测器',
'搜索区域内有五颗峰值更高。分半共享标定误差，不能把两半的信号当作独立确认。',
'以 Fourier 峰重构基线，计算 84 个相关闭合相位，减去参考星中位数并线性拟合微弱伴星。',
'用 KOI-1613 固定文献角距和亮度差检查方向，恢复 PA 约 184.8°。未拟合完整协方差。',
'普通成像与 Subaru 数据',
'Keck 的 102 帧短曝光经配准、中值叠加及 180° 相减。用平移主星模板测试孔径响应，',
'八组中预期通量均低于同半径残差散布的 0.33 倍。孔径彼此重叠，仅用于灵敏度初筛。',
'Subaru 仅取得文献处理图和探测限。2009 年 H 波段 0.3″ 处的结果不能外推至 0.087″。',
'模型与适用范围',
'采用 2.975 mas 视差及主星近心点角反向投影。按主序星表和系统总星等估算亮度差，',
'ΔJ 5.86、ΔH 5.50、ΔKs 5.24、ΔW1 5.14。用 Ks 近似 K 和 K′，W1 近似 L′。低于表格',
'下限的 0.82% 样本未估计亮度。KPF 色差及 Gaia 光心修正可能改变轨道，未更新质量后验。']):
 label(.07,.496-k*.029,st,12 if k in (5,9) else 9.5,teal if k in (5,9) else navy)
label(.07,.075,'数据   KOA / NIRC2  ·  NASA Exoplanet Archive  ·  Pecaut & Mamajek (2013, 2022 sequence)',8)
label(.07,.052,'文献   Narita et al. (2010, 2012), arXiv:1004.2458, 1209.4422  ·  Kraus et al. (2016), arXiv:1604.05744, Table 2',8)
save();pdf.close()
