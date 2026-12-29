import numpy as np,pandas as pd,matplotlib as mpl,matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
import fitz
font=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
mpl.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b2c1','xtick.color':'#456076','ytick.color':'#456076','pdf.fonttype':3})
navy='#102d46';teal='#007b78';red='#b64b2e';gray='#486175';blue='#376eb5'
pdf=PdfPages('follow_pages.pdf')
def txt(x,y,s,fs=10,c=navy):
 f.text(x,y,s,fontproperties=font,fontsize=fs,color=c,va='top',linespacing=1.55)
def page(i,title,sub):
 global f
 f=plt.figure(figsize=(8.27,11.69));txt(.075,.958,'GAIA  DR4     /     NSS     +     APOGEE     •     2026.12.29',9,teal)
 txt(.075,.919,title,20);txt(.075,.864,sub,10,gray)
 txt(.075,.048,'FOLLOW-UP /   1310908754150989824                                  光谱、光度与长期轨道演化',8,gray)
 txt(.865,.048,f'{i:02d}   /   04',8,teal)
def end():
 pdf.savefig(f);plt.close(f)
def table(y,rows,cols,h=.039,fs=9):
 for i,row in enumerate(rows):
  f.add_artist(mpl.patches.Rectangle((.075,y-h*(i+1)),.85,h,transform=f.transFigure,color=navy if i==0 else ('#eaf3f5' if i%2 else '#f6f8fa'),lw=0))
  for x,z in zip(cols,row):txt(x,y-i*h-.008,z,fs,'white' if not i else navy)
def ax(x,y,w,h):return f.add_axes([x,y,w,h])
def label(A,x,y):
 A.set_xlabel(x,fontproperties=font,size=8);A.set_ylabel(y,fontproperties=font,size=8)
 A.grid(alpha=.16)
from sed import obs,bands
t=pd.read_csv('tod.csv').query('p==0 and t==7')
pred=pd.read_csv('pred.csv')
mov=pd.read_csv('moving.csv').query('lsf==0 and t==7')
z=pd.read_csv('draws.csv')
st=pd.read_csv('stability_100k.csv')
page(1,'13% 的光度贡献得到验证了吗？','Gaia 1310908754150989824    /    2MASS J16375183+2831560    /    2+2 构型的独立检验')
txt(.075,.811,'结论尚不支持把 41 天信号归于一对已确认的 CD 双星。',14,red)
txt(.075,.759,'四次近红外光谱均未给出稳定跟随 C 的第二套谱线。未分辨测光允许 CD 贡献 13% 的 G 光，\n但不能确定亮度属于哪一对。长期积分保留了一批可行轨道，质量和光度的一致性仍有问题。')
table(.685,[['检验','本次结果','能说明什么'],['逐访光谱','4 份 apVisit，6 组模板','部分弱峰更接近 24 天的 B'],['独立宽带 SED','CD 占 G 光 6.7%（3.0–12.3%）','假设 C 第二亮，依赖先验'],['轨道质量与测光','预报比实测亮约 2.1 等','需重审 A 的质量先验'],['长期积分','31 / 42 在两种步长下通过','动力学可行不等于光谱证认']],[.09,.31,.622],.042,8.8)
txt(.075,.437,'最直接的矛盾来自系统总光度',12,teal)
txt(.075,.391,'用视差 28.70274 mas 与 G = 10.782 得到未扣消光的绝对星等 8.07。将百年筛选后 42 组\n质量代入经验矮星序列，预测绝对 G 星等为 5.94（5.67–6.38），CD 占比仅 2.6%（1.2–4.0%）。\n这项交叉检查采用普通主序星假设。低于 0.079 太阳质量的分量按 G 暗星处理，3 组 A 超出\n网格上界，按 0.88 太阳质量封顶。系统金属丰度与经验序列不完全相同。',9.6)
txt(.075,.259,'如何修改下一轮轨道分析',12,teal)
txt(.075,.215,'旧版给 A 的质量先验是 0.804 ± 0.050 太阳质量。独立四星测光拟合得到约 0.60 太阳质量，\n应放宽质量先验，联合拟合光心、混合谱线与绝对测光，并让 B、C 交换亮度排序。旧版轨道链\n有参数未充分混合。本次没有用新测光重新采样轨道，也未据此计算构型的贝叶斯因子。',9.6)
txt(.075,.101,'本次更新见前四页。附录保留此前的 N 体拟合和全样本搜索，以便核对先验与筛选过程。',8.7,gray)
end()
page(2,'弱谱线更接近哪一颗伴星？','APOGEE DR17    /    048+41_MGA    /    板号 11823    /    光纤 172    /    速度单位 km/s')
txt(.075,.814,'逐访二维相关搜索（TODCOR）',12,teal)
txt(.075,.77,'采用 SDSS 已提取、定标的逐访一维谱，未经跨夜合并。核对 FITS 标识后按目录 VREL 转入\n主谱参考系，掩蔽坏像素、强天光与大气吸收，对三块探测器归一化，四夜共用 4,855 个采样点。',9.5)
table(.702,[['MJD','信噪比','预报 B−A','预报 C−A','双模板峰差','次谱权重'],['58607','253','−13.68','−1.43','−14.50','2.1%'],['58612','219','+6.23','+7.73','未定位','0'],['58617','220','+11.78','+3.73','+12.75','1.2%'],['58631','163','−14.27','−7.98','−15.00','2.3%']],[.09,.195,.332,.48,.621,.776],.036,9)
A=ax(.15,.315,.715,.155)
for j,(b,c) in enumerate([('BA',blue),('CA',teal)]):
 q=pred.groupby('mjd')[b].quantile([.16,.5,.84]).unstack().values.T
 A.errorbar(np.arange(4)+.09*(j*2-1),q[1],yerr=[q[1]-q[0],q[2]-q[1]],fmt='o',color=c,capsize=3,label=b[0]+' − A')
A.scatter(range(4),t.delta.where(t.f>0),marker='x',s=55,c=red,label='TODCOR')
A.set_xticks(range(4),t.mjd);A.legend(ncol=3,frameon=False,loc='upper left',bbox_to_anchor=(0,1.26));label(A,'MJD','相对速度 (km/s)')
txt(.075,.245,'预报给出 42 组的中位数与 16–84 分位。主模板 2M18451027+0620158，次模板\n2M06421118+0334527。主、次速度相对 VREL 分别搜索 ±6、±45 km/s，步长 0.25、0.5。\n每个格点优化 0–50% 的非负次谱占比。三夜相关系数增益仅 0.00004–0.00015。',9.3)
txt(.075,.143,'换用较热主模板后，峰差缩至约 1–4 km/s，权重升至 22–31%。模板失配可以制造近零速峰。\n表中权重刻画归一化谱线混合，无法直接解释为 G 波段光度。单独凭这些峰也不能确认 B。',9.3,red)
end()
page(3,'从可见光到近红外的光度约束','独立宽带拟合    /    Gaia BP、G、RP + 2MASS J、H、Ks + AllWISE W1、W2')
txt(.075,.813,'将各分量通量相加，固定视差，未输入 13% 或轨道质量先验。假设亮度依次为 A、C、B、D。\n主序网格采用 E. Mamajek 矮星序列（2022.04.16），在质量轴插值。每个模型使用 262,144 个\nSobol 点，按似然加权，四星基准有效样本约 2,725。下图显示未加系统偏移的模型分布。',9.4)
A=ax(.14,.538,.32,.148);B=ax(.578,.538,.32,.148)
v=z[bands].values-obs
q=np.percentile(v,[16,50,84],axis=0)
A.errorbar(range(8),q[1],yerr=[q[1]-q[0],q[2]-q[1]],capsize=2,fmt='o',color=teal)
A.axhline(0,color=red,ls='--');A.set_xticks(range(8),bands,fontsize=7);label(A,'波段','模型 − 观测 (mag)')
B.hist(z.CDG*100,bins=np.linspace(0,55,56),density=True,color=teal,alpha=.8);B.axvspan(10.4,15.3,color=red,alpha=.2);B.axvline(13.05,color=red,ls='--');label(B,'CD 占总 G 光 (%)','概率密度')
table(.464,[['四星假设','CD 占 G 光','16–84 分位','说明'],['均匀质量','6.7%','3.0–12.3%','95% 区间 1.1–27.3%'],['对数均匀质量','4.7%','1.7–9.8%','偏向低质量伴星'],['模型误差 × 1.7','12.0%','5.6–27.9%','允许更大颜色与亮度误差'],['B 和 C 交换','2.0%','0.7–4.8%','相同的总测光']],[.092,.331,.503,.672],.034,8.5)
txt(.075,.268,'BP / G / RP 为 11.714 / 10.782 / 9.795，J / H / Ks 为 8.550 / 7.894 / 7.742，W1 / W2 为\n7.610 / 7.569。使用 Gaia 积分星等，未拟合 XP 低分辨率谱。W1 部分饱和，W2 颜色跨缺口插值，\n模型误差分别取 0.08、0.115 等。W3、W4 未进入拟合。2MASS 为 AAA，AllWISE 匹配偏差 0.48″。',9.2)
txt(.075,.165,'质量范围 0.079–0.88 太阳质量，A_V 在 0–0.10 等均匀取值。边缘化 0.15 等的共同亮度误差与\n0.10 等的颜色误差。单至四星最小 χ² 依次为 2.72、1.96、2.25、2.89，测光本身不要求四星。\n未显式拟合年龄、金属丰度或亚恒星冷却。13% 在允许范围内，证据强度受上述假设限制。',9.2,gray)
end()
page(4,'在真实光谱中注入伴星，再检验长期稳定性','光谱恢复率以 42 条轨道为分母，动力学检验从同一批百年存活样本出发。')
txt(.075,.815,'如果 CD 贡献 10.4–15.3% 的 G 光，基准 SED 样本预报 C 单独占总 H 光约 17.7%（16.2–19.8%）。\n将不同的红矮星模板 2M07581269+4118134 按预报速度注入实谱，再用第 2 页模板盲搜。\n恢复定义为速度差误差小于 3 km/s 且次谱权重大于 5%。各轨道共享同一批观测噪声。',9.4)
table(.715,[['注入占比','58607','58612','58617','58631','至少两夜恢复'],['10%','0','39','4','4','7 / 42'],['16%','0','42','17','20','26 / 42'],['20%','1','42','26','33','36 / 42']],[.09,.24,.362,.48,.594,.725],.035)
txt(.075,.552,'58612 的实际次谱权重为零，但注入 16% 后全部恢复。另将四夜减去公共光谱，投影掉线深与\n一阶速度变化后，同时拟合 B 和 C 的移动模板。42 组的 C 系数中位数 2.4%，加入线宽项后 3.5%。\n按中位速度轨迹置换四夜，24 种次序中 11 种给出不小于观测的 C 系数，B 为 2 种。该检验依赖\n原轨道与单星模板，未模拟任意转动展宽和仪器线型，不能视为严格的光度上限。',9.3)
txt(.075,.419,'十万年四体积分',12,teal)
A=ax(.133,.219,.36,.144)
for key,col in [('years_1',blue),('years',teal)]:
 a=np.sort(st[key][st[key]<1e5]);A.step(np.r_[100,a,1e5],np.r_[42,42-np.arange(1,len(a)+1),42-len(a)],where='post',color=col,label='1 d' if key=='years_1' else '0.5 d')
A.set_xscale('log');A.legend(frameon=False);label(A,'积分时间（年）','未触发阈值的组数')
txt(.538,.37,'两步长都通过 31 组，都近遇 9 组。\n另 2 组存在步长依赖。对半天步长通过且\n相对能量误差超过 0.001 的 5 组，再用\n0.25 天复核。4 组通过，3_16199 在\n约 8.27 万年近遇。31 组一致通过者\n的 CD 占比中位数仍为 12.2%。',9.3)
txt(.075,.15,'牛顿点质量，Jacobi 坐标分裂辛积分。内对距离低于 0.005 au 或半长轴改变超过 50% 即停。\n半天步长通过 33 组，采样的最大相对能量误差中位数为 0.000015。未计潮汐、广义相对论与恒星\n演化。通过仅意味着在有限时间内未触发阈值，不能解释为系统的长期存活概率。',9,gray)
end()
pdf.close()
doc=fitz.open('follow_pages.pdf');old=fitz.open('../Gaia_K3_CN.pdf');doc.insert_pdf(old)
doc.set_toc([[1,t,i+1] for i,t in enumerate(['独立检验结论','逐访光谱','多星测光','注入恢复与长期稳定性'])]+[[l,t,p+4] for l,t,p in old.get_toc()])
doc.save('Gaia_K3_CN.pdf',garbage=4,deflate=True)
