"""Render a standalone Chinese research note from verified output tables."""
from pathlib import Path
import json,os
import pandas as pd
import numpy as np
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
root=Path(__file__).resolve().parents[1]
out=root/'results'
dest=root/'output/pdf'
dest.mkdir(exist_ok=True,parents=True)
def read(n):return pd.read_csv(out/(n+'.csv'))
def js(n):return json.loads((out/(n+'.json')).read_text())
for style in ['Light','Medium']:
    pm.registerFont(TTFont(style,os.getenv('FONT_'+style.upper(),'/System/Library/Fonts/STHeiti '+style+'.ttc')))
c=Canvas(str(dest/'Gaia_K3_Field_CN.pdf'),pagesize=A4,invariant=1)
c.setTitle('Gaia K3 | 41 天候选信号的同场标定与分段预测')
c.setAuthor('Gaia K3 analysis')
W,H=A4
navy='#142F48';teal='#00736E';rust='#AF4627';grey='#425D71';pale='#E8F3F3';blue='#497C9D';light='#F2F6F8'
def line(x,y,X,Y,co='#C6D6DC',width=.6):
    c.setLineWidth(width);c.setStrokeColor(HexColor(co));c.line(x,H-y,X,H-Y)
def box(x,y,w,h,co):
    c.setFillColor(HexColor(co));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def text(x,y,s,size=10,co=navy,b=False,align='left'):
    f='Medium' if b else 'Light'
    s=str(s)
    w=pm.stringWidth(s,f,size)
    if align=='center':x-=w/2
    if align=='right':x-=w
    if x<18 or x+w>W-18:raise ValueError((s,x,w))
    c.setFillColor(HexColor(co));c.setFont(f,size);c.drawString(x,H-y,s)
def body(y,s,size=10.3,co=grey,x=43,width=509,lead=17):
    for para in s.split('\n'):
        row=''
        for word in para:
            if pm.stringWidth(row+word,'Light',size)>width-9 and word not in '，。；、）！：、':
                text(x,y,row,size,co);row='';y+=lead
            row+=word
        if row:text(x,y,row,size,co);y+=lead
    return y
def page(i,title,sub):
    text(43,41,'GAIA   DR4     /     K3      +      NSS',9,teal,True)
    text(552,41,'2026.12.30     /     1310908754150989824',8.8,grey,False,'right')
    line(43,53,552,53,teal,1.1)
    text(43,92,title,21,navy,True)
    text(43,117,sub,10,grey)
    line(43,792,552,792)
    text(43,810,'TIC 458517791      /      2MASS J16375183+2831560      /      同场标定与分段预测',8.4,grey)
    text(552,810,f'0{i}    /    04',9,teal,True,'right')
def section(y,s):
    text(43,y,s,12.4,teal,True)
def table(y,xs,rows,h=25,hi=-1,size=9.3):
    for i,row in enumerate(rows):
        box(43,y,509,h,navy if i==0 else (pale if i==hi else light if i%2 else '#FAFBFC'))
        for j,(x,s) in enumerate(zip(xs,row)):
            width=(xs[j+1] if j<len(xs)-1 else 552)-x-3
            fs=min(size,width/max(1,pm.stringWidth(str(s),'Light',1)))
            if fs<7:print('small cell',s,fs)
            text(x,y+.5*h+3,s,fs,'#FFFFFF' if i==0 else navy,i in [0,hi])
        y+=h
    return y
def pc(v):return f'{100*v:.2f}%'
def ran(v):
    digits=3 if max(v)<0.001 else 2
    return f'{100*min(v):.{digits}f}–{100*max(v):.{digits}f}%'
def signed(v):return f'{v:+.1f}'.replace('-','−')
modes=['base','field','free']
names=['仅三、五阶','同场约束四、六阶','放开四、六阶']
scores=read('scores')
best=scores[scores.selection=='best'].set_index('mode')
fold=read('folds')
chosen=read('chosen')
full=chosen[chosen.fold==-1].set_index(['mode','k'])
q=best.loc['field'];times=fold[fold['mode']=='field']
alt=best.loc['free']
page(1,'41 天轨道能预测留出的 Gaia 观测吗？','三体模型 (AB)–C 与双双星模型 (AB)–(CD)   /   116 次沿扫描方向天测   /   五段交叉验证')
box(43,141,509,83,pale)
text(56,167,f'同场约束下，2+2 构型在五段中的 {int(q.wins)} 段预测更准',14,teal,True)
body(189,f'留出位置的均方根误差从 {q.rms3:.1f} 降至 {q.rms22:.1f} 微角秒。允许目标自由拟合扫描角项后，\n两个模型的误差分别为 {alt.rms3:.1f} 和 {alt.rms22:.1f} 微角秒。现有数据仍不足以确认第二对恒星。',10.2,navy,56,478)
section(255,'三种扫描角处理下的预测误差')
rows=[['扫描角模型','三体 RMS','2+2 RMS','误差改善量','2+2 占优','CD 周期（天）']]
for mode,name in zip(modes,names):
    r=best.loc[mode]
    rows.append([name,f'{r.rms3:.1f}',f'{r.rms22:.1f}',signed(r.delta),f'{int(r.wins)} / 5',f"{full.loc[(mode,22)].P_CD:.3f}"])
table(268,[52,174,250,321,402,466],rows,25,2)
body(387,'RMS 单位为微角秒。改善量为三体减去 2+2 的留出标准化残差平方和，正值支持 2+2。\n最后一列是全数据拟合的初始瞬时周期，与残差谱峰不同。各模型均含三阶和五阶扫描角项。',9.4)
section(442,'分段结果显示预测优势来自哪些时期')
for j,(label,col) in enumerate(zip(['仅三、五阶','同场约束','自由拟合'],[blue,teal,rust])):
    box(304+83*j,434,10,6,col);text(318+83*j,441,label,8.3,grey)
mx=max(20,10*np.ceil(fold.delta.max()/10));mn=min(-10,10*np.floor(fold.delta.min()/10))
def yy(x):return 598-(x-mn)*125/(mx-mn)
for v in np.arange(mn,mx+1,10):
    line(74,yy(v),545,yy(v),grey if v==0 else '#DCE6E9',.8 if v==0 else .45)
    text(66,yy(v)+3,str(int(v)),8.3,grey,False,'right')
for i,r in enumerate(times.itertuples()):
    x=121+i*94
    for j,(mode,col) in enumerate(zip(modes,[blue,teal,rust])):
        v=fold[(fold['mode']==mode)&(fold.fold==i)].delta.iloc[0]
        box(x+15*(j-1)-6,min(yy(v),yy(0)),12,abs(yy(v)-yy(0)),col)
        if j==1:
            level=fold.loc[fold.fold==i,'delta']
            text(x,yy(level.max() if v>=0 else level.min())+(-6 if v>=0 else 12),signed(v),8,teal,True,'center')
    text(x,623,f'第 {i+1} 段  ·  {r.n} 次',9,navy,False,'center')
text(43,649,'各段按时间先后排列，纵轴为留出误差改善量。标注值对应同场约束。',9.3,grey)
section(686,'如何解读')
body(708,f'两个模型均含约 24 和 712 天轨道，2+2 另加 CD 内轨道。第一段贡献了总改善量的 {times.delta.iloc[0]/q.delta:.0%}，第四段三体模型更准。多星未分辨时，像形可能随扫描方向改变。仍需独立检验 CD 的相位和光比。')
text(43,778,'本页的改善量是预测评分。各段训练数据重叠，不能把分段胜数换算为独立检验的显著性。',9,rust)
c.showPage()
prior=js('prior')
stars=read('controls')
tight=stars[stars.use]
coeff=read('coefficients')
target=js('audit')
nvisit=int(stars.n.sum());ntight=int(tight.n.sum())
page(2,'用同场参考星约束扫描角偏差','ESA Gaia DR4 逐历元天测   /   目标周围 3 度   /   按位置、G 星等与 BP−RP 颜色选星')
section(153,'从目录到可用过境')
body(177,f'在 179 颗低 RUWE 候选星中，先按角距离、星等差和颜色差排序，再获取前 60 颗的逐历元数据，共 {nvisit:,} 次可用过境。主标定采用其中 13 颗与目标的 G 星等差不超过 0.5、BP−RP 色差不超过 0.30 的参考星，共 {ntight:,} 次过境。目标未参与标定。')
section(253,'四个系数在参考星与目标之间的差异')
text(43,274,'单位为微角秒，横轴表示沿扫描方向的位置偏差系数。每个点对应一颗参考星。',9.4,grey)
for i,(name,col) in enumerate(zip(['13 颗匹配星','目标三体解','目标 2+2 解'],[blue,rust,teal])):
    box(235+103*i,290,7,7,col);text(246+103*i,297,name,8.8,grey)
def xx(x):return 121+(x+50)/110*407
for v in range(-50,61,10):
    line(xx(v),310,xx(v),449,grey if v==0 else '#D5E0E4')
    text(xx(v),465,str(v).replace('-','−'),8.6,grey,False,'center')
for i,r in enumerate(coeff.itertuples()):
    y=327+i*34
    text(44,y+3,['sin 4ψ','cos 4ψ','sin 6ψ','cos 6ψ'][i],10,navy)
    for j,v in enumerate(tight[r.term].values):
        c.setFillColor(HexColor(blue));c.circle(xx(v*1000),H-y+(j%5-2)*2.9,1.8,stroke=0,fill=1)
    for v,col,dy in [(r.triple,rust,-4),(r.quad,teal,4)]:
        box(xx(v*1000)-3,y+dy-3,6,6,col)
body(488,'ψ 为 Gaia 扫描位置角。目标点采用四、六阶项自由拟合的全数据结果，未施加参考星约束。',9.4)
rows=[['标定样本','星数','sin 4ψ','cos 4ψ','sin 6ψ','cos 6ψ']]
for key,lab in [('field','星等与颜色匹配'),('wide','全部合格参考星'),('gate','主门控为 10')]:
    a=prior[key];rows.append([lab,str(a['n'])]+[f'{v*1000:.2f}' for v in a['sd_mas']])
table(504,[52,190,255,330,405,480],rows,23,1)
body(621,'表中为各系数的稳健离散度（1.4826 倍中位绝对偏差，微角秒）。在主检验中，每个系数都以匹配星的中位数为中心，用对应离散度作高斯约束。离散度含测量噪声，各系数独立是工作假设。',9.7)
section(693,'相近时刻的观测能提供多少信息？')
a=read('coincidence');a=a[(a['mode']=='field')&(a.references=='all')].set_index('k')
body(716,f'要求两次过境相差不超过 15 分钟、扫描方向相差不超过 5 度。目标有 {int(a.loc[3].n_ge3)} 次过境能匹配至少三颗参考星。参考星残差中位数与目标三体、2+2 残差的秩相关系数为 {a.loc[3].rho:+.2f}、{a.loc[22].rho:+.2f}。未逐次扣除这一中位数。',9.8)
c.showPage()
scan=pd.concat([read('scans_'+s) for s in ('base','field','free','wide','gate')])
z=scan[(scan.model==3)&(scan['mode']=='field')]
short=scan[(scan.model==22)&(scan['mode']=='field')]
page(3,'同场约束如何改变周期搜索？','三体残差检验 41 天峰   /   2+2 残差检验两个短周期   /   各用三组原始链代表解')
section(153,'不同扫描角模型下的 41 天峰')
rows=[['扫描角模型','全频段最高峰（天）','窗口内拟合改善量','高斯全局假警报率']]
for mode,name in zip(modes+['wide','gate'],names+['全部参考星约束','同门控参考星约束']):
    s=scan[(scan.model==3)&(scan['mode']==mode)]
    lo,hi=s.peak_d.min(),s.peak_d.max()
    rows.append([name,f'{lo:.2f}–{hi:.2f}' if hi-lo>.005 else f'{lo:.2f}',f'{s.power_c.min():.1f}–{s.power_c.max():.1f}',ran(s.fap_gauss_c)])
table(168,[52,187,320,443],rows,24,2)
body(334,'在 2 至 1,500 天内比较 4,000 次无额外信号模拟的全频段最大改善量，与观测候选窗口的最大值。窗口中心为 41.29 天，频率半宽为观测时长的倒数。表中范围只反映三组代表解的差异。',9.8)
section(404,'保留实测扫描角系数分布与同日相关性')
rows=[['候选周期','输入','高斯噪声','参考星抽样','参考星抽样与同日分块']]
for s,key,period,obs in [(z,'c','约 41 天','三体 AL'),(short,'a','3.896 天','2+2 AL 与 RV'),(short,'b','2.341 天','2+2 AL 与 RV')]:
    rows.append([period,obs]+[ran(s['fap_'+model+'_'+key]) for model in ['gauss','empirical','day']])
table(419,[52,129,226,328,426],rows,26,1,9)
body(547,'AL 为沿扫描方向的位置，RV 为视向速度。高斯检验将四个系数的方差纳入协方差矩阵。参考星抽样每次抽取一颗星的整组系数，第三种检验还将扣除自由扫描角项后的残差按同日分块翻转符号，并校正杠杆值。每种情形都使用加一校正。',9.8)
pair=read('paired')
section(620,'为什么分块试验会给出很低的假警报率？')
body(643,f'构造噪声前若先自由拟合四、六阶项，每组 4,000 次模拟中只有 0 或 1 次超过 41 天窗口的观测峰值。保持同一批参考星抽样和翻转符号，仅改用未先拟合这两阶的残差，假警报率升至 {ran(pair.fap_base)}。两种处理分别可能去除候选信号或将信号留在噪声中。',9.7,rust)
section(716,'结论边界')
body(738,'检验只针对当前目标和残差模型，没有校正跨目标选择。自由正弦拟合不强制天测与速度遵循同一轨道。两个短周期仍无充分依据支持第五颗天体。',9.7)
c.showPage()
page(4,'对初始轨道、门控和数值精度的检验','用训练数据选择局部最优解   /   留出天测独立评分   /   轨道和候选窗口沿用原项目')
section(153,'留出检验的范围')
body(176,'从 ESA 下载的 134 次过境中，116 次含可用的天测 CCD，共 1,030 个测量点。按逆方差合并并作太阳系质心时间改正后，所有位置都与原表相差不到 0.001 微角秒。约 1,895 天的基线分为五个等长时段，每次留出一段天测，重新拟合其余天测与全部辅助数据。')
body(248,'每次保留 64 条 Gaia 和 4 条 APOGEE 速度、四夜压缩光谱、八带星等及星等偏移约束。额外噪声固定为 0.07 毫角秒、0.55 和 0.17 千米每秒。检验只衡量已选周期附近的条件预测能力。')
section(313,'起点改变后，留出误差改善量是否同号？')
rws=[['初始条件','仅三、五阶','同场约束','自由拟合']]
for key,label in [('best','四组择优'),('generic','原模型默认值'),('seed0','链 0'),('seed1','链 1'),('seed2','链 2')]:
    r=scores[scores.selection==key].set_index('mode')
    rws.append([label]+[signed(r.loc[k].delta) for k in modes])
table(326,[52,213,344,464],rws,22,1)
a=read('all_fits');subset=read('subsets');sub=subset[subset['mode']=='field'].set_index('subset')
no_cap=scores[(scores.selection=='converged')&(scores['mode']=='field')].iloc[0]
body(478,f'共完成 {len(a)} 次拟合，其中 {sum(a.status==0)} 次达 320 次函数评估上限，入选的 36 个解中有 {sum(chosen.status==0)} 个达到上限。剔除达上限的解，同场约束的改善量为 {signed(no_cap.delta)}。原始链使用过全数据，默认值也沿用已知轨道。积分步长减半后，天测预测最多改变 {chosen.max_shift_uas.max():.2f} 微角秒。',9.8)
section(550,'分组与动力学检查')
body(573,f'按目标的主门控拆分留出误差。门控 10 的 {int(sub.loc["gate10"].n)} 次过境贡献 {signed(sub.loc["gate10"].delta)}，其他门控贡献 {signed(sub.loc["other"].delta)}。前后各 58 次过境的贡献为 {signed(sub.loc["early"].delta)} 与 {signed(sub.loc["late"].delta)}。这些分组使用同一批留出预测。',9.9)
dyn=read('dynamics');ok=dyn[dyn.flag==0]
body(635,f'对三种扫描角处理下的六个全数据解，各用两个步长向前积分 1,000 年。{len(dyn)} 次中有 {len(ok)} 次完成，完成者的最大抽样相对能量误差为 {ok.max_sampled_dE.max():.2e}。有限时长检验无法给出长期稳定概率。',9.9)
section(698,'数据与复现')
body(721,'ESA Gaia DR4 / DPAC、SDSS APOGEE DR17。原模型沿用经验光谱模板与光度关系，假设速度追踪主星 A。复现包保留原始输入、参考星查询和逐次预测。运行 bash run.sh --check 可复查缓存结果。',9.4)
c.showPage()
c.save()
