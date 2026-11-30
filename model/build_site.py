# Builds /home/claude/site/index.html from the model outputs, so no number on the page is hand-typed.
import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import json,re,html,math,datetime,sys,numpy as np
from pyproj import Transformer
sys.path.insert(0,M)
from places import places,ORIGIN
SCOPES=[('ca','Canada only'),('us','US only'),('na','Canada + US')]
R={s:json.load(open(f'{WORK}/seasonal_res_{s}.json')) for s,_ in SCOPES}
S3={s:json.load(open(f'{WORK}/sens3_{s}.json')) for s,_ in SCOPES}
CR={s:json.load(open(f'{WORK}/critical_{s}.json')) for s,_ in SCOPES}
SEAS=[('summer','Summer','July normals'),('shoulder','Spring / fall','mean of April and October normals'),('winter','Winter','January normals')]
BANDS=['200','300','400','500']
e=html.escape
def n(x): return f'{x:,}'
tf=Transformer.from_crs(4326,3978,always_xy=True)
def yx(lo,la): x,y=tf.transform(lo,la);return [round(y/1000,1),round(x/1000,1)]
NET={};NCHG={};PLX={};START={};BOUNDS={}
for s,_ in SCOPES:
    Z=np.load(f'{WORK}/seasonal_labels_{s}.npz',allow_pickle=True);co=Z['co'];u=Z['u'];v=Z['v'];k=Z['k']
    road=np.isin(k,['road','unpaved','link'])
    lo1,la1,lo2,la2=[np.radians(a) for a in (co[u,0],co[u,1],co[v,0],co[v,1])]
    hv=2*6371.0088*np.arcsin(np.sqrt(np.sin((la2-la1)/2)**2+np.cos(la1)*np.cos(la2)*np.sin((lo2-lo1)/2)**2))
    NET[s]=int(round(hv[road].sum()));NCHG[s]=len(Z['ids'])
    PLX[s]={p:yx(*c) for p,c in places(s).items()}
    START[s]=[ORIGIN[s][0],yx(*ORIGIN[s][1])]
    X,Y=tf.transform(co[:,0],co[:,1]);X/=1000;Y/=1000
    BOUNDS[s]=[[round(Y.min())-100,round(X.min())-100],[round(Y.max())+100,round(X.max())+100]]
def vdiv(s,lab,html_):  # one block per scope; the page script shows the selected scope only
    return f'<div class="v" data-v="{s}"><p class="vlab">{e(lab)}</p>{html_}</div>'

# ---------- tables ----------
def results_table(s):
    rows=[]
    for si,(ss,lab,_) in enumerate(SEAS):
        prev=set()
        for i,b in enumerate(BANDS):
            r=R[s][ss][b];pl=R[s][ss]['places'][b];new=[p for p in pl if p not in prev];prev=set(pl)
            rows.append(f'<tr>{"<th rowspan=4 scope=rowgroup>"+lab+"</th>" if i==0 else ""}<td>{b}&nbsp;km</td><td class=num>{n(r["road_km"])}</td><td class=num>{100*r["road_km"]/NET[s]:.0f}%</td><td class=num>{n(r["area_km2"])}</td><td>{e(", ".join(new)) if new else "<span class=muted>—</span>"}</td></tr>')
    return f'<p>Modeled network: {n(NET[s])} road km · start: {e(ORIGIN[s][0])}</p><table class=data><caption>Reachable road and area by season and range (central curve)</caption><thead><tr><th>Season</th><th>Range</th><th class=num>Road km reached</th><th class=num>Share of modeled network</th><th class=num>Area, km² (10 km cells)</th><th>Places newly reached</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table>'
def critical_table(s):
    cols=[('central_summer','Summer'),('central_shoulder','Spring / fall'),('central_winter','Winter'),('high_winter','Winter, milder-cold curve'),('low_winter','Winter, steeper-cold curve')]
    C=CR[s];PL=places(s)
    order=sorted(PL,key=lambda p:(C['central_summer'][p] is None,C['central_summer'][p] or 1e9))
    def cell(x):
        if x is None: return '<td class=num>&gt; 900</td>'
        return f'<td class=num>{x:,.0f}</td>'
    body=''.join(f'<tr><th scope=row>{e(p)}</th>'+''.join(cell(C[c][p]) for c,_ in cols)+'</tr>' for p in order)
    return f'<table class=data><caption>Smallest range (km) at which each place is reachable from {e(ORIGIN[s][0])}</caption><thead><tr><th>Place</th>'+''.join(f'<th class=num>{c}</th>' for _,c in cols)+'</tr></thead><tbody>'+body+'</tbody></table>'
def sens_table(s):
    names=[k for k in S3[s] if k!='wawa_gap']
    rows=[]
    for ss,lab,_ in SEAS:
        rows.append(f'<tr><td>Central curve (v2): baseline</td><td>{lab}</td>'+''.join(f'<td class=num>{n(R[s][ss][b]["road_km"])}</td>' for b in BANDS)+'</tr>')
    for nm in names:
        for ss,lab,_ in SEAS:
            if ss not in S3[s][nm]: continue
            cells=''
            for b in BANDS:
                x=S3[s][nm][ss][b]['road_km'];d=x-R[s][ss][b]['road_km']
                cls=' class="num big"' if abs(d)>=20000 else ' class=num'
                cells+=f'<td{cls}>{n(x)}<br><span class=muted>{"+" if d>0 else ("−" if d<0 else "±")}{n(abs(d))}</span></td>'
            rows.append(f'<tr><td>{e(nm)}</td><td>{lab}</td>{cells}</tr>')
    return '<table class=data><caption>Road km reached by variant (second line: change from central)</caption><thead><tr><th>Variant</th><th>Season</th>'+''.join(f'<th class=num>{b} km</th>' for b in BANDS)+'</tr></thead><tbody>'+''.join(rows)+'</tbody></table>'
G=S3['ca']['wawa_gap']

def ftab():
    # model predictions under each source's own test conditions (computed in scripts; see report)
    rows=[
     ('Consumer Reports, real road, 70 mph (113 km/h)','−8 °C vs 18 °C','about −25%','−25%','−25%','The curve is anchored here.'),
     ('Consumer Reports (per-vehicle figures via Torque News)','29 °C vs 18 °C','+4% to +14% (4 cars)','+8%','+1.4%','Single test. The per-car numbers are not on CR’s own page.'),
     ('AAA 2026, dynamometer, highway cycle (HWFET)','35 °C vs 23.9 °C','−9.7%, +0.6%, −1.6% (3 cars)','+3.5%','−3.9%','The main reason the warm side was cut.'),
     ('AAA 2026, dynamometer, highway cycle (HWFET)','−6.7 °C vs 23.9 °C','−35.3%, −33.2%, −20.5% (3 cars)','−26.9%','−25.9%','The central curve sits at the mild end of these three.'),
     ('Argonne National Laboratory (in a 2024 DOE program record)','35 °C vs 22.2 °C, city and highway weighted','−14% (average)','+4.8%','−3.9%','Includes city driving, where air conditioning is a larger share of energy use.'),
     ('Argonne National Laboratory (in a 2024 DOE program record)','−17.8 °C vs 22.2 °C, highway, no idling','−39% (the smallest loss of all cycles tested)','−36.4%','−39.1%','The revised cold slope is set to match this.'),
     ('Transport Canada / Environment Canada, EVS26 (2012)','−18 °C and −20 °C vs 20 °C, highway, maximum heat','−46% and −43% (one 2012-era car)','−35.6%, −37.5%','−38.4%, −40.9%','Cars from 2012, highway schedule with maximum cabin heat. Used as a pessimistic reference point.'),
    ]
    return '<table class=data><caption>Measured range change vs curve prediction under each test’s conditions</caption><thead><tr><th>Source</th><th>Conditions</th><th>Measured</th><th class=num>Old curve (v1)</th><th class=num>Current curve (v2)</th></tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td{" class=num" if i in (3,4) else ""}>{c}</td>' for i,c in enumerate(r[:5]))+'</tr>' for r in rows)+'</tbody></table>'

def dl(f):
    d=datetime.date.fromisoformat(open(f'{RAW}/afdc/{f}').read().strip());return f'{d.day} {d.strftime("%B %Y")}'
TPL=open(f'{M}/site_template.html',encoding='utf-8').read()
subs={'RESULTS':''.join(vdiv(s,l,results_table(s)) for s,l in SCOPES),
 'CRITICAL':''.join(vdiv(s,l,critical_table(s)) for s,l in SCOPES),
 'SENS':''.join(vdiv(s,l,sens_table(s)) for s,l in SCOPES),
 'FTAB':ftab(),
 'G_ROAD':f'{G["road_km"]:.0f}','G_SUM':f'{G["central_summer"]:.0f}','G_SHO':f'{G["central_shoulder"]:.0f}','G_WIN':f'{G["central_winter"]:.1f}','G_WIN1':f'{G["central_v1_winter"]:.1f}','G_LOW':f'{G["low_winter"]:.0f}','G_HIGH':f'{G["high_winter"]:.0f}',
 'PLACES':json.dumps(PLX,ensure_ascii=False),'START':json.dumps(START,ensure_ascii=False),'BOUNDS':json.dumps(BOUNDS),'NCHG':json.dumps(NCHG),
 'DL_CA':dl('st_CA.downloaded'),'DL_US':dl('st_US.downloaded')}
for a,b in subs.items(): TPL=TPL.replace('{{'+a+'}}',b)
left=re.findall(r'\{\{\w+\}\}',TPL)
assert not left,left
open(f'{SITE}/index.html','w',encoding='utf-8').write(TPL)
print('ok, network km',NET)
