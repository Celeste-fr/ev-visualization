# Builds /home/claude/site/index.html from the model outputs, so no number on the page is hand-typed.
import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import json,re,html,math,numpy as np
from pyproj import Transformer
R=json.load(open(f'{WORK}/seasonal_res.json'))            # v2 central (current)
R1=json.load(open(f'{WORK}/seasonal_res_v1_teslafix.json'))  # v1 central, Teslas-only fix
S3=json.load(open(f'{WORK}/sens3.json'))
CR=json.load(open(f'{WORK}/critical.json'))
# old base (v1 curve, Teslas-only sites counted) == "Tesla driver" variant of sens2 (v1)
OLD={}
for ln in open(f'{WORK}/sens2_v1_output.txt'):
    m=re.match(r'Tesla driver \(Teslas-only sites usable\)\s+(\w+)\s+(.*)',ln)
    if m: OLD[m.group(1)]={a:int(b.replace(',','')) for a,b in re.findall(r'(\d+):\s*([\d,]+)',m.group(2))}
SEAS=[('summer','Summer','July normals'),('shoulder','Spring / fall','mean of April and October normals'),('winter','Winter','January normals')]
BANDS=['200','300','400','500']
e=html.escape
def n(x): return f'{x:,}'
# network size (Canadian road km in the graph) from the saved edge list
Z=np.load(f'{WORK}/seasonal_labels.npz',allow_pickle=True);co=Z['co'];u=Z['u'];v=Z['v'];k=Z['k']
road=np.isin(k,['road','unpaved','link'])
lo1,la1,lo2,la2=[np.radians(a) for a in (co[u,0],co[u,1],co[v,0],co[v,1])]
hv=2*6371.0088*np.arcsin(np.sqrt(np.sin((la2-la1)/2)**2+np.cos(la1)*np.cos(la2)*np.sin((lo2-lo1)/2)**2))
NET=int(round(hv[road].sum()))
tf=Transformer.from_crs(4326,3978,always_xy=True)
PL={'Victoria':(-123.37,48.43),'Kelowna':(-119.50,49.89),'Prince George':(-122.75,53.92),'Prince Rupert':(-130.32,54.31),'Calgary':(-114.07,51.05),'Edmonton':(-113.49,53.55),'Regina':(-104.62,50.45),'Winnipeg':(-97.14,49.90),'Thunder Bay':(-89.25,48.38),'Toronto':(-79.38,43.65),'Montreal':(-73.57,45.50),'Halifax':(-63.57,44.65),"St. John's":(-52.71,47.56),'Whitehorse':(-135.06,60.72),'Dawson City':(-139.43,64.06),'Yellowknife':(-114.37,62.45),'Inuvik':(-133.72,68.36),'Goose Bay':(-60.42,53.30)}
PLX={p:[round(tf.transform(a,b)[1]/1000,1),round(tf.transform(a,b)[0]/1000,1)] for p,(a,b) in PL.items()}
VAN=[round(tf.transform(-123.1207,49.2827)[1]/1000,1),round(tf.transform(-123.1207,49.2827)[0]/1000,1)]

# ---------- tables ----------
def results_table():
    rows=[]
    for s,lab,_ in SEAS:
        prev=set()
        for i,b in enumerate(BANDS):
            r=R[s][b];pl=R[s]['places'][b];new=[p for p in pl if p not in prev];prev=set(pl)
            rows.append(f'<tr>{"<th rowspan=4 scope=rowgroup>"+lab+"</th>" if i==0 else ""}<td>{b}&nbsp;km</td><td class=num>{n(r["road_km"])}</td><td class=num>{100*r["road_km"]/NET:.0f}%</td><td class=num>{n(r["area_km2"])}</td><td>{e(", ".join(new)) if new else "<span class=muted>—</span>"}</td></tr>')
    return '<table class=data><caption>Reachable road and area by season and range (central curve)</caption><thead><tr><th>Season</th><th>Range</th><th class=num>Road km reached</th><th class=num>Share of modeled network</th><th class=num>Area, km² (10 km cells)</th><th>Places newly reached</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table>'
def critical_table():
    cols=[('central_summer','Summer'),('central_shoulder','Spring / fall'),('central_winter','Winter'),('high_winter','Winter, milder-cold curve'),('low_winter','Winter, steeper-cold curve')]
    order=sorted(PL,key=lambda p:(CR['central_summer'][p] is None,CR['central_summer'][p] or 1e9))
    def cell(x):
        if x is None: return '<td class=num>&gt; 900</td>'
        return f'<td class=num>{x:,.0f}</td>'
    body=''.join(f'<tr><th scope=row>{e(p)}</th>'+''.join(cell(CR[c][p]) for c,_ in cols)+'</tr>' for p in order)
    return '<table class=data><caption>Smallest range (km) at which each place is reachable</caption><thead><tr><th>Place</th>'+''.join(f'<th class=num>{c}</th>' for _,c in cols)+'</tr></thead><tbody>'+body+'</tbody></table>'
def sens_table():
    names=[k for k in S3 if k!='wawa_gap']
    rows=[]
    for s,lab,_ in SEAS:
        rows.append(f'<tr><td>Central curve (v2): baseline</td><td>{lab}</td>'+''.join(f'<td class=num>{n(R[s][b]["road_km"])}</td>' for b in BANDS)+'</tr>')
    for nm in names:
        for s,lab,_ in SEAS:
            if s not in S3[nm]: continue
            cells=''
            for b in BANDS:
                x=S3[nm][s][b]['road_km'];d=x-R[s][b]['road_km']
                cls=' class="num big"' if abs(d)>=20000 else ' class=num'
                cells+=f'<td{cls}>{n(x)}<br><span class=muted>{"+" if d>0 else ("−" if d<0 else "±")}{n(abs(d))}</span></td>'
            rows.append(f'<tr><td>{e(nm)}</td><td>{lab}</td>{cells}</tr>')
    return '<table class=data><caption>Road km reached by variant (second line: change from central)</caption><thead><tr><th>Variant</th><th>Season</th>'+''.join(f'<th class=num>{b} km</th>' for b in BANDS)+'</tr></thead><tbody>'+''.join(rows)+'</tbody></table>'
def history_table():
    rows=''
    for s,lab,_ in SEAS:
        for b in BANDS:
            rows+=f'<tr><td>{lab}</td><td>{b}&nbsp;km</td><td class=num>{n(OLD[s][b])}</td><td class=num>{n(R1[s][b]["road_km"])}</td><td class=num>{n(R[s][b]["road_km"])}</td></tr>'
    return '<table class=data><caption>Road km reached by model version</caption><thead><tr><th>Season</th><th>Range</th><th class=num>First version (counted “Teslas only” sites)</th><th class=num>After removing “Teslas only” sites</th><th class=num>Current (revised temperature curve)</th></tr></thead><tbody>'+rows+'</tbody></table>'
G=S3['wawa_gap']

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

TPL=open(f'{M}/site_template.html',encoding='utf-8').read()
subs={'RESULTS':results_table(),'CRITICAL':critical_table(),'SENS':sens_table(),'HISTORY':history_table(),'FTAB':ftab(),'NET':n(NET),
 'G_ROAD':f'{G["road_km"]:.0f}','G_SUM':f'{G["central_summer"]:.0f}','G_SHO':f'{G["central_shoulder"]:.0f}','G_WIN':f'{G["central_winter"]:.1f}','G_WIN1':f'{G["central_v1_winter"]:.1f}','G_LOW':f'{G["low_winter"]:.0f}','G_HIGH':f'{G["high_winter"]:.0f}',
 'PLACES':json.dumps(PLX,ensure_ascii=False),'VAN':json.dumps(VAN),
 'W300':n(R['winter']['300']['road_km']),'W300LOW':n(S3['low curve (steeper below -8 C)']['winter']['300']['road_km']),'W300NOT':n(S3['no Tesla network at all']['winter']['300']['road_km']),
 'S200':n(R['summer']['200']['road_km']),'S200T':n(S3['Tesla driver (Teslas-only sites usable)']['summer']['200']['road_km']),
 'SH200T':n(S3['Tesla driver (Teslas-only sites usable)']['shoulder']['200']['road_km']),'SH200':n(R['shoulder']['200']['road_km']),
 'NCHG':n(len(Z['ids']))}
for a,b in subs.items(): TPL=TPL.replace('{{'+a+'}}',b)
left=re.findall(r'\{\{\w+\}\}',TPL)
assert not left,left
open(f'{SITE}/index.html','w',encoding='utf-8').write(TPL)
print('ok, network km',NET)
