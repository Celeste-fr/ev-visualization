import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import numpy as np,shapefile,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection,PolyCollection
from pyproj import Transformer
import sys,datetime
sys.path.insert(0,M)
from places import ORIGIN
SCOPE=_os.environ.get('EV_SCOPE','ca')  # ca | us | na
SNAME={'ca':'Canada only','us':'US only','na':'Canada + US'}[SCOPE]
tf=Transformer.from_crs(4326,3978,always_xy=True)
Z=np.load(f'{WORK}/seasonal_labels_{SCOPE}.npz',allow_pickle=True);co=Z['co'];u=Z['u'];v=Z['v'];k=Z['k']
res=json.load(open(f'{WORK}/seasonal_res_{SCOPE}.json'))
X,Y=tf.transform(co[:,0],co[:,1]);P=np.c_[X,Y]/1000.0
road=np.isin(k,['road','unpaved','link'])
segs=np.stack([P[u],P[v]],axis=1)
def shp_polys(path,filt=None):
    r=shapefile.Reader(path);out=[]
    fn=[f[0] for f in r.fields[1:]]
    for sr in r.iterShapeRecords():
        if filt and not filt(dict(zip(fn,sr.record))): continue
        pts=sr.shape.points;parts=list(sr.shape.parts)+[len(pts)]
        bb=sr.shape.bbox
        if bb[2]<-170 or bb[0]>-45 or bb[3]<24 or bb[1]>84: continue
        for a,b in zip(parts[:-1],parts[1:]):
            q=np.array(pts[a:b]);x,y=tf.transform(q[:,0],q[:,1]);out.append(np.c_[x,y]/1000.0)
    return out
NE0=f'{RAW}/naturalearth/ne_10m_admin_0_countries/ne_10m_admin_0_countries'
usa=shp_polys(NE0,lambda d:d.get('ADM0_A3')=='USA')
can=shp_polys(f'{RAW}/naturalearth/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d.get('ADM0_A3')=='CAN')
oth=shp_polys(f'{RAW}/naturalearth/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d.get('ADM0_A3') in('GRL','MEX','CUB','BHS'))
lakes=shp_polys(f'{RAW}/naturalearth/ne_10m_lakes/ne_10m_lakes',lambda d:(d.get('scalerank') or 9)<=4)
provl=shp_polys(f'{RAW}/naturalearth/ne_10m_admin_1_states_provinces_lines/ne_10m_admin_1_states_provinces_lines',lambda d:d.get('ADM0_A3') in('CAN','USA'))
COL=['#2d0b59','#a1307d','#ec5b3f','#f5a623']  # 200,300,400,500 magma-like ordinal ramp: lightness monotone, light end 2.03:1 (validator); multi-hue on purpose so thin lines stay distinguishable
LAB=['200 km','300 km','400 km','500 km']
TITLE={'summer':'Summer (July normals)','shoulder':'Spring / fall (April & October normals)','winter':'Winter (January normals)'}
van=np.array(tf.transform(*ORIGIN[SCOPE][1]))/1000
for s in ('summer','shoulder','winter'):
    b=Z[s]
    fig,ax=plt.subplots(figsize=(13,9.2) if SCOPE=="ca" else (13,11.4),dpi=170)
    fig.patch.set_facecolor('#eef2f0');ax.set_facecolor('#d9e6ee')
    ax.add_collection(PolyCollection(oth,facecolors='#e9ebe7',edgecolors='#c9cec9',linewidths=0.3))
    ax.add_collection(PolyCollection(can,facecolors='#e9ebe7' if SCOPE=='us' else '#ffffff',edgecolors='#9aa6a0',linewidths=0.4))
    ax.add_collection(PolyCollection(usa,facecolors='#e9ebe7' if SCOPE=='ca' else '#ffffff',edgecolors='#9aa6a0',linewidths=0.4))
    ax.add_collection(PolyCollection(lakes,facecolors='#d9e6ee',edgecolors='none'))
    ax.add_collection(LineCollection(provl,colors='#aeb8b2',linewidths=0.5,linestyles=(0,(4,2))))
    un=road&(b==9);ax.add_collection(LineCollection(segs[un],colors='#b9bdba',linewidths=0.35))
    for ri in (3,2,1,0):
        m=road&(b==ri);ax.add_collection(LineCollection(segs[m],colors=COL[ri],linewidths=1.0 if ri else 1.15))
    ax.plot(*van,marker='*',ms=13,color='#111',mec='white',mew=1.2,zorder=5);ax.annotate(ORIGIN[SCOPE][0],van,xytext=(8,-14),textcoords='offset points',fontsize=10,fontweight='bold')
    if SCOPE=='ca': ax.set_xlim(-2450,3050);ax.set_ylim(-850,3350)
    else: ax.set_xlim(-4300,3150 if SCOPE=='na' else 2300);ax.set_ylim(-2850,3550);ax.set_aspect('equal');ax.axis('off')
    hs=[plt.Line2D([],[],color=c,lw=3) for c in COL]+[plt.Line2D([],[],color='#b9bdba',lw=2)]
    lab=[f"{LAB[i]}: {res[s][str(r)]['road_km']:,} km of road" for i,r in enumerate((200,300,400,500))]+['Not reachable with 500 km']
    leg=ax.legend(hs,lab,loc='lower left',bbox_to_anchor=(0.005,0.01),title='Reachable with mild-weather highway range of …',fontsize=9.5,title_fontsize=9.5,frameon=True,facecolor='white',edgecolor='#ccd3cf')
    ax.set_title(SNAME+' · '+TITLE[s],fontsize=17,fontweight='bold',loc='left',pad=8,color='#14201c')
    dls=' and '.join(f"{c} {datetime.date.fromisoformat(open(f'{RAW}/afdc/st_{c}.downloaded').read().strip()):%d %b %Y}" for c in {'ca':['CA'],'us':['US'],'na':['CA','US']}[SCOPE])
    fig.text(0.012,0.012,f'Roads: Natural Earth 1:10m North America ({SNAME}; Hawaii and Puerto Rico excluded; US ferries over 30 km excluded). Chargers: US DOE AFDC station data, public stations (Teslas-only sites excluded), downloaded {dls}.\nTemperature: WorldClim 2.1 10′ tavg adjusted to NOAA GHCN-CAMS 1991–2020 normals. Range factor f(T): central curve v2. One-way reach from {ORIGIN[SCOPE][0]}, full recharge at each charger.',fontsize=7,color='#5a6662')
    plt.subplots_adjust(left=0.005,right=0.995,top=0.955,bottom=0.03)
    fig.savefig(f'{WORK}/map_{SCOPE}_{s}.png',facecolor=fig.get_facecolor());fig.savefig(f'{SITE}/img/map_{SCOPE}_{s}.png',facecolor=fig.get_facecolor(),dpi=110);plt.close(fig)
    print('saved',s)
