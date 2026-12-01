import json,numpy as np,shapefile,matplotlib
matplotlib.use('Agg');import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection,LineCollection
from pyproj import Transformer
tf=Transformer.from_crs(4326,3978,always_xy=True)
NE='/data/ev-visualization/raw/naturalearth'
def polys(path,filt,line=False):
    r=shapefile.Reader(path);fn=[f[0] for f in r.fields[1:]];out=[]
    for sr in r.iterShapeRecords():
        if not filt(dict(zip(fn,sr.record))): continue
        bb=sr.shape.bbox
        if bb[2]<-170 or bb[0]>-45 or bb[3]<24: continue
        pts=sr.shape.points;parts=list(sr.shape.parts)+[len(pts)]
        for a,b in zip(parts[:-1],parts[1:]):
            q=np.array(pts[a:b]);x,y=tf.transform(q[:,0],q[:,1]);out.append(np.c_[x,y]/1000)
    return out
land=polys(f'{NE}/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d['ADM0_A3'] in('CAN','USA'))
oth=polys(f'{NE}/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d['ADM0_A3'] in('MEX','GRL','CUB','BHS'))
lakes=polys(f'{NE}/ne_10m_lakes/ne_10m_lakes',lambda d:(d.get('scalerank') or 9)<=3)
prov=polys(f'{NE}/ne_10m_admin_1_states_provinces_lines/ne_10m_admin_1_states_provinces_lines',lambda d:d['ADM0_A3'] in('CAN','USA'))
P=json.load(open('/data/ev-visualization/work/places_cg2.json'))
fig,ax=plt.subplots(figsize=(14,12.5),dpi=150);fig.patch.set_facecolor('#eef2f0');ax.set_facecolor('#d9e6ee')
ax.add_collection(PolyCollection(oth,facecolors='#e9ebe7',edgecolors='#c9cec9',linewidths=.3))
ax.add_collection(PolyCollection(land,facecolors='#ffffff',edgecolors='#9aa6a0',linewidths=.4))
ax.add_collection(PolyCollection(lakes,facecolors='#d9e6ee',edgecolors='none'))
ax.add_collection(LineCollection(prov,colors='#c3cbc6',linewidths=.4,linestyles=(0,(4,2))))
T=[(1,30,'#2d0b59',7.5,8.2,'bold'),(31,60,'#a1307d',6,7.2,'normal'),(61,100,'#ec5b3f',4.5,6.3,'normal')]
for lo,hi,c,ms,fs,fw in T[::-1]:
    s=[p for p in P if lo<=p['rank']<=hi];x,y=tf.transform([p['lon'] for p in s],[p['lat'] for p in s]);x=np.array(x)/1000;y=np.array(y)/1000
    ax.plot(x,y,'o',ms=ms,color=c,mec='white',mew=.7,zorder=4,label=f'Rank {lo}–{hi}',ls='none')
    for p,a,b in zip(s,x,y):
        ax.annotate(f"{p['rank']} {p['name'].replace(',  D.C.','')}",(a,b),xytext=(4,2),textcoords='offset points',fontsize=fs,fontweight=fw,color='#1d2421',zorder=5)
ax.set_xlim(-4300,3450);ax.set_ylim(-2850,3550);ax.set_aspect('equal');ax.axis('off')
ax.legend(loc='lower left',fontsize=10,frameon=True,facecolor='white',edgecolor='#ccd3cf',title='Circle growth, Variation II',title_fontsize=10)
ax.set_title('Top 100 places: Natural Earth rank (population tiebreak) + circle-growth spread',loc='left',fontsize=15,fontweight='bold',color='#14201c')
fig.text(.012,.01,'Pool: Natural Earth 10m populated places in Canada and the US on the connected road network (896). Importance: SCALERANK, ties by POP_MAX. Method: van Kreveld, van Oostrum & Snoeyink (1997), Circle Growth Variation II.',fontsize=7.5,color='#5a6662')
plt.subplots_adjust(left=.005,right=.995,top=.96,bottom=.03)
fig.savefig('/data/scratch/ev-us/places_top100.png',facecolor=fig.get_facecolor())
