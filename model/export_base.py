# Simplified Natural Earth basemap (public domain) for the Leaflet map -> site/data/base.json
import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import shapefile,json,numpy as np,sys
sys.path.insert(0,f'{M}')
from pyproj import Transformer
tf=Transformer.from_crs(4326,3978,always_xy=True)
TOL=2.0  # km
def dp(P,tol):
    if len(P)<3: return P
    keep=np.zeros(len(P),bool);keep[0]=keep[-1]=True;st=[(0,len(P)-1)]
    while st:
        a,b=st.pop()
        if b<=a+1: continue
        A=P[a];B=P[b];AB=B-A;L=np.hypot(*AB);seg=P[a+1:b]-A
        d=np.abs(AB[0]*seg[:,1]-AB[1]*seg[:,0])/L if L>0 else np.hypot(seg[:,0],seg[:,1])
        j=int(np.argmax(d))
        if d[j]>tol: m=a+1+j;keep[m]=True;st+=[(a,m),(m,b)]
    return P[keep]
def layer(path,filt,poly=True,minpts=4,minbbox=0.0):
    r=shapefile.Reader(path);fn=[f[0] for f in r.fields[1:]];out=[]
    for sr in r.iterShapeRecords():
        d=dict(zip(fn,sr.record))
        if not filt(d): continue
        pts=sr.shape.points;parts=list(sr.shape.parts)+[len(pts)]
        for a,b in zip(parts[:-1],parts[1:]):
            q=np.array(pts[a:b])
            if q[:,0].max()<-170 or q[:,0].min()>-45 or q[:,1].max()<24: continue
            bb=(q[:,0].max()-q[:,0].min())*(q[:,1].max()-q[:,1].min())
            if poly and bb<minbbox: continue
            x,y=tf.transform(q[:,0],q[:,1]);q=np.c_[x,y]/1000.0
            s=dp(q,TOL)
            if len(s)>=(minpts if poly else 2): out.append(np.round(s[:,::-1],1).tolist())  # [y,x] km for Leaflet CRS.Simple
    return out
NE=f'{RAW}/naturalearth'
B={'can':layer(f'{NE}/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d.get('ADM0_A3')=='CAN',minbbox=0.02),
   'usa':layer(f'{NE}/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d.get('ADM0_A3')=='USA',minbbox=0.02),
   'oth':layer(f'{NE}/ne_10m_admin_0_countries/ne_10m_admin_0_countries',lambda d:d.get('ADM0_A3') in('GRL','MEX','CUB','BHS'),minbbox=0.05),
   'lakes':layer(f'{NE}/ne_10m_lakes/ne_10m_lakes',lambda d:(d.get('scalerank') or 9)<=3,minbbox=0.05),
   'prov':layer(f'{NE}/ne_10m_admin_1_states_provinces_lines/ne_10m_admin_1_states_provinces_lines',lambda d:d.get('ADM0_A3') in('CAN','USA'),poly=False)}
json.dump(B,open(f'{SITE}/data/base.json','w'),separators=(',',':'))
print({k:len(v) for k,v in B.items()})
