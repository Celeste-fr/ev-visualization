import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import sys,json;sys.argv=['x']
exec(open(f'{M}/seasonal.py').read().split("if __name__=='__main__':")[0])
from scipy.sparse.csgraph import dijkstra as dj
# Sensitivity on the v2 central curve. Output: /home/claude/roads/sens3.json + stdout.
OUT={}
co,u,v,L,k,mid,ids=build(chargers())
n=len(co);A=sp.coo_matrix((np.r_[L,L],(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
ids=np.array(ids)
def nearest_charger(lo,la): return ids[np.argmin((co[ids,0]-lo)**2+(co[ids,1]-la)**2)]
if SCOPE in ('ca','na'):  # Wawa -> Sault Ste. Marie is a Canadian route measure
    w=nearest_charger(-84.780,47.983)
    d=dj(A,indices=w,limit=400)
    south=ids[(co[ids,1]<47.0)&(co[ids,1]>46.2)&(co[ids,0]>-84.7)&(co[ids,0]<-83.5)]
    j=south[np.argmin(d[south])]
    gap={'from':co[w].tolist(),'to':co[j].tolist(),'road_km':round(float(d[j]),1)}
    for fn in ('central','central_v1','low','high'):
        for s in ('summer','shoulder','winter'):
            t=SEASON[s](mid[:,0],mid[:,1]);f=FUN[fn](t);ww=L/f
            B=sp.coo_matrix((np.r_[ww,ww],(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
            gap[f'{fn}_{s}']=round(float(dj(B,indices=w,limit=700)[j]),1)
    print('Wawa gap',gap,flush=True);OUT['wawa_gap']=gap
# CAMS-only climate (no WorldClim downscaling): bilinear-free nearest 0.5 deg cell
def Tc(m,lo,la):
    r=np.clip(((90-la)*2).astype(int),0,359);c=np.clip(((lo+180)*2).astype(int),0,719)
    v=air[m-1][r,c].copy();v[~np.isfinite(v)]=0;return v
CAMS={'summer':lambda lo,la:Tc(7,lo,la),'shoulder':lambda lo,la:(Tc(4,lo,la)+Tc(10,lo,la))/2,'winter':lambda lo,la:Tc(1,lo,la)}
base=(co,u,v,L,k,mid,list(ids))
variants=[('Tesla driver (Teslas-only sites usable)',lambda:build(chargers(tesla_driver=True)),'central',None,('summer','shoulder','winter')),
 ('low curve (steeper below -8 C)',lambda:base,'low',None,('shoulder','winter')),
 ('high curve (milder below -8 C)',lambda:base,'high',None,('shoulder','winter')),
 ('strict (no guest/customer/Tesla-restricted)',lambda:build(chargers(strict=True)),'central',None,('summer','shoulder','winter')),
 ('no Tesla network at all',lambda:build(chargers(no_tesla=True)),'central',None,('summer','shoulder','winter')),
 ('CAMS-only climate (no WorldClim)',lambda:base,'central','cams',('summer','shoulder','winter'))]
for nm,bf,fn,clim,seas in variants:
    b=bf();OUT[nm]={}
    for s in seas:
        if clim=='cams':
            keep=SEASON[s];SEASON[s]=CAMS[s]
        try: o,_,_,_=solve(*b,s,fn)
        finally:
            if clim=='cams': SEASON[s]=keep
        OUT[nm][s]={r:{'road_km':o[r]['road_km'],'area_km2':o[r]['area_km2']} for r in RANGES}
        print(f'{nm:46s} {s:8s}',' '.join(f'{r}:{o[r]["road_km"]:>7,}' for r in RANGES),flush=True)
        json.dump(OUT,open(f'{WORK}/sens3_{SCOPE}.json','w'))
print('done')
