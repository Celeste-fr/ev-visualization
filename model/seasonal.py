import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import pickle,numpy as np,math,csv,json,re,time,collections,tifffile,netCDF4,warnings
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra,breadth_first_order
from scipy.spatial import cKDTree
warnings.filterwarnings('ignore')
R=6371.0088
def hav(a,b):
    lo1,la1=map(math.radians,a);lo2,la2=map(math.radians,b)
    return 2*R*math.asin(math.sqrt(math.sin((la2-la1)/2)**2+math.cos(la1)*math.cos(la2)*math.sin((lo2-lo1)/2)**2))
# ---------- climate: WorldClim 10' detail, shifted to NOAA GHCN-CAMS 1991-2020 normals ----------
WC={m:tifffile.imread(f'{RAW}/worldclim/wc2.1_10m_tavg_{m:02d}.tif').astype(np.float32) for m in (1,4,7,10)}
for a in WC.values(): a[a<-1000]=np.nan
nc=netCDF4.Dataset(f'{RAW}/cams/air.mon.ltm.1991-2020.nc');air=np.array(nc.variables['air'][:],dtype=np.float32)-273.15
air[air<-150]=np.nan  # masked
# CAMS: lat 89.75..-89.75 (360), lon 0.25..359.75 (720). Rearrange lon to -180..180
air=np.concatenate([air[:,:,360:],air[:,:,:360]],axis=2)
def delta(m):
    w=WC[m];blk=np.nanmean(w.reshape(360,3,720,3),axis=(1,3))
    d=air[m-1]-blk;d[~np.isfinite(d)]=0;return d
DL={m:delta(m) for m in (1,4,7,10)}
def T(m,lo,la):
    r=np.clip(((90-la)*6).astype(int),0,1079);c=np.clip(((lo+180)*6).astype(int),0,2159)
    v=WC[m][r,c]+DL[m][r//3,c//3]
    # fill nan (coast/water pixels) with CAMS cell
    bad=~np.isfinite(v);v[bad]=air[m-1][r[bad]//3,c[bad]//3];v[~np.isfinite(v)]=0
    return v
SEASON={'summer':lambda lo,la:T(7,lo,la),'shoulder':lambda lo,la:(T(4,lo,la)+T(10,lo,la))/2,'winter':lambda lo,la:T(1,lo,la)}
# ---------- temperature -> range factor (highway, relative to 18 C) ----------
# v1 (superseded 2026-11-29): warm side rose to +8% at ~29 C; cold side linear 0.0096/C all the way down.
def f_central_v1(t): return np.where(t>=18,np.minimum(1.08,1+0.0073*(t-18)),np.maximum(0.40,1-0.25/26*(18-t)))
# v2 warm side (all curves): +0.73%/C from 18 C, capped at +3% (reached ~22 C), flat to 25 C, then -0.4%/C.
#   Basis: AAA 2026 HWFET 95F vs 75F (-9.7/+0.6/-1.6%), Argonne -14% at 95F vs 72F, Geotab peak 21.5 C.
def warm(t): return np.where(t<=25,np.minimum(1.03,1+0.0073*(t-18)),1.03-0.004*(t-25))
# v2 central cold side: unchanged to -8 C (CR: 0.75); below -8 C slope 0.0125/C, so f(-17.8)=0.628 = 1.03*(1-0.39),
#   i.e. Argonne's minimum (highway, no idle) 39% loss at 0F vs 72F. Extrapolated below -18 C.
def f_central(t): return np.where(t>=18,warm(t),np.maximum(0.40,np.where(t>=-8,1-0.25/26*(18-t),0.75-0.0125*(-8-t))))
def f_low(t):     return np.where(t>=18,warm(t),np.maximum(0.35,np.where(t>=-8,1-0.25/26*(18-t),0.75-(0.75-0.54)/7*(-8-t))))
def f_high(t):    return np.where(t>=18,warm(t),np.maximum(0.45,np.where(t>=-8,1-0.25/26*(18-t),0.75-0.0075*(-8-t))))
FUN={'central':f_central,'low':f_low,'high':f_high,'central_v1':f_central_v1}
# ---------- graph ----------
G=pickle.load(open(f'{WORK}/graph.pkl','rb'));coords=list(G['coords']);E=list(G['edges'])
C=np.array(coords);xy=np.c_[np.radians(C[:,0])*np.cos(np.radians(C[:,1]))*R,np.radians(C[:,1])*R];tr=cKDTree(xy)
def near(lo,la):
    d,j=tr.query([math.radians(lo)*math.cos(math.radians(la))*R,math.radians(la)*R]);return int(j),d
FER={'Tsawwassen-Swartz Bay':((-123.132,49.006),(-123.410,48.689)),'Horseshoe Bay-Departure Bay':((-123.272,49.375),(-123.955,49.193)),'Horseshoe Bay-Langdale':((-123.272,49.375),(-123.471,49.434)),'Earls Cove-Saltery Bay':((-124.007,49.752),(-124.175,49.776)),'Prince Rupert-Skidegate':((-130.32,54.31),(-132.07,53.24)),'North Sydney-Port aux Basques':((-60.25,46.21),(-59.13,47.57)),'Souris-Cap-aux-Meules':((-62.25,46.35),(-61.86,47.38)),'Kingston-Wolfe Island':((-76.48,44.23),(-76.43,44.20))}
for nm,(a,b) in FER.items():
    ja,_=near(*a);jb,_=near(*b);E.append((ja,jb,hav(C[ja],C[jb]),'ferry'))
nroad=len(coords)
# ---------- chargers ----------
EXC=re.compile(r'(employee|staff|member)',re.I)
def chargers(strict=False,no_tesla=False,tesla_driver=False):
    cl={}
    for x in csv.DictReader(open(f'{RAW}/afdc/st_CA.csv',encoding='utf-8')):
        if x['Access Code']!='public' or x['Status Code']!='E': continue
        acc=x['Access Days Time'] or ''
        if EXC.search(acc): continue
        if not tesla_driver and re.search(r'teslas? only',acc,re.I): continue
        if strict and re.search(r'(guest|client|customer|patron|tesla)',acc,re.I): continue
        if no_tesla and x['EV Network'] in ('Tesla','Tesla Destination'): continue
        try: lo=float(x['Longitude']);la=float(x['Latitude'])
        except: continue
        k=(round(lo*60),round(la*90));c=cl.setdefault(k,[lo,la,0]);c[2]+=int(x['EV DC Fast Count'] or 0)
    return list(cl.values())
def build(chg):
    co=list(coords);Ee=list(E);ids=[]
    for lo,la,dc in chg:
        j,d=near(lo,la)
        if d>10: continue
        nid=len(co);co.append((lo,la));Ee.append((nid,j,max(d*1.3,0.05),'access'));ids.append(nid)
    co=np.array(co);u=np.array([e[0] for e in Ee]);v=np.array([e[1] for e in Ee]);L=np.array([e[2] for e in Ee]);k=np.array([e[3] for e in Ee])
    mid=(co[u]+co[v])/2
    return co,u,v,L,k,mid,ids
origin,_=near(-123.1207,49.2827)
RANGES=[200,300,400,500]
cx=lambda co:(np.floor(np.radians(co[:,0])*np.cos(np.radians(co[:,1]))*R/10).astype(np.int64)*100000+np.floor(np.radians(co[:,1])*R/10).astype(np.int64))
def solve(co,u,v,L,k,mid,ids,season,fun):
    t=SEASON[season](mid[:,0],mid[:,1]);f=FUN[fun](t)
    w=np.where(k=='ferry',1e-6,L/f);n=len(co)
    A=sp.coo_matrix((np.r_[w,w],(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
    S=np.array([origin]+ids);CC=np.empty((len(S),len(S)),np.float32)
    for a in range(0,len(S),96):
        CC[a:a+96]=dijkstra(A,directed=False,indices=S[a:a+96],limit=max(RANGES))[:,S]
    road=np.isin(k,['road','unpaved','link']);isroad=np.zeros(n,bool);isroad[u[road]]=True;isroad[v[road]]=True
    cell=cx(co);out={};best=np.full(len(u),9,np.int8)
    for ri,Rg in enumerate(RANGES):
        act=breadth_first_order(sp.csr_matrix(CC<=Rg),0,directed=True,return_predecessors=False)
        D=dijkstra(A,directed=False,indices=S[act],limit=Rg,min_only=True)
        du,dv=D[u],D[v]
        part=np.minimum(L,np.maximum(0,(Rg-du))*f+np.maximum(0,(Rg-dv))*f);part[~np.isfinite(part)]=0  # convert energy budget back to km
        reach_e=road&(np.isfinite(du)|np.isfinite(dv))
        best[(best==9)&reach_e]=ri
        out[Rg]={'road_km':round(float(part[road].sum())),'area_km2':int(len(set(cell[np.isfinite(D)&isroad]))*100),'chargers_used':int(len(act)-1),'D':D}
    return out,best,t
if __name__=='__main__':
    co,u,v,L,k,mid,ids=build(chargers())
    print('chargers attached',len(ids))
    res={};labels={}
    PL={'Victoria':(-123.37,48.43),'Kelowna':(-119.50,49.89),'Prince George':(-122.75,53.92),'Prince Rupert':(-130.32,54.31),'Calgary':(-114.07,51.05),'Edmonton':(-113.49,53.55),'Regina':(-104.62,50.45),'Winnipeg':(-97.14,49.90),'Thunder Bay':(-89.25,48.38),'Toronto':(-79.38,43.65),'Montreal':(-73.57,45.50),'Halifax':(-63.57,44.65),"St. John's":(-52.71,47.56),'Whitehorse':(-135.06,60.72),'Dawson City':(-139.43,64.06),'Yellowknife':(-114.37,62.45),'Inuvik':(-133.72,68.36),'Goose Bay':(-60.42,53.30)}
    rn=np.unique(np.r_[u[np.isin(k,['road','unpaved'])],v[np.isin(k,['road','unpaved'])]])
    pid={p:int(rn[np.argmin((co[rn,0]-lo)**2+(co[rn,1]-la)**2)]) for p,(lo,la) in PL.items()}
    for s in ('summer','shoulder','winter'):
        t0=time.time();out,best,t=solve(co,u,v,L,k,mid,ids,s,'central');labels[s]=best
        res[s]={Rg:{kk:vv for kk,vv in o.items() if kk!='D'} for Rg,o in out.items()}
        reach={Rg:[p for p,j in pid.items() if np.isfinite(o['D'][j])] for Rg,o in out.items()}
        res[s]['places']=reach
        tt=t[np.isin(k,['road','unpaved'])]
        print(s,'s',round(time.time()-t0),'road T: median',round(float(np.median(tt)),1),'p10',round(float(np.percentile(tt,10)),1),'p90',round(float(np.percentile(tt,90)),1))
        for Rg in RANGES: print('  ',Rg,res[s][Rg],'| reach:',', '.join(reach[Rg]))
    json.dump(res,open(f'{WORK}/seasonal_res.json','w'))
    np.savez_compressed(f'{WORK}/seasonal_labels.npz',u=u,v=v,k=k,co=co,summer=labels['summer'],shoulder=labels['shoulder'],winter=labels['winter'],ids=np.array(ids))
