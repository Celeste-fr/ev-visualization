import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import pickle,numpy as np,math,csv,json,re,time,collections,tifffile,netCDF4,warnings
import scipy.sparse as sp,sys
sys.path.insert(0,M)
from places import places,ORIGIN,CSVS
from scipy.sparse.csgraph import minimum_spanning_tree
SCOPE=_os.environ.get('EV_SCOPE','ca')  # ca | us | na, see places.py
PL=places(SCOPE)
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
G=pickle.load(open(f'{WORK}/graph_{SCOPE}.pkl','rb'));coords=list(G['coords']);E=list(G['edges'])
C=np.array(coords);xy=np.c_[np.radians(C[:,0])*np.cos(np.radians(C[:,1]))*R,np.radians(C[:,1])*R];tr=cKDTree(xy)
def near(lo,la):
    d,j=tr.query([math.radians(lo)*math.cos(math.radians(la))*R,math.radians(la)*R]);return int(j),d
FER={'Tsawwassen-Swartz Bay':((-123.132,49.006),(-123.410,48.689)),'Horseshoe Bay-Departure Bay':((-123.272,49.375),(-123.955,49.193)),'Horseshoe Bay-Langdale':((-123.272,49.375),(-123.471,49.434)),'Earls Cove-Saltery Bay':((-124.007,49.752),(-124.175,49.776)),'Prince Rupert-Skidegate':((-130.32,54.31),(-132.07,53.24)),'North Sydney-Port aux Basques':((-60.25,46.21),(-59.13,47.57)),'Souris-Cap-aux-Meules':((-62.25,46.35),(-61.86,47.38)),'Kingston-Wolfe Island':((-76.48,44.23),(-76.43,44.20))}
for nm,(a,b) in (FER.items() if SCOPE in ('ca','na') else ()):
    ja,_=near(*a);jb,_=near(*b);E.append((ja,jb,hav(C[ja],C[jb]),'ferry'))
nroad=len(coords)
# ---------- chargers ----------
EXC=re.compile(r'(employee|staff|member)',re.I)
def chargers(strict=False,no_tesla=False,tesla_driver=False):
    cl={}
    rows=(x for fn in CSVS[SCOPE] for x in csv.DictReader(open(f'{RAW}/afdc/{fn}',encoding='utf-8')))
    for x in rows:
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
origin,_=near(*ORIGIN[SCOPE][1])
RANGES=[200,300,400,500]
cx=lambda co:(np.floor(np.radians(co[:,0])*np.cos(np.radians(co[:,1]))*R/10).astype(np.int64)*100000+np.floor(np.radians(co[:,1])*R/10).astype(np.int64))
def bottleneck(A,u,v,w,S):
    # For each terminal in S (S[0] = start), the smallest R such that it can be reached from the start by a chain of
    # terminals with every leg <= R (graph distance). Equals the minimax path value in the MST of the terminals'
    # metric closure. That MST is built exactly with Mehlhorn's method (1988): one multi-source Dijkstra assigns every
    # node its nearest terminal; each edge joining two Voronoi regions gives a candidate terminal-terminal edge
    # d(a)+w+d(b); an MST of those candidates is an MST of the metric closure. Replaces the dense |S|x|S| table.
    n=A.shape[0];T=len(S)
    d,_,src=dijkstra(A,directed=False,indices=S,min_only=True,return_predecessors=True)
    tid=np.full(n,-1,np.int64);tid[S]=np.arange(T)
    a=np.where(src[u]>=0,tid[np.maximum(src[u],0)],-1);b=np.where(src[v]>=0,tid[np.maximum(src[v],0)],-1)
    m=(a>=0)&(b>=0)&(a!=b);a,b=np.minimum(a[m],b[m]),np.maximum(a[m],b[m]);c=d[u[m]]+w[m]+d[v[m]]
    o=np.lexsort((c,b,a));a,b,c=a[o],b[o],c[o];first=np.r_[True,(a[1:]!=a[:-1])|(b[1:]!=b[:-1])]
    a,b,c=a[first],b[first],c[first]
    MT=minimum_spanning_tree(sp.coo_matrix((c+1e-9,(a,b)),shape=(T,T)).tocsr());MT=(MT+MT.T).tocsr()
    order,pred=breadth_first_order(MT,0,directed=False,return_predecessors=True)
    bott=np.full(T,np.inf);bott[0]=0.0
    for x in order[1:]: bott[x]=max(bott[pred[x]],MT[pred[x],x]-1e-9)
    return bott
def solve(co,u,v,L,k,mid,ids,season,fun):
    t=SEASON[season](mid[:,0],mid[:,1]);f=FUN[fun](t)
    w=np.where(k=='ferry',1e-6,L/f);n=len(co)
    A=sp.coo_matrix((np.r_[w,w],(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
    S=np.array([origin]+ids);bott=bottleneck(A,u,v,w,S)
    road=np.isin(k,['road','unpaved','link']);isroad=np.zeros(n,bool);isroad[u[road]]=True;isroad[v[road]]=True
    cell=cx(co);out={};best=np.full(len(u),9,np.int8)
    for ri,Rg in enumerate(RANGES):
        act=np.flatnonzero(bott<=Rg)  # chargers chained from the start with every leg <= Rg
        D=dijkstra(A,directed=False,indices=S[act],limit=Rg,min_only=True)
        du,dv=D[u],D[v]
        part=np.minimum(L,np.maximum(0,(Rg-du))*f+np.maximum(0,(Rg-dv))*f);part[~np.isfinite(part)]=0  # convert energy budget back to km
        reach_e=road&(np.isfinite(du)|np.isfinite(dv))
        best[(best==9)&reach_e]=ri
        out[Rg]={'road_km':round(float(part[road].sum())),'area_km2':int(len(set(cell[np.isfinite(D)&isroad]))*100),'chargers_used':int(len(act)-1),'D':D}
    return out,best,t,bott
if __name__=='__main__':
    co,u,v,L,k,mid,ids=build(chargers())
    print('chargers attached',len(ids))
    res={};labels={}
    rn=np.unique(np.r_[u[np.isin(k,['road','unpaved'])],v[np.isin(k,['road','unpaved'])]])
    pid={p:int(rn[np.argmin((co[rn,0]-lo)**2+(co[rn,1]-la)**2)]) for p,(lo,la) in PL.items()}
    for s in ('summer','shoulder','winter'):
        t0=time.time();out,best,t,_=solve(co,u,v,L,k,mid,ids,s,'central');labels[s]=best
        res[s]={Rg:{kk:vv for kk,vv in o.items() if kk!='D'} for Rg,o in out.items()}
        reach={Rg:[p for p,j in pid.items() if np.isfinite(o['D'][j])] for Rg,o in out.items()}
        res[s]['places']=reach
        tt=t[np.isin(k,['road','unpaved'])]
        print(s,'s',round(time.time()-t0),'road T: median',round(float(np.median(tt)),1),'p10',round(float(np.percentile(tt,10)),1),'p90',round(float(np.percentile(tt,90)),1))
        for Rg in RANGES: print('  ',Rg,res[s][Rg],'| reach:',', '.join(reach[Rg]))
    json.dump(res,open(f'{WORK}/seasonal_res_{SCOPE}.json','w'))
    np.savez_compressed(f'{WORK}/seasonal_labels_{SCOPE}.npz',u=u,v=v,k=k,co=co,summer=labels['summer'],shoulder=labels['shoulder'],winter=labels['winter'],ids=np.array(ids))
