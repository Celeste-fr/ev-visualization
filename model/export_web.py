# Export reachability labels as a compact JSON for the Leaflet map.
import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
# Output: site/data/reach.json = {"q":1e-3 deg quantum, "lines":[[label3, [dx,dy,...]]...]}
# label3: 3 chars (summer, shoulder, winter); '0'..'3' = 200/300/400/500 band, '9' = not reached.
import numpy as np,json,collections,sys
from pyproj import Transformer
tf=Transformer.from_crs(4326,3978,always_xy=True)
SCOPE=_os.environ.get('EV_SCOPE','ca')  # ca | us | na
TOL=float(sys.argv[1]) if len(sys.argv)>1 else 0.3  # km, in EPSG:3978
Z=np.load(f'{WORK}/seasonal_labels_{SCOPE}.npz',allow_pickle=True)
co=Z['co'];X,Y=tf.transform(co[:,0],co[:,1]);co=np.c_[X,Y]/1000.0;u=Z['u'];v=Z['v'];k=Z['k']
road=np.isin(k,['road','unpaved','link'])
lab=np.char.add(np.char.add(Z['summer'].astype(str),Z['shoulder'].astype(str)),Z['winter'].astype(str))
U=u[road];V=v[road];LB=lab[road]
adj=collections.defaultdict(list)
for i,(a,b) in enumerate(zip(U,V)):
    adj[a].append(i);adj[b].append(i)
used=np.zeros(len(U),bool)
def other(i,n): return V[i] if U[i]==n else U[i]
def is_pass(n,lb):  # degree-2 node joining two edges with the same label
    e=adj[n];return len(e)==2 and LB[e[0]]==LB[e[1]]
chains=[]
for i in range(len(U)):
    if used[i]: continue
    used[i]=True;lb=LB[i];path=[U[i],V[i]]
    for end in (1,0):
        while True:
            n=path[-1] if end else path[0]
            if not is_pass(n,lb): break
            nx=[e for e in adj[n] if not used[e]]
            if not nx: break
            e=nx[0];used[e]=True;m=other(e,n)
            if end: path.append(m)
            else: path.insert(0,m)
    chains.append((lb,path))
def dp(P,tol):
    if len(P)<3: return P
    keep=np.zeros(len(P),bool);keep[0]=keep[-1]=True;st=[(0,len(P)-1)]
    Q=P
    while st:
        a,b=st.pop()
        if b<=a+1: continue
        A=Q[a];B=Q[b];AB=B-A;L=np.hypot(*AB)
        seg=Q[a+1:b]-A
        d=np.abs(AB[0]*seg[:,1]-AB[1]*seg[:,0])/L if L>0 else np.hypot(seg[:,0],seg[:,1])
        j=int(np.argmax(d))
        if d[j]>tol: m=a+1+j;keep[m]=True;st+=[(a,m),(m,b)]
    return P[keep]
out=[];npts=0
for lb,path in chains:
    P=dp(co[np.array(path)],TOL)
    q=np.round(P*10).astype(np.int64)  # 0.1 km quantum
    d=np.r_[q[:1],np.diff(q,axis=0)].ravel().tolist()
    # drop chains that collapse to a single point after quantization
    if len(q)>1 and not np.all(q==q[0]): out.append([lb,d]);npts+=len(q)
json.dump({'q':0.1,'crs':'EPSG:3978 km, [x,y] deltas','note':'label chars: summer,shoulder,winter; 0-3 = 200/300/400/500 km band; 9 = not reached with 500 km','lines':out},open(f'{SITE}/data/reach_{SCOPE}.json','w'),separators=(',',':'))
print('chains',len(chains),'kept',len(out),'points',npts)
# chargers used in the model, [y,x] km for Leaflet CRS.Simple
ids=Z['ids'];json.dump(np.round(co[ids][:,::-1],1).tolist(),open(f'{SITE}/data/chargers_{SCOPE}.json','w'),separators=(',',':'))
print('chargers',len(ids))
