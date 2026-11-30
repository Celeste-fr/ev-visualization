import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import shapefile,numpy as np,collections,math,pickle
# EV_SCOPE: ca = Canada only, us = United States only, na = both (border crossings allowed)
SCOPE=_os.environ.get('EV_SCOPE','ca')
COUNTRIES={'ca':('Canada',),'us':('United States',),'na':('Canada','United States')}[SCOPE]
US_FERRY_MAX=30.0  # km; longer US ferries (Alaska Marine Highway, Lake Michigan, Isle Royale, passenger-only) would act as free shortcuts
from scipy.spatial import cKDTree
r=shapefile.Reader(f'{RAW}/naturalearth/ne_10m_roads_north_america/ne_10m_roads_north_america')
fn=[f[0] for f in r.fields[1:]]
R=6371.0088
def hav(a,b):
    lo1,la1=map(math.radians,a);lo2,la2=map(math.radians,b)
    return 2*R*math.asin(math.sqrt(math.sin((la2-la1)/2)**2+math.cos(la1)*math.cos(la2)*math.sin((lo2-lo1)/2)**2))
Q=2000  # 0.0005 deg grid
key=lambda p:(round(p[0]*Q),round(p[1]*Q))
nid={};coords=[];edges=[]  # (u,v,len_km,kind)
def node(p):
    k=key(p)
    if k not in nid: nid[k]=len(coords);coords.append((k[0]/Q,k[1]/Q))
    return nid[k]
kinds=collections.Counter();ends=[]
for sr in r.iterShapeRecords():
    rec=dict(zip(fn,sr.record))
    if rec['country'] not in COUNTRIES: continue
    t=rec['type']
    if t in ('Winter','Trail') or rec['class'] in ('Closed','U/C'): continue
    if max(q[1] for q in sr.shape.points)<24.0: continue  # Hawaii and Puerto Rico: no road link to the mainland (Florida Keys start at 24.5 N)
    if t=='Ferry' and rec['country']=='United States':
        P=sr.shape.points
        if sum(hav(a,b) for a,b in zip(P,P[1:]))>US_FERRY_MAX: continue
    kind='ferry' if t=='Ferry' else ('unpaved' if t=='Unpaved' else 'road')
    pts=sr.shape.points; parts=list(sr.shape.parts)+[len(pts)]
    for a,b in zip(parts[:-1],parts[1:]):
        seg=pts[a:b]
        if len(seg)<2: continue
        prev=node(seg[0]); ends.append(prev)
        for p in seg[1:]:
            cur=node(p)
            if cur!=prev:
                L=hav(coords[prev],coords[cur]); edges.append((prev,cur,L,kind)); kinds[kind]+=L
            prev=cur
        ends.append(prev)
print('nodes',len(coords),'edges',len(edges),{k:round(v) for k,v in kinds.items()})
# gap closure: connect dangling endpoints (degree1) to nearest other node within 1.5 km not already neighbour
deg=collections.Counter()
for u,v,_,_ in edges: deg[u]+=1;deg[v]+=1
C=np.array(coords)
xy=np.c_[np.radians(C[:,0])*np.cos(np.radians(C[:,1]))*R,np.radians(C[:,1])*R]
tree=cKDTree(xy)
nb=collections.defaultdict(set)
for u,v,_,_ in edges: nb[u].add(v);nb[v].add(u)
added=0
for u in set(ends):
    if deg[u]!=1: continue
    for d,j in zip(*tree.query(xy[u],k=8,distance_upper_bound=1.5)):
        if math.isinf(d) or j==u or j in nb[u]: continue
        # avoid connecting to own chain neighbour's neighbour: require j not within 2 hops
        if any(j in nb[w] for w in nb[u]): continue
        edges.append((u,j,hav(coords[u],coords[j]),'link'));nb[u].add(j);nb[j].add(u);added+=1;break
print('gap links added',added)
pickle.dump({'coords':coords,'edges':edges},open(f'{WORK}/graph_{SCOPE}.pkl','wb'))
# components
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
n=len(coords);E=np.array([(u,v) for u,v,_,_ in edges])
A=sp.coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(n,n))
nc,lab=connected_components(A,directed=False)
cnt=collections.Counter(lab)
L=collections.Counter()
for (u,v,l,k) in edges:
    if k!='ferry': L[lab[u]]+=l
top=L.most_common(8);print('components',nc,'top by road km',[(c,round(l)) for c,l in top])
van=np.argmin(((C[:,0]+123.12)**2+(C[:,1]-49.28)**2));print('vancouver node comp',lab[van],'road km in comp',round(L[lab[van]]),'of total',round(sum(L.values())))
for nm,(lo,la) in {'Victoria':(-123.37,48.43),'Whitehorse':(-135.06,60.72),'Inuvik':(-133.72,68.36),'Halifax':(-63.57,44.65),'St Johns':(-52.71,47.56),'Yellowknife':(-114.37,62.45),'Prince Rupert':(-130.32,54.31),'Montreal':(-73.57,45.50),'Thunder Bay':(-89.25,48.38)}.items():
    j=np.argmin(((C[:,0]-lo)**2+(C[:,1]-la)**2)); print(nm,'same comp' if lab[j]==lab[van] else f'comp {lab[j]} ({round(L[lab[j]])} km)', round(hav(coords[j],(lo,la)),1),'km off')
