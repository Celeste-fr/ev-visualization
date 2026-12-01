# Circle Growth Variation II (van Kreveld, van Oostrum & Snoeyink 1997, sec. 2.2):
# sort by importance (NE SCALERANK ascending, ties by POP_MAX descending); the position in that order
# (1 = least important ... n = most) replaces the importance value; then rank as in Variation I:
# ranked places get the circle of the most important one, unranked ones a circle with area ~ position;
# next = the place whose circle is covered last:  c_p = min_q d(p,q) / (Rmax - r_p),  r = sqrt(position).
import json,pickle,collections,numpy as np,shapefile
from scipy.spatial import cKDTree
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
r=shapefile.Reader('/data/ev-visualization/raw/naturalearth/ne_10m_populated_places/ne_10m_populated_places')
fn=[f[0] for f in r.fields[1:]]
P=[dict(zip(fn,x)) for x in r.iterRecords()]
P=[p for p in P if p['ADM0_A3'] in('CAN','USA') and p['LATITUDE']>=24]
G=pickle.load(open('/data/ev-visualization/work/graph_na.pkl','rb'));C=np.array(G['coords']);E=G['edges']
n=len(C);uv=[(a,b) for a,b,_,_ in E]
# the 8 named car ferries from seasonal.py join Vancouver Island, Newfoundland etc. to the network
FER=[((-123.132,49.006),(-123.410,48.689)),((-123.272,49.375),(-123.955,49.193)),((-123.272,49.375),(-123.471,49.434)),((-124.007,49.752),(-124.175,49.776)),((-130.32,54.31),(-132.07,53.24)),((-60.25,46.21),(-59.13,47.57)),((-62.25,46.35),(-61.86,47.38)),((-76.48,44.23),(-76.43,44.20))]
_t=cKDTree(C)
for a,b in FER: uv.append((int(_t.query(a)[1]),int(_t.query(b)[1])))
uv=np.array(uv)
nc,lab=connected_components(sp.coo_matrix((np.ones(len(uv)),(uv[:,0],uv[:,1])),shape=(n,n)),directed=False)
main=collections.Counter(lab).most_common(1)[0][0]
R=6371.0088
def xyz(lo,la):
    lo,la=np.radians(lo),np.radians(la);return np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]*R
mm=lab==main;tr=cKDTree(xyz(C[mm,0],C[mm,1]))
X=xyz(np.array([p['LONGITUDE'] for p in P]),np.array([p['LATITUDE'] for p in P]))
d,_=tr.query(X);keep=d<=10
print('NE places CA/US',len(P),'on main road network',keep.sum())
print('dropped e.g.:',', '.join(sorted(p['NAME'] for p,k in zip(P,keep) if not k and p['SCALERANK']<=4)))
P=[p for p,k in zip(P,keep) if k];X=X[keep]
order=sorted(range(len(P)),key=lambda i:(-P[i]['SCALERANK'],P[i]['POP_MAX']))  # least important first
pos=np.empty(len(P));pos[order]=np.arange(1,len(P)+1)
rr=np.sqrt(pos);Rmax=rr.max()
rank=[int(np.argmax(pos))];dmin=np.linalg.norm(X-X[rank[0]],axis=1);done=np.zeros(len(P),bool);done[rank[0]]=True
for _ in range(len(P)-1):
    key=np.where(done,-1,dmin/np.maximum(Rmax-rr,1e-9));j=int(np.argmax(key));rank.append(j);done[j]=True
    dmin=np.minimum(dmin,np.linalg.norm(X-X[j],axis=1))
out=[{'rank':i+1,'name':P[j]['NAME'],'adm0':P[j]['ADM0_A3'],'adm1':P[j]['ADM1NAME'],'lon':P[j]['LONGITUDE'],'lat':P[j]['LATITUDE'],
      'scalerank':P[j]['SCALERANK'],'pop':P[j]['POP_MAX'],'cap':P[j]['FEATURECLA']} for i,j in enumerate(rank)]
json.dump(out,open('/data/ev-visualization/work/places_cg2.json','w'),ensure_ascii=False)
print('scalerank counts in pool',sorted(collections.Counter(p['SCALERANK'] for p in P).items()))
for N in (30,60,100):
    s=out[:N];print(f'\n== top {N}: {sum(x["adm0"]=="USA" for x in s)} US, {sum(x["adm0"]=="CAN" for x in s)} Canada')
    print(', '.join(f'{x["name"]}' for x in s[(0 if N==30 else (30 if N==60 else 60)):N]))
