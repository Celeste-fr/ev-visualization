import os as _os
M=_os.path.dirname(_os.path.abspath(__file__))  # model/
SITE=_os.path.dirname(M)  # repo root = published site
RAW=_os.environ.get('EV_RAW','/data/ev-visualization/raw')    # downloads (see fetch_data.sh)
WORK=_os.environ.get('EV_WORK','/data/ev-visualization/work') # intermediate outputs
_os.makedirs(WORK,exist_ok=True)
import sys,json;sys.argv=['x']
exec(open(f'{M}/seasonal.py').read().split("if __name__=='__main__':")[0])
# Critical range per place: the smallest mild-weather range R at which the place becomes reachable
# (= the longest unavoidable leg, in temperature-weighted km, on the best charger-to-charger route).
# Uses bottleneck() from seasonal.py (exact MST of the chargers' metric closure, Mehlhorn 1988).
co,u,v,L,k,mid,ids=build(chargers())
rn=np.unique(np.r_[u[np.isin(k,['road','unpaved'])],v[np.isin(k,['road','unpaved'])]])
pid={p:int(rn[np.argmin((co[rn,0]-lo)**2+(co[rn,1]-la)**2)]) for p,(lo,la) in PL.items()}
OUT={}
LIM=900  # legs longer than this count as impossible, as before
S=np.array([origin]+list(ids));P=np.array(list(pid.values()))
for fn,seas in (('central',('summer','shoulder','winter')),('low',('winter',)),('high',('winter',)),('central_v1',('winter',))):
    for s in seas:
        t=SEASON[s](mid[:,0],mid[:,1]);f=FUN[fn](t)
        w=np.where(k=='ferry',1e-6,L/f);n=len(co)
        A=sp.coo_matrix((np.r_[w,w],(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
        bott=bottleneck(A,u,v,w,S);bott[bott>LIM]=np.inf
        res={}
        for a in range(0,len(P),8):
            CP=dijkstra(A,directed=False,indices=P[a:a+8],limit=LIM)[:,S]   # place -> every charger (undirected)
            for j,p in enumerate(list(pid)[a:a+8]):
                c=np.min(np.maximum(bott,CP[j]));res[p]=round(float(c),1) if np.isfinite(c) else None
        OUT[f'{fn}_{s}']=res;print(fn,s,res,flush=True)
json.dump(OUT,open(f'{WORK}/critical_{SCOPE}.json','w'),indent=0)
