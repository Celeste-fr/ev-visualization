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
from scipy.sparse.csgraph import minimum_spanning_tree,breadth_first_order as bfo
PL={'Victoria':(-123.37,48.43),'Kelowna':(-119.50,49.89),'Prince George':(-122.75,53.92),'Prince Rupert':(-130.32,54.31),'Calgary':(-114.07,51.05),'Edmonton':(-113.49,53.55),'Regina':(-104.62,50.45),'Winnipeg':(-97.14,49.90),'Thunder Bay':(-89.25,48.38),'Toronto':(-79.38,43.65),'Montreal':(-73.57,45.50),'Halifax':(-63.57,44.65),"St. John's":(-52.71,47.56),'Whitehorse':(-135.06,60.72),'Dawson City':(-139.43,64.06),'Yellowknife':(-114.37,62.45),'Inuvik':(-133.72,68.36),'Goose Bay':(-60.42,53.30)}
co,u,v,L,k,mid,ids=build(chargers())
rn=np.unique(np.r_[u[np.isin(k,['road','unpaved'])],v[np.isin(k,['road','unpaved'])]])
pid={p:int(rn[np.argmin((co[rn,0]-lo)**2+(co[rn,1]-la)**2)]) for p,(lo,la) in PL.items()}
OUT={}
LIM=900
for fn,seas in (('central',('summer','shoulder','winter')),('low',('winter',)),('high',('winter',)),('central_v1',('winter',))):
    for s in seas:
        t=SEASON[s](mid[:,0],mid[:,1]);f=FUN[fn](t)
        w=np.where(k=='ferry',1e-6,L/f);n=len(co)
        A=sp.coo_matrix((np.r_[w,w],(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
        S=np.array([origin]+list(ids));P=np.array(list(pid.values()))
        CC=np.empty((len(S),len(S)),np.float32);CP=np.empty((len(S),len(P)),np.float32)
        for a in range(0,len(S),96):
            D=dijkstra(A,directed=False,indices=S[a:a+96],limit=LIM);CC[a:a+96]=D[:,S];CP[a:a+96]=D[:,P]
        G=np.where(np.isfinite(CC),CC,0);np.fill_diagonal(G,0);G=np.maximum(G,1e-4*(G>0))
        MT=minimum_spanning_tree(sp.csr_matrix(G));MT=(MT+MT.T).tocsr()
        order,pred=bfo(MT,0,directed=False,return_predecessors=True)
        bott=np.full(len(S),np.inf);bott[0]=0
        for x in order[1:]:
            bott[x]=max(bott[pred[x]],MT[pred[x],x])
        res={}
        for j,p in enumerate(pid):
            c=np.maximum(bott,CP[:,j]);res[p]=round(float(np.min(c)),1) if np.isfinite(np.min(c)) else None
        OUT[f'{fn}_{s}']=res;print(fn,s,res,flush=True)
json.dump(OUT,open(f'{WORK}/critical.json','w'),indent=0)
