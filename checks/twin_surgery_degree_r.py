import numpy as np, networkx as nx
from scipy.optimize import least_squares
from robust import hasP
rng=np.random.default_rng(0)
def twin_surgery(G,A,u,v,tries=200):
    nodes=list(G.nodes()); ix={x:i for i,x in enumerate(nodes)}
    N=sorted(G[u]); r=len(N); iu,iv=ix[u],ix[v]; iN=[ix[x] for x in N]
    H=[i for i in range(len(nodes)) if i not in (iu,iv)]
    X=np.linalg.inv(A); XN=X[np.ix_(iN,iN)]
    du,dv=A[iu,iu],A[iv,iv]
    if abs(du)<1e-9 or abs(dv)<1e-9: return None
    mu=A[iu,iN]; mv=A[iv,iN]
    W0=np.outer(mu,mu)/du+np.outer(mv,mv)/dv
    iu_=np.triu_indices(r,1)
    def F(z):
        C=z[:2*r].reshape(2,r); P=np.array([[z[2*r],z[2*r+1]],[z[2*r+1],z[2*r+2]]])
        try: Pi=np.linalg.inv(P)
        except: return np.ones(len(iu_[0])+2)*1e3
        W=C.T@Pi@C; K=Pi+Pi@C@XN@C.T@Pi
        return np.concatenate([(W-W0)[iu_],[K[0,0],K[1,1]]])
    best=None
    for t in range(tries):
        z0=rng.normal(size=2*r+3)*2
        res=least_squares(F,z0,xtol=1e-15,ftol=1e-15,gtol=1e-15)
        if np.max(abs(res.fun))<1e-10:
            z=res.x; C=z[:2*r].reshape(2,r); s=z[2*r+1]
            P=np.array([[z[2*r],s],[s,z[2*r+2]]])
            if abs(s)>1e-3*np.max(abs(P)) and np.min(abs(C))>1e-3*np.max(abs(C)) and abs(np.linalg.det(P))>1e-6*np.max(abs(P))**2:
                best=(C,P); break
    if best is None: return None
    C,P=best
    Ap=A.copy()
    Ap[np.ix_(iN,iN)]=A[np.ix_(iN,iN)]-W0+C.T@np.linalg.inv(P)@C
    Ap[iu,:]=0; Ap[:,iu]=0; Ap[iv,:]=0; Ap[:,iv]=0
    for c,i in enumerate(iN):
        Ap[iu,i]=Ap[i,iu]=C[0,c]; Ap[iv,i]=Ap[i,iv]=C[1,c]
    Ap[iu,iu]=P[0,0]; Ap[iv,iv]=P[1,1]; Ap[iu,iv]=Ap[iv,iu]=P[0,1]
    return Ap
if __name__=="__main__":
    for g in ['Ms\\r_?`?Oa?F?M?M?']:
        G=nx.from_graph6_bytes(g.encode()); nodes=list(G.nodes())
        A=hasP(G,30); u,v=4,5
        Ap=twin_surgery(G,A,u,v)
        if Ap is None: print("no solution"); continue
        Xp=np.linalg.inv(Ap)
        pat=lambda B:{frozenset((nodes[i],nodes[j])) for i in range(len(B)) for j in range(i+1,len(B)) if abs(B[i,j])>1e-10}
        print("diag rel:",np.max(abs(np.diag(Xp)))/np.max(abs(Xp)), "pattern G+uv:", pat(Ap)=={frozenset(e) for e in G.edges()}|{frozenset((u,v))})
