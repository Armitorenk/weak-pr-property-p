import numpy as np, networkx as nx
from scipy.optimize import least_squares
def f(y,XN): return -np.outer(y,y)/(y@XN@y)
def class_surgery(G,A,T,u,v,seed=0):
    """re-attach the whole twin class T (common neighbourhood N) with one new edge uv."""
    rng=np.random.default_rng(seed)
    nodes=list(G.nodes()); ix={x:i for i,x in enumerate(nodes)}
    N=sorted(G[T[0]]); r=len(N); k=len(T); iN=[ix[x] for x in N]; iT=[ix[w] for w in T]
    X=np.linalg.inv(A); XN=X[np.ix_(iN,iN)]
    d=np.array([A[i,i] for i in iT]); M=np.array([A[i,iN] for i in iT])
    if np.min(abs(d))<1e-10: return None,"some twin has d=0"
    Y0=M/d[:,None]; W0=sum(f(y,XN) for y in Y0)
    tri=np.triu_indices(r,1); ku,kv=T.index(u),T.index(v)
    def F(z):
        Y=z.reshape(k,r)
        W=sum(f(y,XN) for y in Y)
        g=Y[ku]@XN@Y[kv]/np.linalg.norm(Y[ku])/np.linalg.norm(Y[kv])
        nrm=[np.linalg.norm(y)-1 for y in Y]
        return np.concatenate([(W-W0)[tri],[g*10],nrm])
    best=None
    for t in range(60):
        z0=(Y0/np.linalg.norm(Y0,axis=1)[:,None]).ravel()+rng.normal(size=k*r)*(0.0 if t==0 else 0.3)
        res=least_squares(F,z0,xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=5000)
        if np.max(abs(res.fun))<1e-11: best=res.x.reshape(k,r); break
    if best is None: return None,"no fibre point with b_u X b_v = 0"
    B=best
    Yp=np.array([B[ku]+B[kv],B[ku]-B[kv]])
    Qp=-Yp@XN@Yp.T; Pp=np.linalg.inv(Qp); Cp=Pp@Yp
    Ap=A.copy(); Wn=Cp.T@Qp@Cp
    rows={}
    rows[u]=Cp[0]; rows[v]=Cp[1]
    diagP={}
    for j,w in enumerate(T):
        if w in (u,v): continue
        q=-B[j]@XN@B[j]; P=1/q; rows[w]=P*B[j]; diagP[w]=P; Wn=Wn+np.outer(rows[w],rows[w])/P
    Ap[np.ix_(iN,iN)]=A[np.ix_(iN,iN)]-W0+Wn
    for w in T:
        i=ix[w]; Ap[i,:]=0; Ap[:,i]=0
        for c,j in enumerate(iN): Ap[i,j]=Ap[j,i]=rows[w][c]
    for w,P in diagP.items(): Ap[ix[w],ix[w]]=P
    iu,iv=ix[u],ix[v]
    Ap[iu,iu],Ap[iv,iv]=Pp[0,0],Pp[1,1]; Ap[iu,iv]=Ap[iv,iu]=Pp[0,1]
    return Ap,"ok"
if __name__=="__main__":
    import sys
    from robust import hasP
    for g in sys.argv[1:]:
        G=nx.from_graph6_bytes(g.encode()); nodes=list(G.nodes())
        cls={}
        for w in G: cls.setdefault(frozenset(G[w]),[]).append(w)
        T=max(cls.values(),key=len); u,v=T[0],T[1]
        A=hasP(G,30)
        Ap,why=class_surgery(G,A,T,u,v)
        if Ap is None: print(g,why); continue
        Xp=np.linalg.inv(Ap)
        pat=lambda B:{frozenset((nodes[i],nodes[j])) for i in range(len(B)) for j in range(i+1,len(B)) if abs(B[i,j])>1e-9}
        print(g[:12],"r=",len(G[u]),"k=",len(T),"diag rel:",np.max(abs(np.diag(Xp)))/np.max(abs(Xp)),"pattern G+uv:",pat(Ap)=={frozenset(e) for e in G.edges()}|{frozenset((u,v))},"min|edge|",min(abs(Ap[i,j]) for i in range(len(Ap)) for j in range(i) if abs(Ap[i,j])>1e-9))
