import numpy as np, networkx as nx, itertools
def twin3_surgery(G,A,u,v):
    """closed-form degree-3 twin surgery; returns witness for G+uv or None (with reason)"""
    nodes=list(G.nodes()); ix={x:i for i,x in enumerate(nodes)}
    N=sorted(G[u]); assert len(N)==3 and set(G[v])==set(N)
    iu,iv=ix[u],ix[v]; iN=[ix[x] for x in N]
    X=np.linalg.inv(A); XN=X[np.ix_(iN,iN)]
    du,dv=A[iu,iu],A[iv,iv]
    if min(abs(du),abs(dv))<1e-10: return None,"d=0"
    if abs(np.linalg.det(XN))<1e-12: return None,"X_N singular"
    mu,mv=A[iu,iN],A[iv,iN]; W0=np.outer(mu,mu)/du+np.outer(mv,mv)/dv
    B=W0+np.linalg.inv(XN)
    b12,b13,b23=B[0,1],B[0,2],B[1,2]
    if min(abs(b12),abs(b13),abs(b23))<1e-12: return None,"B degenerate"
    c=np.sign(b12*b13*b23)
    p=np.array([np.sqrt(c*b12*b13/b23),np.sqrt(c*b12*b23/b13),np.sqrt(c*b13*b23/b12)])
    # fix signs so that p_i p_j has the sign of c*B_ij
    for sg in itertools.product([1,-1],repeat=3):
        q=p*np.array(sg)
        if all(np.sign(q[i]*q[j])==np.sign(c*B[i,j]) for i,j in [(0,1),(0,2),(1,2)]): p=q; break
    n=XN@p
    # basis of U = n-perp, generic rotation inside U
    Q_,_=np.linalg.qr(np.column_stack([n,np.random.default_rng(3).normal(size=(3,2))]))
    U=Q_[:,1:3].T  # 2x3 rows span n-perp
    R=np.array([[1.0,0.37],[-0.21,1.0]]); Y=R@U
    Qm=-Y@XN@Y.T            # = [[q1,sigma],[sigma,q2]]
    P=np.linalg.inv(Qm); C=P@Y
    if abs(Qm[0,1])<1e-12 or np.min(abs(C))<1e-12: return None,"sigma=0 or zero entry"
    W=C.T@np.linalg.inv(P)@C
    Ap=A.copy()
    Ap[np.ix_(iN,iN)]=A[np.ix_(iN,iN)]-W0+W
    for i in (iu,iv): Ap[i,:]=0; Ap[:,i]=0
    for k,i in enumerate(iN):
        Ap[iu,i]=Ap[i,iu]=C[0,k]; Ap[iv,i]=Ap[i,iv]=C[1,k]
    Ap[iu,iu],Ap[iv,iv]=P[0,0],P[1,1]; Ap[iu,iv]=Ap[iv,iu]=P[0,1]
    return Ap,"ok"
if __name__=="__main__":
    from robust import hasP
    from collections import Counter
    c=Counter()
    for l in open('rig3.txt'):
        g=l.split()[-1]; G=nx.from_graph6_bytes(g.encode()); nodes=list(G.nodes())
        A=hasP(G,20)
        if A is None: continue
        tw=[(u,v) for u,v in nx.non_edges(G) if set(G[u])==set(G[v]) and G.degree(u)==3]
        if not tw: c['no deg3 twins']+=1; continue
        Ap,why=twin3_surgery(G,A,*tw[0])
        if Ap is None: c[why]+=1; continue
        Xp=np.linalg.inv(Ap); u,v=tw[0]
        pat=lambda B:{frozenset((nodes[i],nodes[j])) for i in range(len(B)) for j in range(i+1,len(B)) if abs(B[i,j])>1e-10}
        ok=np.max(abs(np.diag(Xp)))/np.max(abs(Xp))<1e-10 and pat(Ap)=={frozenset(e) for e in G.edges()}|{frozenset((u,v))}
        c['verified' if ok else 'FAILED check']+=1
    print(c)
