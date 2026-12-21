import networkx as nx, numpy as np, random
from robust import hasP
from weak1 import strength
from collections import Counter
random.seed(2); rng=np.random.default_rng(2); st=Counter()
for it in range(400):
    m=random.randint(4,9); C=nx.gnp_random_graph(m,random.uniform(0.3,0.7),seed=random.randrange(10**9))
    if not nx.is_connected(C): continue
    M=hasP(C,5)
    if M is None or strength(C,M)<1e-6: continue
    c=random.choice(list(C.nodes())); Nc=list(C[c])
    if len(Nc)<2: continue
    random.shuffle(Nc); k=random.randint(1,len(Nc)-1); Na=Nc[:k]  # a-side; b keeps the rest (b = c)
    abE=random.random()<0.5
    # build G: vertices of C (b=c), a=m, v=m+1
    a=m; v=m+1; b=c
    G=C.copy(); 
    for x in Na: G.remove_edge(b,x); G.add_edge(a,x)
    G.add_edges_from([(v,a),(v,b)]);
    if abE: G.add_edge(a,b)
    n=m+2; Y=np.linalg.inv(M)
    kap=rng.normal(); u=rng.normal(); t=kap*u
    A=np.zeros((n,n)); A[:m,:m]=M
    al=np.zeros(m)
    for x in Na: al[x]=-M[b,x]/kap; A[b,x]=A[x,b]=0
    ab=rng.normal() if abE else 0.0
    al_full=al.copy(); al_full[b]=ab
    D=1+2*kap*(Y@al_full)[b]; Aaa=al_full@Y@al_full/D
    A[b,b]=M[b,b]-Aaa*kap**2+2*kap*ab
    A[a,a]=Aaa; A[a,:m]=A[:m,a]=al_full; A[a,v]=A[v,a]=u; A[b,v]=A[v,b]=t; A[v,v]=0
    try: X=np.linalg.inv(A)
    except Exception: st["sing"]+=1; continue
    hol=np.max(abs(np.diag(X)))/np.max(abs(X))
    patt=all((abs(A[i,j])>1e-12)==G.has_edge(i,j) for i in range(n) for j in range(n) if i!=j)
    if hol>1e-8 or not patt: st['construct fail']+=1; continue
    if not np.all(np.isfinite(X)) or np.linalg.cond(A)>1e10: st['illcond']+=1; continue
    sres='strong' if strength(G,A)>1e-7 else 'NOT strong'
    if sres!='strong':
        from rhoz import certs
        Xc,Nn=certs(G,A,list(G.nodes()))
        y=Nn[:,0]; y=y/abs(y).max()
        print("fail: y_v %.3g y_a %.3g  Xav^2-k^2Xbv^2 %.3g  D %.3g  |Na| %d"%(y[v],y[a],X[a,v]**2-kap**2*X[b,v]**2,D,len(Na)), "corank",Nn.shape[1])
    st[("abE" if abE else "abN",sres)]+=1
print(st)
