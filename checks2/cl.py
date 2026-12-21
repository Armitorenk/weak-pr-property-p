import networkx as nx, numpy as np, random, sys, time
from robust import hasP
from collections import Counter
def build(G,v,a,b,k,M,Cnodes,rng):
    # G' = G + a k (k in N_b \ N_a); M witness of C (b = merged c)
    ci={x:i for i,x in enumerate(Cnodes)}; Y=np.linalg.inv(M)
    nodes=list(G.nodes()); n=len(nodes); ix={x:i for i,x in enumerate(nodes)}
    Na=set(G[a])-{v}; Nb=set(G[b])-{v}
    kap=rng.normal(); u=rng.normal(); t=kap*u
    A=np.zeros((n,n))
    H=[x for x in nodes if x not in (v,a)]
    for x in H:
        for y in H:
            A[ix[x],ix[y]]=M[ci[x],ci[y]]
    alpha={}
    for x in Na: alpha[x]=-M[ci[b],ci[x]]/kap
    for x in Na: A[ix[b],ix[x]]=A[ix[x],ix[b]]=0
    ak=rng.normal(); alpha[k]=ak
    A[ix[b],ix[k]]=A[ix[k],ix[b]]=M[ci[b],ci[k]]+kap*ak
    al=np.zeros(len(Cnodes))
    for x,val in alpha.items(): al[ci[x]]=val
    D=1+2*kap*(Y@al)[ci[b]]; Aaa=al@Y@al/D
    A[ix[b],ix[b]]=M[ci[b],ci[b]]-Aaa*kap**2
    A[ix[a],ix[a]]=Aaa
    for x,val in alpha.items(): A[ix[a],ix[x]]=A[ix[x],ix[a]]=val
    A[ix[v],ix[a]]=A[ix[a],ix[v]]=u; A[ix[v],ix[b]]=A[ix[b],ix[v]]=t; A[ix[v],ix[v]]=0
    G2=G.copy(); G2.add_edge(a,k)
    X=np.linalg.inv(A)
    patt=all((abs(A[ix[x],ix[y]])>1e-9)==G2.has_edge(x,y) for x in nodes for y in nodes if x!=y)
    return np.max(abs(np.diag(X)))/np.max(abs(X)), patt
random.seed(1); rng=np.random.default_rng(1); st=Counter(); t0=time.time()
while time.time()-t0<200:
    n0=random.randint(5,10); G=nx.gnp_random_graph(n0,random.uniform(0.15,0.45),seed=random.randrange(10**9))
    if not nx.is_connected(G): continue
    pool=[e for e in nx.non_edges(G) if not (set(G[e[0]])&set(G[e[1]]))]
    if not pool: continue
    a,b=random.choice(pool); v=n0; G.add_edge(v,a); G.add_edge(v,b)
    if min(dict(G.degree()).values())<2: continue
    C=nx.contracted_nodes(nx.contracted_nodes(G,b,v,self_loops=False),b,a,self_loops=False)
    M=hasP(C,5)
    if M is None: continue
    Cn=list(C.nodes()); ci={x:i for i,x in enumerate(Cn)}; Y=np.linalg.inv(M)
    Nb=set(G[b])-{v}; Na=set(G[a])-{v}
    ks=[k for k in Nb if abs(Y[ci[b],ci[k]])>1e-6]
    if ks:
        r,p=build(G,v,a,b,ks[0],M,Cn,rng); st[('G+ak', r<1e-8, p)]+=1
    else:
        ks2=[k for k in Na if abs(Y[ci[b],ci[k]])>1e-6]
        st[('only Na side', bool(ks2))]+=1
print(st)
