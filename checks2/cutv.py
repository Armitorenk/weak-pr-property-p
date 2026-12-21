# verify cut-vertex gluing: G[Q] witness N, G1=G-Q witness M1 -> G witness
import networkx as nx, numpy as np, random
from robust import hasP
random.seed(3); rng=np.random.default_rng(3); ok=0; tot=0
for it in range(400):
    n1=random.randint(3,7); n2=random.randint(2,6)
    G1=nx.gnp_random_graph(n1,0.6,seed=random.randrange(10**9)); Q=nx.gnp_random_graph(n2,0.6,seed=random.randrange(10**9))
    if not nx.is_connected(G1) or not nx.is_connected(Q): continue
    M1=hasP(G1,5); N=hasP(Q,5)
    if M1 is None or N is None: continue
    x=0; n=n1+n2; A=np.zeros((n,n)); A[:n1,:n1]=M1; A[n1:,n1:]=N
    b=np.zeros(n2); idx=random.sample(range(n2),random.randint(1,n2)); b[idx]=rng.normal(size=len(idx))
    A[n1:,x]=A[x,n1:]=b; A[x,x]=M1[x,x]+b@np.linalg.inv(N)@b
    X=np.linalg.inv(A); tot+=1; ok+= np.max(abs(np.diag(X)))<1e-8*np.max(abs(X))
print(ok,tot)
