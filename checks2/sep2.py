import networkx as nx, numpy as np, random
from robust import hasP
random.seed(5); ok=tot=0
def side(q):
    while True:
        H=nx.gnp_random_graph(q+2,0.6,seed=random.randrange(10**9))
        H.add_edge(0,1)  # x=0,y=1 virtual edge present
        if nx.is_connected(H.subgraph(range(2,q+2))) and nx.is_connected(H):
            W=hasP(H,5)
            if W is not None: return H,W
for it in range(150):
    k=random.randint(2,3); sides=[side(random.randint(1,4)) for _ in range(k)]
    xi=1.0; blocks=[]
    for H,W in sides:
        Y=np.linalg.inv(W); t=Y[0,1]/xi; W=W*t   # now inverse xy entry = xi
        blocks.append(W)
    n=2+sum(len(W)-2 for W in blocks); A=np.zeros((n,n)); off=2; wsum=0
    for W in blocks:
        q=len(W)-2; Ai=W[2:,2:]; B=W[2:,:2]
        A[off:off+q,off:off+q]=Ai; A[off:off+q,:2]=B; A[:2,off:off+q]=B.T
        A[:2,:2]+=W[:2,:2]; wsum+=W[0,1]*xi; off+=q
    A[0,1]-=(k-1)/xi; A[1,0]-=(k-1)/xi
    X=np.linalg.inv(A); tot+=1
    ok+= np.max(abs(np.diag(X)))<1e-8*np.max(abs(X)) and abs(X[0,1]-xi)<1e-8
    assert abs(A[0,1]*xi-(wsum-(k-1)))<1e-8
print(ok,tot)
