import networkx as nx, numpy as np, sys
from robust import hasP
from collections import Counter
def ug(G,A):
    nodes=list(G.nodes()); ix={x:i for i,x in enumerate(nodes)}; X=np.linalg.inv(A); sc=np.abs(A).max()
    for u in G:
        if abs(A[ix[u],ix[u]])<1e-7*sc: continue
        N=sorted(G[u]); H=nx.Graph(); H.add_nodes_from(N)
        H.add_edges_from((a,b) for i,a in enumerate(N) for b in N[i+1:] if not G.has_edge(a,b))
        if H.number_of_edges()==0: continue
        w={a:A[ix[u],ix[a]]*X[ix[u],ix[a]] for a in N}
        ok=True; good=False
        for C in nx.connected_components(H):
            K=H.subgraph(C); e=K.number_of_edges(); v=K.number_of_nodes()
            if e>v or (e==v and nx.is_bipartite(K)): ok=False; break
            if e==v-1:
                col=nx.bipartite.color(K); s=sum((1 if col[a]==0 else -1)*w[a] for a in C)
                if abs(s)>1e-7: good=True
        if ok and good: return (u,sorted(H.edges()))
    return None
if __name__=='__main__':
    st=Counter(); unc=[]
    for f in sys.argv[1:]:
        for g in open(f).read().split():
            G=nx.from_graph6_bytes(g.encode()); r=None
            for _ in range(5):
                A=hasP(G,8)
                if A is not None:
                    r=ug(G,A)
                    if r: break
            st[(f,r is not None)]+=1
            if r is None: unc.append(g)
    print(st); open('ug_uncovered.txt','w').write('\n'.join(unc)+'\n')
