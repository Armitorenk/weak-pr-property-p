import numpy as np, networkx as nx, sys
from collections import Counter
from robust import hasP
from vlib import book_within_one_edge
from thmS import S_applies
from thmE import E_applies
from twinclass import class_surgery
def tools(G):
    n=G.number_of_nodes()
    if book_within_one_edge(G): return "book"
    for u in G:
        if G.degree(u)==1 and G.degree(next(iter(G[u])))<n-1: return "pendant"
    cls={}
    for w in G: cls.setdefault(frozenset(G[w]),[]).append(w)
    for t in range(4):
        A=hasP(G,15)
        if A is None: continue
        nodes=list(G.nodes()); ix={x:i for i,x in enumerate(nodes)}; X=np.linalg.inv(A)
        for nb,T in cls.items():
            if len(T)>=2 and len(nb)==2:
                a,b=sorted(nb)
                return "T" if abs(X[ix[a],ix[b]])>1e-8*np.max(abs(X)) else "F(induction)"
        if S_applies(G,A): return "S"
        if E_applies(G,A): return "E"
        for nb,T in cls.items():
            if len(T)>=2 and len(nb)>=3:
                Ap,why=class_surgery(G,A,T,T[0],T[1])
                if Ap is not None: return "class surgery (numeric)"
    return "UNCOVERED"
if __name__=="__main__":
    c=Counter(); unc=[]
    for g in open(sys.argv[1]).read().split():
        G=nx.from_graph6_bytes(g.encode()); r=tools(G); c[r]+=1
        if r=="UNCOVERED": unc.append(g)
    print(dict(c)); print(unc[:10])
