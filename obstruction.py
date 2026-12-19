from fractions import Fraction as Fr
import networkx as nx
from collections import defaultdict
def key(u,v): return (u,v) if u<v else (v,u)
def twin_classes(G):
    cls=defaultdict(list)
    for v in G:
        if G.degree(v)==2: cls[frozenset(G[v])].append(v)
    return {nb:vs for nb,vs in cls.items() if len(vs)>=3}
def infeasible(G, forced, nonzero=frozenset()):
    E=[key(*e) for e in G.edges()]; idx={e:i for i,e in enumerate(E)}
    f=dict(forced)
    for nb,vs in twin_classes(G).items():
        for v in vs:
            for a in nb:
                k=key(v,a)
                if k in f and f[k]!=Fr(1,2): return True
                f[k]=Fr(1,2)
    rows=[]
    for v in G:
        r=[Fr(0)]*len(E); rhs=Fr(1)
        for u in G[v]:
            k=key(u,v)
            if k in f: rhs-=f[k]
            else: r[idx[k]]=Fr(1)
        rows.append(r+[rhs])
    m=len(E); M=rows; piv=0
    for col in range(m):
        p=next((i for i in range(piv,len(M)) if M[i][col]!=0),None)
        if p is None: continue
        M[piv],M[p]=M[p],M[piv]
        for i in range(len(M)):
            if i!=piv and M[i][col]!=0:
                fac=M[i][col]/M[piv][col]; M[i]=[a-fac*b for a,b in zip(M[i],M[piv])]
        piv+=1
    if any(all(x==0 for x in r[:m]) and r[m]!=0 for r in M): return True
    for e in nonzero:
        if e in f:
            if f[e]==0: return True
            continue
        if e not in idx: continue
        c=idx[e]
        for r in M:
            if r[c]!=0 and all(r[j]==0 for j in range(m) if j!=c) and r[m]==0: return True
    return False
def obstructed(G, forced=None, depth=0, done=frozenset(), nonzero=frozenset()):
    """True => G has no witness whose edge weights satisfy `forced`."""
    forced=dict(forced or {})
    if G.number_of_nodes()==0: return False
    if any(G.degree(v)==0 for v in G): return True
    nonzero=frozenset(e for e in nonzero if G.has_edge(*e))
    for nb,T in twin_classes(G).items():
        a,b=tuple(nb)
        if G.has_edge(a,b): nonzero=nonzero|{key(a,b)}
    if infeasible(G,forced,nonzero): return True
    if depth>30: return False
    pend=[u for u in G if G.degree(u)==1]
    if pend:
        u=pend[0]; h=next(iter(G[u])); H=nx.Graph(G); H.remove_nodes_from([u,h])
        if H.number_of_nodes()==0: return False
        f2={e:w for e,w in forced.items() if H.has_edge(*e)}
        return any(obstructed(H.subgraph(c).copy(),{e:w for e,w in f2.items() if e[0] in c},depth+1,done,nonzero) for c in nx.connected_components(H))
    comps=list(nx.connected_components(G))
    if len(comps)>1: return any(obstructed(G.subgraph(c).copy(),{e:w for e,w in forced.items() if e[0] in c},depth+1,done,nonzero) for c in comps)
    tc=twin_classes(G)
    for nb,T in tc.items():
        a,b=tuple(nb); k=len(T)
        H=nx.Graph(G); H.remove_nodes_from(T)
        f2={e:w for e,w in forced.items() if H.has_edge(*e)}
        if not G.has_edge(a,b):
            H.add_edge(a,b); f2[key(a,b)]=Fr(k,2)
            return obstructed(H,f2,depth+1,done,nonzero)
        else:
            old=forced.get(key(a,b))
            br=[]
            f3=dict(f2)
            if old is not None: f3[key(a,b)]=old+Fr(k,2)
            else: f3.pop(key(a,b),None)
            br.append((H,f3))
            if old is None or old==Fr(-k,2):
                H2=nx.Graph(H); H2.remove_edge(a,b); f4={e:w for e,w in f2.items() if e!=key(a,b)}
                br.append((H2,f4))
            return all(obstructed(X,f,depth+1,done,nonzero) for X,f in br)
    # page classes of size 1 or 2: (i) all page weights 1/2, or (ii) X_ab = 0
    cls=defaultdict(list)
    for v in G:
        if G.degree(v)==2: cls[frozenset(G[v])].append(v)
    for nb,T in cls.items():
        if len(T)>=3 or nb in done: continue
        a,b=sorted(nb)
        br=[]
        f1=dict(forced); ok=True
        for v in T:
            for x in (a,b):
                e=key(v,x)
                if e in f1 and f1[e]!=Fr(1,2): ok=False
                f1[e]=Fr(1,2)
        if ok: br.append(f1)
        f2=dict(forced); ok=True; informative=False
        zero=[]
        if G.has_edge(a,b): zero.append(key(a,b))
        if len(T)==2:
            for x in (a,b):
                for y in G[x]:
                    if y not in T: zero.append(key(x,y))
        for e in zero:
            informative=True
            if e in f2 and f2[e]!=0: ok=False
            f2[e]=Fr(0)
        if not informative: continue
        if ok: br.append(f2)
        nz1=nonzero|({key(a,b)} if G.has_edge(a,b) else set())
        return all(obstructed(G,f,depth+1,done|{nb},nz1 if f is f1 else nonzero) for f in br)
    return False
if __name__=="__main__":
    import sys
    for s in open(sys.argv[1]).read().split():
        print(s, obstructed(nx.from_graph6_bytes(s.encode())))
