import networkx as nx, itertools, sys, subprocess
from collections import Counter
n=int(sys.argv[1])
def fc(H):  # factor-critical
    for v in H:
        K=H.copy(); K.remove_node(v)
        if len(nx.max_weight_matching(K,maxcardinality=True))*2!=K.number_of_nodes(): return False
    return True
def haspm(H): return len(nx.max_weight_matching(H,maxcardinality=True))*2==H.number_of_nodes()
def classes(k,odd):
    gs=subprocess.run(['nauty-geng','-cq',str(k)],capture_output=True).stdout.split()
    out=[]
    for s in gs:
        H=nx.from_graph6_bytes(s)
        if (odd and fc(H)) or ((not odd) and haspm(H)): out.append(list(H.edges()))
    return out
def parts_list(total, s):
    res=[]
    def rec(rem,maxp,cur):
        if rem==0:
            odd=sum(1 for p in cur if p%2)
            if odd-s>=3: res.append(list(cur))
            return
        for p in range(min(rem,maxp),0,-1):
            cur.append(p); rec(rem-p,p,cur); cur.pop()
    rec(total,total,[]); return res
def canon(lst,fstr):
    if not lst: return []
    out=subprocess.run(['nauty-labelg','-q','-f'+fstr],input=b"\n".join(lst)+b"\n",capture_output=True).stdout.split()
    return out
allg=[]
for s in range(2,n):
    if n-s<s+3: break
    S=list(range(s)); subsets=[frozenset(c) for r in range(0,s+1) for c in itertools.combinations(S,r)]
    for P in parts_list(n-s,s):
        big=[p for p in P if p>1]; ones=P.count(1)
        if s==2 and ones>1: continue
        import os
        tag='parts_%d_%d_%s.g6'%(n,s,'-'.join(map(str,P)))
        if os.path.exists(tag): allg.extend(open(tag,'rb').read().split()); print("cached",tag,file=sys.stderr); continue
        mark=len(allg)
        if max(P)>5: print("skip big part",P,file=sys.stderr); continue
        # cores
        cores=[]
        Sedges=list(itertools.combinations(S,2))
        cls=[classes(p,p%2==1) for p in big]
        nb=sum(big)
        for choice in itertools.product(*cls):
            # attachments per vertex
            verts=nb
            for att in itertools.product(range(len(subsets)),repeat=verts):
                for mask in range(2**len(Sedges)):
                    H=nx.Graph(); H.add_nodes_from(range(s+nb))
                    H.add_edges_from(e for i,e in enumerate(Sedges) if mask>>i&1)
                    off=s; vi=0
                    okc=True
                    for es,p in zip(choice,big):
                        H.add_edges_from((off+a,off+b) for a,b in es)
                        nbS=set()
                        for i in range(p):
                            A=subsets[att[vi]]; vi+=1; nbS|=A
                            H.add_edges_from((off+i,x) for x in A)
                        if len(nbS)<2: okc=False
                        off+=p
                    if not okc: continue
                    cores.append(nx.to_graph6_bytes(H,header=False).strip())
        fstr='a'*s+'b'*nb
        cores=sorted(set(canon(cores,fstr))) if big else [nx.to_graph6_bytes(nx.complete_graph(0) if False else nx.empty_graph(s),header=False).strip()]
        if not big:
            cores=[]
            for mask in range(2**len(Sedges)):
                H=nx.empty_graph(s); H.add_edges_from(e for i,e in enumerate(Sedges) if mask>>i&1)
                cores.append(nx.to_graph6_bytes(H,header=False).strip())
            cores=sorted(set(canon(cores,'a'*s)))
        # canonical labelling with -f keeps S first? labelg orders points by char -> S ('a') first. good.
        two=[c for c in subsets if len(c)==2]; more=[c for c in subsets if len(c)>2]
        sm=[]
        for a in range(0,min(ones,len(two))+1):
            for T in itertools.combinations(two,a):
                for M in itertools.combinations_with_replacement(more,ones-a): sm.append(list(T)+list(M))
        cnt=0
        for c in cores:
            H=nx.from_graph6_bytes(c)
            for M in sm:
                G=H.copy(); nxt=s+nb
                for N in M: G.add_edges_from((nxt,x) for x in N); nxt+=1
                if min(dict(G.degree()).values())<2: continue
                pn=Counter(frozenset(G[v]) for v in G if G.degree(v)==2)
                if any(c2>1 for c2 in pn.values()): continue
                if not nx.is_biconnected(G): continue
                allg.append(nx.to_graph6_bytes(G,header=False).strip()); cnt+=1
        open(tag,'wb').write(b"\n".join(allg[mark:])+b"\n")
        print("s",s,"P",P,"cores",len(cores),"graphs",cnt,file=sys.stderr,flush=True)
u=sorted(set(canon(allg,'')))
open('enumB%d.g6'%n,'wb').write(b"\n".join(u)+b"\n")
print("raw",len(allg),"unique",len(u))
