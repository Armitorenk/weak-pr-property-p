import networkx as nx, sys, time, os
from robust import hasP
from weak1 import strength
from obst2 import obstructed
from vlib import no_P, has_book_factor
inp=sys.argv[1]; part=int(sys.argv[2]); nparts=int(sys.argv[3]); T=float(sys.argv[4])
lines=open(inp).read().split()
mine=[g for i,g in enumerate(lines) if i%nparts==part]
outf=inp+'.res%d'%part
done=set()
if os.path.exists(outf):
    for l in open(outf): done.add(l.split()[0])
f=open(outf,'a'); t0=time.time()
def P(G,k): return any(hasP(G,8) is not None for _ in range(k))
for g in mine:
    if g in done: continue
    if time.time()-t0>T: break
    G=nx.from_graph6_bytes(g.encode())
    if no_P(G) or obstructed(G): f.write(g+' noP-proof\n'); f.flush(); continue
    if has_book_factor(G): f.write(g+' bookfactor\n'); f.flush(); continue
    A=None
    for _ in range(4):
        A=hasP(G,6)
        if A is not None: break
    if A is None: f.write(g+' noP?\n'); f.flush(); continue
    if strength(G,A)>1e-6: f.write(g+' strong\n'); f.flush(); continue
    st=False
    for _ in range(8):
        B=hasP(G,6)
        if B is not None and strength(G,B)>1e-6: st=True; break
    if st: f.write(g+' strong\n'); f.flush(); continue
    ne=list(nx.non_edges(G)); w=None
    for e in ne:
        if P(nx.Graph(list(G.edges())+[e]),2): w=e; break
    if w is None:
        for e in ne:
            if P(nx.Graph(list(G.edges())+[e]),10): w=e; break
    f.write(g+(' rigid-ok %d-%d'%w if w else ' RIGID-FAIL')+'\n'); f.flush()
print("left",sum(1 for g in mine if g not in done) )
