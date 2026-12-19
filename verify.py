#!/usr/bin/env python3
"""
Computer-assisted check of Raickwade's weak edge-addition conjecture (Conjecture 3 of
arXiv:2612.24884) for every graph on at most 10 vertices.

Claim. If G is not complete, |V(G)| <= 10 and G has property (P), then G+e has (P)
for some non-edge e.

Reduction (see README):
  * disconnected graphs reduce to connected ones (induction on components);
  * connected graphs with matching deficiency <= 2 are covered by Theorem A;
  * so only connected graphs with deficiency >= 3 need checking.

For each such graph this script finds one of:
  BOOK   G or some G+e has a spanning book factor (Theorem B), so G+e has (P);
  NO-P   G has no (P): pendant reductions end in an antenna (two pendant vertices on
         one host) or in a component that is bipartite with unequal sides;
  CERT   G+e has (P), proved by an interval Krawczyk test on a stored witness.

Requirements: python3, networkx, mpmath, and nauty's geng (nauty-geng or geng).
Usage: python3 verify.py [max_n]      (default 10; n = 10 takes about 10-15 minutes)
"""
import sys, json, itertools, shutil, subprocess, os
import networkx as nx
from networkx.algorithms.matching import max_weight_matching
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- book factors
def _blocks(G, v, rem):
    """vertex sets of K2's or books B_k (k>=1) inside rem that contain v"""
    for u in G[v]:
        if u not in rem:
            continue
        yield frozenset({u, v})
        C = [w for w in rem if w not in (u, v) and G.has_edge(w, u) and G.has_edge(w, v)]
        for r in range(1, len(C) + 1):
            for P in itertools.combinations(C, r):
                yield frozenset({u, v, *P})
    N = [a for a in G[v] if a in rem]
    for a, b in itertools.combinations(N, 2):
        if not G.has_edge(a, b):
            continue
        C = [w for w in rem if w not in (a, b, v) and G.has_edge(w, a) and G.has_edge(w, b)]
        for r in range(0, len(C) + 1):
            for P in itertools.combinations(C, r):
                yield frozenset({a, b, v, *P})

def has_book_factor(G):
    memo = {}
    def rec(rem):
        if not rem:
            return True
        if rem in memo:
            return memo[rem]
        v = min(rem, key=lambda x: (sum(1 for u in G[x] if u in rem), x))
        ok = any(rec(rem - B) for B in set(_blocks(G, v, rem)))
        memo[rem] = ok
        return ok
    return rec(frozenset(G.nodes()))

def book_within_one_edge(G):
    if has_book_factor(G):
        return True
    return any(has_book_factor(nx.Graph(list(G.edges()) + [e])) for e in nx.non_edges(G))

# ---------------------------------------------------------------- no-(P) tests
def no_P(G):
    """True if G provably lacks (P) by the pendant/antenna/balance lemmas (README)."""
    G = nx.Graph(G)
    while True:
        if G.number_of_nodes() == 0:
            return False
        if any(G.degree(v) == 0 for v in G):
            return True
        hosts = {}
        for u in G:
            if G.degree(u) == 1:
                hosts.setdefault(next(iter(G[u])), []).append(u)
        if any(len(l) >= 2 for l in hosts.values()):
            return True
        if not hosts:
            break
        h, (u,) = next(iter(hosts.items()))
        G.remove_nodes_from([u, h])
    for comp in nx.connected_components(G):
        H = G.subgraph(comp)
        if nx.is_bipartite(H):
            a, b = nx.bipartite.sets(H)
            if len(a) != len(b):
                return True
    return False

# ---------------------------------------------------------------- Krawczyk certificate
def krawczyk(cert, H):
    """Check that H has (P): the square polynomial system
         A(y) X - I = 0,  diag(X) = 0
    in the unknowns X (n x n) and the free entries y of A (other entries fixed exactly at
    the stored values) has a unique zero in a box of radius 1e-30, and that every edge
    entry of A is nonzero on that box."""
    mp.mp.dps = 60
    iv = mp.iv
    iv.dps = 60
    nodes, E, free = cert["nodes"], [tuple(e) for e in cert["E"]], cert["free"]
    n = len(nodes)
    # the stored pattern must be exactly H
    lab = {i: v for i, v in enumerate(nodes)}
    if sorted(nodes) != sorted(H.nodes()):
        return False
    if {frozenset((lab[i], lab[j])) for i, j in E} != {frozenset(e) for e in H.edges()}:
        return False
    pm = [mp.mpf(s) for s in cert["params"]]
    N = len(pm)
    m = n * n + len(free)
    if len(free) != n:
        return False

    def build_A(q):
        A = [[0] * n for _ in range(n)]
        for i in range(n):
            A[i][i] = q[i]
        for k, (i, j) in enumerate(E):
            A[i][j] = A[j][i] = q[n + k]
        return A

    def split(z, lib):
        x, y = z[:n * n], z[n * n:]
        q = [lib.mpf(v) for v in pm]
        for c, k in enumerate(free):
            q[k] = y[c]
        return x, q

    def Gf(z, lib):
        x, q = split(z, lib)
        A = build_A(q)
        out = []
        for i in range(n):
            for j in range(n):
                out.append(sum(A[i][l] * x[l * n + j] for l in range(n)) - (1 if i == j else 0))
        for i in range(n):
            out.append(x[i * n + i])
        return out

    def Jf(z, lib):
        x, q = split(z, lib)
        A = build_A(q)
        J = [[0] * m for _ in range(m)]
        for i in range(n):
            for j in range(n):
                r = i * n + j
                for l in range(n):
                    J[r][l * n + j] = A[i][l]
                for c, k in enumerate(free):
                    if k < n:
                        if k == i:
                            J[r][n * n + c] = x[i * n + j]
                    else:
                        a, b = E[k - n]
                        if a == i:
                            J[r][n * n + c] = J[r][n * n + c] + x[b * n + j]
                        if b == i:
                            J[r][n * n + c] = J[r][n * n + c] + x[a * n + j]
        for i in range(n):
            J[n * n + i][i * n + i] = 1
        return J

    A0 = mp.matrix(build_A(pm))
    X0 = A0 ** -1
    xt = [X0[i, j] for i in range(n) for j in range(n)] + [pm[k] for k in free]
    C = mp.matrix(Jf(xt, mp)) ** -1
    rad = mp.mpf(10) ** -30
    box = [iv.mpf([v - rad, v + rad]) for v in xt]
    Gx = Gf([iv.mpf(v) for v in xt], iv)
    JB = Jf(box, iv)
    Ci = [[iv.mpf(C[i, j]) for j in range(m)] for i in range(m)]
    CG = [sum(Ci[i][j] * Gx[j] for j in range(m)) for i in range(m)]
    dz = [box[j] - iv.mpf(xt[j]) for j in range(m)]
    nzcols = [[l for l in range(m) if not (isinstance(JB[l][j], int) and JB[l][j] == 0)] for j in range(m)]
    for i in range(m):
        s = iv.mpf(xt[i]) - CG[i]
        for j in range(m):
            cij = sum((Ci[i][l] * JB[l][j] for l in nzcols[j]), iv.mpf(0))
            s = s + ((1 if i == j else 0) - cij) * dz[j]
        if not (s.a > box[i].a and s.b < box[i].b):
            return False
    q = [iv.mpf(v) for v in pm]
    for c, k in enumerate(free):
        q[k] = box[n * n + c]
    return all(not (q[n + k].a <= 0 <= q[n + k].b) for k in range(len(E)))

# ---------------------------------------------------------------- main loop
def geng():
    for name in ("nauty-geng", "geng"):
        if shutil.which(name):
            return name
    sys.exit("nauty geng not found")

def greedy_matching_size(s, n):
    """size of a greedy maximal matching, read straight from the graph6 string"""
    pairs = [(i, j) for j in range(n) for i in range(j)]
    bits = []
    for ch in s[1:]:
        v = ord(ch) - 63
        for k in range(5, -1, -1):
            bits.append((v >> k) & 1)
    adj = [0] * n
    for b, (i, j) in zip(bits, pairs):
        if b:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    used = 0
    m = 0
    for v in sorted(range(n), key=lambda v: bin(adj[v]).count("1")):
        if used >> v & 1:
            continue
        cand = adj[v] & ~used
        if cand:
            best, bd, c = None, 99, cand
            while c:
                u = (c & -c).bit_length() - 1
                c &= c - 1
                d = bin(adj[u] & ~used).count("1")
                if d < bd:
                    bd, best = d, u
            used |= 1 << v | 1 << best
            m += 1
    return m

def deficiency(G):
    return G.number_of_nodes() - 2 * len(max_weight_matching(G, maxcardinality=True))

def main():
    maxn = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    certs = json.load(open(os.path.join(HERE, "certificates", "edge_certificates.json")))
    used = set()
    g = geng()
    for n in range(3, maxn + 1):
        stats = {"connected": 0, "def<=2": 0, "BOOK": 0, "NO-P": 0, "CERT": 0}
        proc = subprocess.Popen([g, "-cq", str(n)], stdout=subprocess.PIPE, text=True)
        for line in proc.stdout:
            s = line.strip()
            stats["connected"] += 1
            # cheap test: a greedy matching missing <= 2 vertices settles deficiency <= 2
            if n - 2 * greedy_matching_size(s, n) <= 2:
                stats["def<=2"] += 1
                continue
            G = nx.from_graph6_bytes(s.encode())
            if deficiency(G) <= 2:
                stats["def<=2"] += 1
                continue
            if book_within_one_edge(G):
                stats["BOOK"] += 1
                continue
            if no_P(G):
                stats["NO-P"] += 1
                continue
            c = certs.get(s)
            if c is None:
                sys.exit(f"FAIL: no argument for {s}")
            H = nx.Graph(list(G.edges()) + [tuple(c["edge"])])
            if G.has_edge(*c["edge"]) or not krawczyk(c, H):
                sys.exit(f"FAIL: certificate for {s} does not verify")
            used.add(s)
            stats["CERT"] += 1
        proc.wait()
        print(f"n={n}: {stats}", flush=True)
    print(f"All connected graphs with 3..{maxn} vertices are covered. Certificates used: {len(used)}.")

if __name__ == "__main__":
    main()
