#!/usr/bin/env python3
"""
Check of the weak PR conjecture for all connected graphs on 11 vertices (see README).
Every connected graph with matching deficiency >= 3 is shown to be
  NO-P   (verify.no_P: isolated vertex / antenna / unbalanced bipartite after pendant reductions),
  BOOK   (G or G+e has a book factor), or
  OBST   (obstruction.obstructed: the weight-system lemmas of the README have no solution), or
  CERT   (G+e has (P), proved by a Krawczyk test in ball arithmetic, python-flint).
Needs: gcc, nauty geng, networkx, python-flint.  Runtime about 20-30 minutes on 2 cores.
"""
import os, sys, gzip, json, subprocess, shutil
from multiprocessing import Pool
import networkx as nx
from flint import arb, arb_mat, ctx
from verify import no_P, book_within_one_edge, geng
from obstruction import obstructed
HERE = os.path.dirname(os.path.abspath(__file__))
ctx.prec = 256

def check_cert(c, H):
    nodes, E, free = c["nodes"], [tuple(e) for e in c["E"]], c["free"]
    n = len(nodes)
    lab = dict(enumerate(nodes))
    if sorted(nodes) != sorted(H.nodes()) or len(free) != n:
        return False
    if {frozenset((lab[i], lab[j])) for i, j in E} != {frozenset(e) for e in H.edges()}:
        return False
    q = [arb(s) for s in c["params"]]
    def amat(qq):
        M = arb_mat(n, n)
        for i in range(n):
            M[i, i] = qq[i]
        for k, (i, j) in enumerate(E):
            M[i, j] = qq[n + k]
            M[j, i] = qq[n + k]
        return M
    def jac(X):
        J = arb_mat(n, n)
        for col, k in enumerate(free):
            for r in range(n):
                J[r, col] = -X[r, k] ** 2 if k < n else -2 * X[r, E[k - n][0]] * X[r, E[k - n][1]]
        return J
    # centre (balls of tiny radius are allowed: Krawczyk stays valid for every point in them)
    X = amat(q).inv()
    F = arb_mat([[X[i, i]] for i in range(n)])
    J0 = jac(X)
    import numpy as np
    Cn = np.linalg.inv(np.array([[float(J0[i, j].mid()) for j in range(n)] for i in range(n)]))
    C = arb_mat([[arb(float(Cn[i, j])) for j in range(n)] for i in range(n)])
    rad = arb(2) ** -80
    Y = [arb(q[k].mid(), rad) for k in free]
    qb = list(q)
    for col, k in enumerate(free):
        qb[k] = Y[col]
    JB = jac(amat(qb).inv())
    I = arb_mat(n, n)
    for i in range(n):
        I[i, i] = 1
    yc = arb_mat([[q[k]] for k in free])
    dY = arb_mat([[Y[col] - q[k]] for col, k in enumerate(free)])
    K = yc - C * F + (I - C * JB) * dY
    for col in range(n):
        if not (K[col, 0].rad() + abs(K[col, 0].mid() - Y[col].mid()) < Y[col].rad()):
            return False
    # fixed coordinates must be exact numbers
    for k in range(len(q)):
        if k not in free and q[k].rad() != 0:
            return False
    return all(0 not in qb[n + k] for k in range(len(E)))

CERTS = None
def work(s):
    G = nx.from_graph6_bytes(s.encode())
    if no_P(G):
        return "NO-P", s
    if book_within_one_edge(G):
        return "BOOK", s
    if obstructed(G):
        return "OBST", s
    c = CERTS.get(s)
    if c is None or G.has_edge(*c["edge"]):
        return "FAIL", s
    H = nx.Graph(list(G.edges()) + [tuple(c["edge"])])
    try:
        ok = check_cert(c, H)
    except Exception:
        ok = False
    return ("CERT" if ok else "FAIL"), s

def init(path):
    global CERTS
    CERTS = json.load(gzip.open(path, "rt"))

def main():
    n = 11
    exe = os.path.join(HERE, "deffilt")
    subprocess.run(["gcc", "-O3", "-o", exe, os.path.join(HERE, "deffilt.c")], check=True)
    g = geng()
    lines = []
    procs = [subprocess.Popen(f"{g} -cq {n} {r}/2 | {exe} 3", shell=True, stdout=subprocess.PIPE, text=True) for r in range(2)]
    for p in procs:
        lines += [l.strip() for l in p.stdout if l.strip()]
        p.wait()
    print(f"connected graphs on {n} vertices with deficiency >= 3: {len(lines)}", flush=True)
    stats = {}
    with Pool(2, initializer=init, initargs=(os.path.join(HERE, "certificates", "edge_certificates_n11.json.gz"),)) as pool:
        for i, (r, s) in enumerate(pool.imap_unordered(work, lines, chunksize=200)):
            stats[r] = stats.get(r, 0) + 1
            if r == "FAIL":
                sys.exit(f"FAIL: {s}")
            if i % 50000 == 0:
                print(i, stats, flush=True)
    print(f"n={n}: {stats}")
    print("All connected graphs on 11 vertices are covered.")

if __name__ == "__main__":
    main()
