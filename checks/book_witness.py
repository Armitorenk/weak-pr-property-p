"""Exact check of the book witnesses B_k = K2 v kK1 (Lemma 3 of README), k = 0..30, k != 2."""
import sympy as sp
for k in [0, 1] + list(range(3, 31)):
    n = k + 2
    A = sp.zeros(n)
    a, b = k, k + 1
    for v in range(k):
        A[v, v] = 1
        A[v, a] = A[a, v] = 1
        A[v, b] = A[b, v] = 1
    A[a, a] = A[b, b] = k
    A[a, b] = A[b, a] = k - 2
    X = A.inv()
    assert all(X[i, i] == 0 for i in range(n)), k
    assert A.det() == -4
    # strength: diagonal D with diag(X D X) = 0 must vanish
    d = sp.symbols(f"d0:{n}")
    D = sp.diag(*d)
    sol = sp.solve([(X * D * X)[i, i] for i in range(n)], d, dict=True)
    assert sol == [{s: 0 for s in d}] or all(v == 0 for v in sol[0].values()), k
print("book witnesses verified exactly for k = 0, 1, 3..30")
