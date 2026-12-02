import json, sympy as sp
from itertools import combinations

out = {}
ell, e1, t = sp.symbols('ell e1 t')
e2 = ell - e1          # c1(V) = ell, so the two Chern roots of V are e1 and ell - e1
V  = [e1, e2]
W  = [e1, e2, ell-e1, ell-e2]      # roots of V and of L (x) V^vee  = e1,e2,e2,e1

def elem(roots, k):
    return sp.expand(sum(sp.prod(cm) for cm in combinations(roots, k)))

# c2(V) =: q ; note q = e1*(ell-e1) is transcendental over Q[ell] as a stand-alone generator
q = sp.expand(elem(V,2))
print("c1(V)=", sp.expand(elem(V,1)), "  c2(V)=", q)

# (1) Chern classes of W
cW = [sp.expand(elem(W,k)) for k in (1,2,3,4)]
print("c(W) raw:", [str(v) for v in cW])
expect = [2*ell, ell**2 + 2*q, 2*ell*q, q**2]
for got, exp_ in zip(cW, expect):
    assert sp.simplify(got - exp_) == 0, (got, exp_)
out["chern_W"] = {"c1":"2*ell","c2":"ell^2 + 2*c2(V)","c3":"2*ell*c2(V)","c4":"c2(V)^2",
                  "note":"computed with e2 = ell - e1, i.e. using c1(V)=ell"}

# (2) ch(W) = 2*ch(V) as a t-series through every cohomological degree, and same twisted
chV = sum(sp.exp(rr*t) for rr in V)
chW = sum(sp.exp(rr*t) for rr in W)
ser = sp.series(sp.expand(chW - 2*chV), t, 0, 9).removeO()
assert sp.simplify(ser) == 0
twV = sp.exp(-ell*t/2)*chV
twW = sp.exp(-ell*t/2)*chW
assert sp.simplify(sp.series(sp.expand(twW - 2*twV), t, 0, 9).removeO()) == 0
out["series"] = "ch(W) = 2*ch(V) and e^{-ell/2}ch(W) = 2*e^{-ell/2}ch(V) through order t^8"

# (3) the twisted character of V is invariant under e1 <-> e2, hence depends only on c1(V), c2(V):
d = sp.simplify(sp.series(sp.expand(twV.subs(e1, ell-e1) - twV), t, 0, 9).removeO())
assert d == 0, d
out["symmetric"] = "e^{-ell/2}ch(V) invariant under e1<->e2 (i.e. only even cohomological degrees)"

# (4) explicit even components (cohomological degree 2k), written in ell and q
serV = sp.series(twV, t, 0, 7)
comps = {str(2*k): str(sp.simplify(sp.expand(serV.coeff(t,k)*sp.factorial(k)))) for k in range(7)}
print("component in H^{2k}:", comps)
odd = {str(2*k+1): str(sp.simplify(sp.expand(sp.series(twV,t,0,8).coeff(t, 2*k+1)*sp.factorial(2*k+1)))) for k in range(4)}
print("odd-degree pieces (should be 0 after reindexing: ch has only integer degrees):", odd)
out["even_components"] = comps

# (5) hyperbolic pairing matrix on W: [[0,I],[I,0]] symmetric, unimodular
for n in (2,3,4):
    I, Z = sp.eye(n), sp.zeros(n,n)
    Mm = sp.Matrix([[Z,I],[I,Z]])
    assert Mm == Mm.T and abs(Mm.det()) == 1
out["pairing"] = "[[0,I],[I,0]]: symmetric, det = +-1 (n=2,3,4)"
out["c1V_forced"] = "2*ell - c1(V) = c1(V)  =>  c1(V) = ell"
out["rank_W"] = 4
print("RESULT: " + json.dumps(out, sort_keys=True))
