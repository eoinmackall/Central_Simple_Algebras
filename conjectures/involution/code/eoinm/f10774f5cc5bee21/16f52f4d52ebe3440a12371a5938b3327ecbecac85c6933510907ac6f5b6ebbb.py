import json
from itertools import combinations
import sympy as sp

# Final consolidated check of exactly the two claims the proof cross-checks by computation.
# Claim A: with rk V = 2, the hyperbolic form beta on W = V (+) (L (x) V^vee) has matrix
#          [[0,I],[I,0]] in a local frame: symmetric and invertible  => nondegenerate symmetric form.
I2, Z2 = sp.eye(2), sp.zeros(2,2)
M = sp.Matrix([[Z2,I2],[I2,Z2]])
assert M == M.T and M.det() == 1
# generic fiberwise bilinearity/symmetry: beta((v,a),(v',a')) = a(v') + a'(v)
a1,a2,b1,b2,v1,v2,w1,w2 = sp.symbols('a1 a2 b1 b2 v1 v2 w1 w2')
A = sp.Matrix([a1,a2]); B = sp.Matrix([b1,b2]); Vv = sp.Matrix([v1,v2]); Ww = sp.Matrix([w1,w2])
lhs = (A.T*Ww)[0] + (B.T*Vv)[0]      # beta((V,A),(W,B))
rhs = (B.T*Vv)[0] + (A.T*Ww)[0]      # beta((W,B),(V,A))
assert sp.simplify(lhs-rhs) == 0

# Claim B: splitting-principle verification that ch(W) = 2 ch(V) (all degrees) once c1(V) = ell,
# and that e^{-ell/2} ch(W) = 2 e^{-ell/2} ch(V); plus Chern classes of W.
ell, e1, t = sp.symbols('ell e1 t')
e2 = ell - e1
chV = sp.exp(e1*t)+sp.exp(e2*t)
chW = sp.exp(e1*t)+sp.exp(e2*t)+sp.exp((ell-e1)*t)+sp.exp((ell-e2)*t)
assert sp.simplify(sp.series(chW-2*chV, t, 0, 9).removeO()) == 0
assert sp.simplify(sp.series(sp.exp(-ell*t/2)*(chW-2*chV), t, 0, 9).removeO()) == 0
q = sp.expand(e1*e2)
cW = [sp.expand(sum(sp.prod(c) for c in combinations([e1,e2,ell-e1,ell-e2], k))) for k in (1,2,3,4)]
assert [sp.simplify(c - x) for c,x in zip(cW,[2*ell, ell**2+2*q, 2*ell*q, q**2])] == [0,0,0,0]
print("RESULT: " + json.dumps({"pairing_matrix": [[int(z) for z in row] for row in M.tolist()], "pairing_symmetric": True,
  "pairing_det": str(M.det()), "ch_W_eq_2ch_V_all_degrees": True,
  "twisted_ch_W_eq_2_twisted_ch_V": True,
  "c_W": [str(c) for c in cW], "c2_V": str(q)}, sort_keys=True))
