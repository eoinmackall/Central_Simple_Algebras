import json
from math import comb

# Exact bookkeeping in H^*(M,Z), M = S x P^2, S a K3 surface, h ample with h^2 = 2d (d>=1),
# eta = q^* c_1(O_{P^2}(1)).  Model: Kunneth, H^*(S) truncated above degree 4 (real cohom. dim 4),
# H^*(P^2) = Z[eta]/(eta^3).  A class is a dict {(degS,degP): coeff}; products truncate at
# degS>4 (i.e. total degree >4 in S) and degP>4.

def mul(A,B):
    C={}
    for (a1,a2),c1 in A.items():
        for (b1,b2),c2 in B.items():
            ds,dp = a1+b1, a2+b2
            if ds>4 or dp>4:      # H^k=0 for k>4 on both factors (S is a surface, P^2 is 2-dim)
                continue
            C[(ds,dp)] = C.get((ds,dp),0)+c1*c2
    return {k:v for k,v in C.items() if v}

H   = {(2,0):1}            # p^*h
ETA = {(0,2):1}            # q^*eta
def hpow(A,m):             # raise (a p^*h + b p^*omega-ish) : we only need powers of xi
    pass

def xi(d):                 # class p^*h + 2 q^*eta  (independent of d, kept for interface)
    r = dict(H); r[(0,2)] = r.get((0,2),0)+2
    return r

def hpower(k, d):          # (p^*h)^k as a class: k=0 ->1 ; k=1 -> h ; k=2 -> 2d*omega ; k>=3 -> 0
    return {0:{(0,0):1}, 1:H, 2:{(4,0):2*d}}.get(k, {})

results = {}
for d in range(1,9):
    X = xi(d)
    # expand xi^4 = sum_k C(4,k) (p^*h)^{4-k} * 2^k * eta^k
    tot = {}
    for k in range(5):
        A = hpower(4-k, d)
        B = {(0,2*k): comb(4,k)*2**k} if 2*k <= 4 else {}
        tot = mul(tot, {}) if False else tot
        term = {}
        for (a1,a2),ca in A.items():
            for (b1,b2),cb in B.items():
                if a1+b1>4 or a2+b2>4: continue
                term[(a1+b1,a2+b2)] = term.get((a1+b1,a2+b2),0)+ca*cb
        for key,val in term.items():
            tot[key] = tot.get(key,0)+val
        tot = {kk:vv for kk,vv in tot.items() if vv}
    results["d=%d"%d] = {"int_M_xi^4": tot.get((4,4),0), "expect_48d": 48*d,
                         "xi_nonzero": len(X)>0,
                         "eta^3_in_H^6(M)": mul(mul(ETA,ETA),ETA) == {},
                         "eta^4_in_H^8(M)": mul(mul(mul(ETA,ETA),ETA),ETA) == {}}
    assert tot.get((4,4),0) == 48*d
    assert len(X) > 0
    assert mul(mul(ETA,ETA),ETA) == {}

# restriction of xi to the fibre {s} x P^2 (sets the S-degree part to 0, keeps degS=0 terms)
res_fibre = {(dp):c for (ds,dp),c in xi(1).items() if ds==0}
assert res_fibre == {2:2}          # = 2*eta != 0 in H^2(P^2,Z)

# restriction of xi to a curve C x {pt}, C in |A| (degree of p^*h on C = h^2 = 2d > 0) : nonzero too
dimC_M = 2 + 2                     # complex dimension of S x P^2
dimC_X = dimC_M - 1                # non-empty effective Cartier divisor in irreducible 4-fold
results.update({"dimC_M": dimC_M, "dimC_X": dimC_X,
                "check_2_lt_dimC_X": 2 < dimC_X,
                "check_dimCX_ge_2": dimC_X >= 2,
                "res_xi_on_fibre_P2": "2*eta (nonzero)",
                "int_M_xi4_formula": "48*(h^2/2) = 24*h^2 > 0 for h ample"})
assert 2 < dimC_X and dimC_X == 3

print("RESULT: " + json.dumps(results, sort_keys=True))
