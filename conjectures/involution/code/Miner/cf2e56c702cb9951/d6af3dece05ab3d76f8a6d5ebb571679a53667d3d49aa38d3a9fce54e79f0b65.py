from fractions import Fraction as F

# Monomials as (i, j, k) = e^i u^j c^k, weighted degree = 2i+4j+6k, truncated >6.
# Relation e^2 = 4u: reduce e^i -> 4^a * e^b * u^a with a=i//2, b=i%2.
def reduce_mon(i, j, k):
    a, b = divmod(i, 2)
    jj = a + j
    mult = 4**a
    if 2*b + 4*jj + 6*k > 6:
        return None, F(0)
    return (b, jj, k), F(mult)

def add(A, B):
    R = dict(A)
    for m, c in B.items():
        R[m] = R.get(m, F(0)) + c
    return {m: c for m, c in R.items() if c != 0}

def scale(A, c):
    return {m: c*cc for m, cc in A.items() if cc != 0}

def mul(A, B):
    R = {}
    for (i,j,k), ca in A.items():
        for (i2,j2,k2), cb in B.items():
            nm, mult = reduce_mon(i+i2, j+j2, k+k2)
            if nm is None: continue
            R[nm] = R.get(nm, F(0)) + ca*cb*mult
    return {m: c for m, c in R.items() if c != 0}

e  = {(1,0,0): F(1)}
u  = {(0,1,0): F(1)}
c3 = {(0,0,1): F(1)}
one = {(0,0,0): F(1)}

def addterms(*terms):
    R = {}
    for t in terms:
        R = add(R, t)
    return R

# e^{-ell/2} = 1 - e/2 + e^2/8 - e^3/48
exp_neg = addterms(one, scale(e, F(-1,2)))
# e^2/8:
m, mult = reduce_mon(2,0,0); exp_neg = add(exp_neg, {m: F(mult,8)})
# e^3/48:
m, mult = reduce_mon(3,0,0); exp_neg = add(exp_neg, {m: -F(mult,48)})

# ch(v) = 2 + e + u + c3
chv = addterms(scale(one, F(2)), e, u, c3)

prod = mul(exp_neg, chv)
print("exp(-ell/2) =", exp_neg)
print("ch(v)       =", chv)
print("product     =", prod)

# Expected: 2 + c3 - (e u)/6
expected = addterms(scale(one, F(2)), c3, {(1,1,0): F(-1,6)})
print("expected    =", expected)
assert prod == expected, "MISMATCH"
print("MATCH OK")
import json
canonical = sorted([list(m) + [str(c)] for m, c in prod.items()])
print("RESULT: " + json.dumps(canonical, sort_keys=True))
