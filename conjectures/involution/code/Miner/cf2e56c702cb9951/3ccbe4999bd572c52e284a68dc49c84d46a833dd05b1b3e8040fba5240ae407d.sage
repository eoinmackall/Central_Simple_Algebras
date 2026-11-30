from sage.all import *

# Model H^*(X,C) for X = S x C x E (S a K3 surface, C, E curves) by Kunneth
# summands, tracking Hodge types.  A "class" is a dict:
#   key   = (s_deg, s_type, c_deg, c_type, e_deg, e_type)
#   value = rational coefficient
# Rules (standard facts): H^1(S)=H^3(S)=0 and H^4(S,C) is 1-dim, purely of
# type (2,2), so any degree-4 product coming from S is recorded with type
# (2,2) (its (3,1)+(1,3) projection is 0); H^3(C)=H^4(C)=H^3(E)=H^4(E)=0;
# H^2(C),H^2(E) are purely (1,1).  Only degrees 0,2 (C,E) and 0,2,4 (S)
# occur when multiplying degree <=2 classes.

def add(a, b):
    out = {}
    for d in set(a) | set(b):
        v = a.get(d, 0) + b.get(d, 0)
        if v: out[d] = v
    return out

def scale(a, k):
    return {d: c*k for d, c in a.items() if c*k}

def mul(a, b):
    out = {}
    for (sd, st, cd, ct, ed, et), v1 in a.items():
        for (sd2, st2, cd2, ct2, ed2, et2), v2 in b.items():
            sdeg, cdeg, edeg = sd+sd2, cd+cd2, ed+ed2
            if sdeg in (0, 2, 4):
                stot = (2, 2) if sdeg == 4 else (st[0]+st2[0], st[1]+st2[1])
            else:
                continue
            if cdeg in (0, 2):
                ctot = (0, 0) if cdeg == 0 else (ct[0]+ct2[0], ct[1]+ct2[1])
            else:
                continue
            if edeg in (0, 2):
                etot = (0, 0) if edeg == 0 else (et[0]+et2[0], et[1]+et2[1])
            else:
                continue
            k = (sdeg, stot, cdeg, ctot, edeg, etot)
            out[k] = out.get(k, 0) + v1*v2
    return {k: v for k, v in out.items() if v}

def total_type(key):
    sd, st, cd, ct, ed, et = key
    return (st[0]+ct[0]+et[0], st[1]+ct[1]+et[1])

def p31(a):
    return {k: v for k, v in a.items() if total_type(k) in {(3, 1), (1, 3)}}

A20 = {(2, (2, 0), 0, (0, 0), 0, (0, 0)): 1}
A11 = {(2, (1, 1), 0, (0, 0), 0, (0, 0)): 1}
A02 = {(2, (0, 2), 0, (0, 0), 0, (0, 0)): 1}
B   = {(0, (0, 0), 2, (1, 1), 0, (0, 0)): 1}
D   = {(0, (0, 0), 0, (0, 0), 2, (1, 1)): 1}

A = add(add(A20, A11), A02)
lam = add(add(A, B), D)
lam2 = mul(lam, lam)

# claim 1: (3,1)+(1,3) part of lam^2 equals 2*(A20+A02)*(B+D)
lhs = p31(lam2)
rhs = scale(mul(add(A20, A02), add(B, D)), 2)
assert lhs == rhs, (lhs, rhs)

# claim 2: individual summands vanish as needed
assert mul(B, B) == {}          # B^2 = 0  (H^4(C) = 0)
assert mul(D, D) == {}          # D^2 = 0  (H^4(E) = 0)
assert p31(mul(A, A)) == {}     # A^2 in pullback of H^4(S), purely (2,2)
assert p31(mul(B, D)) == {}     # BD has type (2,2)

# claim 3: degree-4 term of exp(-lam/2) ch(v) under 2 c_1(v) = r lam.
# Series ring in a degree-2 generator t (t^2 represents lam^2), truncated
# at degree >4: ch(v) = r + c1 + ch2 with c1 = (r/2) t, ch2 a degree-4
# symbol u; exp(-lam/2) = 1 - t/2 + t^2/8.  (Higher terms do not affect
# the degree-4 part.)
K = QQ['r', 'u']
T = K['t']
t = T.gen()
series = (T.one() - t/2 + t^2/8) * (K.gen(0) + (K.gen(0)/2)*t + K.gen(1)*t^2)
c4 = series.coefficient(2)          # degree-4 part (t^2 coefficient)
c2 = series.coefficient(1)          # degree-2 part
expected = K.gen(1) - (K.gen(0)/8)*K.one()   # ch2 - (r/8) lam^2
assert c4 == expected, (c4, expected)
assert c2 == 0, c2

print("all claims verified")
import json
print("RESULT: " + json.dumps({"p31_of_l2": sorted(str(k) for k in lhs),
                        "expected": sorted(str(k) for k in rhs),
                        "deg4_term": str(c4), "deg2_term": str(c2)}, sort_keys=True))
