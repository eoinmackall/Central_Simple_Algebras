import json
from fractions import Fraction

# ============================================================
# Exact finite check supporting the lemma.
# X = S x C x E, a = p_S^*lambda, u = p_C^*nu, v = rho^*mu, ell = a+u+v.
# We verify:
#  (A) the formal algebraic identity 1/2*ell^2 - (u+v)*ell = 1/2*a^2 - u*v
#      in the free commutative Q-algebra Q[a,u,v]/(u^2, v^2);
#  (B) that both 1/2*a^2 and u*v are pure Hodge type (2,2),
#      by decomposing a into (2,0)+(1,1)+(0,2) parts of lambda and
#      imposing the correct cup-product/vanishing relations.
# ============================================================

# ---------- (A) formal identity, ring Q[a,u,v]/(u^2,v^2) ----------
# monomial = (ea, eu, ev), eu,ev in {0,1}; u^2=v^2=0 kills eu+eu>1 or ev+ev>1.
def mon_mul(m1, m2):
    a1,u1,v1 = m1; a2,u2,v2 = m2
    if u1+u2 > 1 or v1+v2 > 1:
        return None
    return (a1+a2, u1+u2, v1+v2)

def e_add(e1,e2):
    o=dict(e1)
    for m,c in e2.items(): o[m]=o.get(m,Fraction(0))+c
    return {m:c for m,c in o.items() if c!=0}

def e_mul(e1,e2):
    o={}
    for m1,c1 in e1.items():
        for m2,c2 in e2.items():
            m=mon_mul(m1,m2)
            if m is not None: o[m]=o.get(m,Fraction(0))+c1*c2
    return {m:c for m,c in o.items() if c!=0}

def e_scale(e,c):
    return {m:c*x for m,x in e.items() if c*x!=0}

A={(1,0,0):Fraction(1)}; U={(0,1,0):Fraction(1)}; V={(0,0,1):Fraction(1)}
ell=e_add(e_add(A,U),V)
lhs=e_add(e_scale(e_mul(ell,ell),Fraction(1,2)), e_scale(e_mul(e_add(U,V),ell),Fraction(-1)))
rhs=e_add(e_scale(e_mul(A,A),Fraction(1,2)), e_scale(e_mul(U,V),Fraction(-1)))
assert lhs==rhs, (lhs,rhs)
A_check = {json.dumps(m):str(c) for m,c in sorted(lhs.items())}

# ---------- (B) monomial-level Hodge check that 1/2*a^2 - u*v is pure (2,2) ----------
# generators (A20,A11,A02,U,V) with Hodge types (2,0),(1,1),(0,2),(1,1),(1,1).
# monomial = (i,j,k,l,mm).
# Vanishing relations (each justified in the proof text):
#   i>=2 : A20^2 lives in H^{4,0}(S)=0 (S complex surface, dim 2)
#   k>=2 : A02^2 lives in H^{0,4}(S)=0
#   l>=2 : U^2 lives in H^4(C)=0 (C real 2-dim)
#   m>=2 : V^2 lives in H^4(E)=0
#   i>=1 and j>=1 : A20*A11 lives in H^{3,1}(S)=0
#   j>=1 and k>=1 : A11*A02 lives in H^{1,3}(S)=0
def killed(i,j,k,l,m):
    return (i>=2) or (k>=2) or (l>=2) or (m>=2) or (i>=1 and j>=1) or (j>=1 and k>=1)

def mon_mul2(m1,m2):
    s=tuple(x+y for x,y in zip(m1,m2))
    return None if killed(*s) else s

def e_add2(e1,e2):
    o=dict(e1)
    for m,c in e2.items(): o[m]=o.get(m,Fraction(0))+c
    return {m:c for m,c in o.items() if c!=0}

def e_mul2(e1,e2):
    o={}
    for m1,c1 in e1.items():
        for m2,c2 in e2.items():
            m=mon_mul2(m1,m2)
            if m is not None: o[m]=o.get(m,Fraction(0))+c1*c2
    return {m:c for m,c in o.items() if c!=0}

def e_scale2(e,c):
    return {m:c*x for m,x in e.items() if c*x!=0}

def hodge_type(m):
    i,j,k,l,mm=m
    # p = 2i + j + 0k + l + mm ;  q = 0i + j + 2k + l + mm
    return (2*i + j + l + mm, j + 2*k + l + mm)

G={"A20":{(1,0,0,0,0):Fraction(1)},
   "A11":{(0,1,0,0,0):Fraction(1)},
   "A02":{(0,0,1,0,0):Fraction(1)},
   "U"  :{(0,0,0,1,0):Fraction(1)},
   "V"  :{(0,0,0,0,1):Fraction(1)}}
a=e_add2(e_add2(G["A20"],G["A11"]),G["A02"])
ellb=e_add2(e_add2(a,G["U"]),G["V"])
lhsb=e_add2(e_scale2(e_mul2(ellb,ellb),Fraction(1,2)),
            e_scale2(e_mul2(e_add2(G["U"],G["V"]),ellb),Fraction(-1)))
# 1/2*a^2 and u*v separately:
a2term=e_scale2(e_mul2(a,a),Fraction(1,2))
uvterm=e_scale2(e_mul2(G["U"],G["V"]),Fraction(-1))

Bcheck={}
for label,e in [("half_a2",a2term),("minus_uv",uvterm),("lhs_total",lhsb)]:
    for m,c in sorted(e.items()):
        p,q=hodge_type(m)
        assert (p,q)==(2,2), (label,m,c,(p,q))
        Bcheck[label+"_"+json.dumps(list(m))]=["%d:%d"%(p,q),str(c)]

# sanity: u and v are (1,1); uv is (2,2)
assert hodge_type((0,0,0,1,0))==(1,1)
assert hodge_type((0,0,0,0,1))==(1,1)
assert hodge_type((0,0,0,1,1))==(2,2)
# sanity: the two summands combine to the total
assert e_add2(a2term,uvterm)==lhsb

print("RESULT: " + json.dumps({"A_identity":A_check,"B_hodge":Bcheck}, sort_keys=True))
