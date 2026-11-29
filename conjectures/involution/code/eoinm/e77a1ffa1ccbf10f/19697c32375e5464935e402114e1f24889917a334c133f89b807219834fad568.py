import json
from fractions import Fraction
# Final consistency re-check of the two summands' Hodge types and the identity.
def mon_mul(m1,m2):
    a1,u1,v1=m1; a2,u2,v2=m2
    return None if (u1+u2>1 or v1+v2>1) else (a1+a2,u1+u2,v1+v2)
def eadd(e1,e2):
    o=dict(e1)
    for m,c in e2.items(): o[m]=o.get(m,Fraction(0))+c
    return {m:c for m,c in o.items() if c}
def emul(e1,e2):
    o={}
    for m1,c1 in e1.items():
        for m2,c2 in e2.items():
            m=mon_mul(m1,m2)
            if m is not None: o[m]=o.get(m,Fraction(0))+c1*c2
    return {m:c for m,c in o.items() if c}
def escale(e,c): return {m:c*x for m,x in e.items() if c*x}
A={(1,0,0):1}; U={(0,1,0):1}; V={(0,0,1):1}
ell=eadd(eadd(A,U),V)
lhs=eadd(escale(emul(ell,ell),Fraction(1,2)), escale(emul(eadd(U,V),ell),-1))
rhs=eadd(escale(emul(A,A),Fraction(1,2)), escale(emul(U,V),-1))
assert lhs==rhs
print("RESULT: "+json.dumps({"lhs":{json.dumps(m):str(c) for m,c in sorted(lhs.items())},
                             "rhs":{json.dumps(m):str(c) for m,c in sorted(rhs.items())}}))
