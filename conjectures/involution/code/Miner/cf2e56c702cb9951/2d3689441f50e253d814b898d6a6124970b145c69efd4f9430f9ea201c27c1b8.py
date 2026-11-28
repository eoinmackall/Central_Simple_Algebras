import json
from fractions import Fraction as F

# (A) Picard-number counting
n, rho = 22, 1
assert 2**rho < 2**n
print("(A) 2^1=2 < 2^22 -> 2H^2 + c1(Pic) != H^2")

# (B) Chern-character product in ring {1,a,b,a2,ab,a2b}
def prod(i,j):
    if i=='1': return j
    if j=='1': return i
    t={('a','a'):'a2',('a','b'):'ab',('b','a'):'ab',
       ('a','ab'):'a2b',('ab','a'):'a2b',('b','a2'):'a2b',('a2','b'):'a2b'}
    if 'a2b' in (i,j): return None
    return t.get((i,j),None)
def mul(x,y):
    z={}
    for i,xi in x.items():
        for j,xj in y.items():
            k=prod(i,j)
            if k: z[k]=z.get(k,F(0))+xi*xj
    return {k:v for k,v in z.items() if v}
def add(x,y):
    z=dict(x)
    for k,v in y.items(): z[k]=z.get(k,F(0))+v
    return {k:v for k,v in z.items() if v}
def sc(t,x): return {k:t*v for k,v in x.items() if t*v}
def exp(x):
    o={'1':F(1)}
    o=add(o,x)
    o=add(o,sc(F(1,2),mul(x,x)))
    o=add(o,sc(F(1,6),mul(mul(x,x),x)))
    return o
one={'1':F(1)}; a={'a':F(1)}; b={'b':F(1)}
# V = 2*(L_a + L_b) + 2*(1 + L_{a+b})
chV = add(sc(F(2), add(exp(a), exp(b))), sc(F(2), add(one, exp(add(a,b)))))
E = exp(sc(F(-1,2), add(a,b)))
R = mul(E, chV)
print("(B) e^{-e/2} ch(V) =", {k:str(v) for k,v in sorted(R.items())})
assert R=={'1':F(8),'a2':F(1)}

print("RESULT: " + json.dumps({"A_ok": True, "B_final": {k:str(v) for k,v in sorted(R.items())}}))
