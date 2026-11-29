import json, random
from fractions import Fraction
tau = (Fraction(-1,2), Fraction(1,2))
def add(x,y): return (x[0]+y[0], x[1]+y[1])
def mul(x,y): return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])
def smul(k,x): return (Fraction(k)*x[0], Fraction(k)*x[1])
def zset(N):
    S=set()
    for m in range(-N,N+1):
        for n in range(-N,N+1):
            S.add(add(add(smul(m,(Fraction(1),Fraction(0))), smul(n,tau)), (Fraction(-1,2),Fraction(0))))
    return S
S = zset(4)                     # 81 elements of Z+Z*tau-1/2, done "by definition"
bad=[]
for x in sorted(S):
    A=2*x[0]; B=2*x[1]
    assert A.denominator==1 and B.denominator==1
    if (int(A)+int(B))%2==0: bad.append((int(A),int(B)))
assert not bad, bad[:5]
Sbig = zset(60); missing=[]
for A in range(-5,6):
    for B in range(-5,6):
        if (A+B)%2==1 and (Fraction(A,2),Fraction(B,2)) not in Sbig: missing.append((A,B))
assert not missing, missing
for x in S:
    for y in S:
        p=mul(x,y); P=4*p[0]; Q=4*p[1]
        assert P.denominator==1 and Q.denominator==1
        assert (int(P)+int(Q))%2==1
# exhaustive over a 25-element sub-box, r=1,2, all odd-sum n in {-2..2}^2
Sm = zset(2)                    # 25 elements
assert len(Sm)==25
ex=0; exf=0
for n1 in range(-2,3):
    for c1 in Sm:
        for d1 in Sm:
            if n1%2!=0:
                t=smul(n1,mul(c1,d1)); ex+=1
                if t==(Fraction(0),Fraction(0)): exf+=1
            for n2 in range(-2,3):
                if (n1+n2)%2==0: continue
                for c2 in Sm:
                    for d2 in Sm:
                        t=add(smul(n1,mul(c1,d1)), smul(n2,mul(c2,d2)))
                        ex+=1
                        if t==(Fraction(0),Fraction(0)): exf+=1
random.seed(7); fails=0; tested=0; Sl=sorted(S)
for r in (3,4,5,6,8):
    for _ in range(30000):
        ns=[random.randint(-7,7) for _ in range(r)]
        if sum(ns)%2==0: continue
        cs=[random.choice(Sl) for _ in range(r)]
        ds=[random.choice(Sl) for _ in range(r)]
        tot=(Fraction(0),Fraction(0))
        for n,c,d in zip(ns,cs,ds): tot=add(tot, smul(n, mul(c,d)))
        tested+=1
        if tot==(Fraction(0),Fraction(0)): fails+=1
print("RESULT: "+json.dumps({"step1_ok":True,"step2_ok":True,"exhaustive_tested":ex,
  "exhaustive_fails":exf,"rand_tested":tested,"rand_fails":fails}))
