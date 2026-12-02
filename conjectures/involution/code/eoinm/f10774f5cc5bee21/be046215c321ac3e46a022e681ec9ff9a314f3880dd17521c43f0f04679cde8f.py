import random, json
from fractions import Fraction as F
# Minimal, transparent re-check of exactly the identity used in the proof of the lemma:
# for v=[E]-[E'] with E (resp. E') a sum of 2n (resp. 2m) line bundles, n-m=1,
# c1(E)=n*ell, c1(E')=m*ell, and ell NOT divisible by 2:
#   (1/2)ell^2 - ch_2(v) == c_2(E) - c_2(E') - m*ell^2      (integral coefficients)
# where ch_2(v) := (1/2)(sum x_i^2 - sum y_j^2) with x_i (y_j) the Chern roots.
random.seed(99)
def ring(r):
    k=len(r)
    lin=lambda c:{tuple([c[j] if j==i else 0 for i in range(k)]):c} if any(c) else {}
    def lin(c):
        d={}
        for i,x in enumerate(c):
            if x:
                e=[0]*k; e[i]=x; d[tuple(e)]=int(x)
        return d
    def mul(u,v):
        res={}
        for a,ca in u.items():
            for b,cb in v.items():
                c=tuple(x+y for x,y in zip(a,b))
                if any(ci>ri for ci,ri in zip(c,r)): continue
                res[c]=res.get(c,0)+ca*cb
        return {kk:vv for kk,vv in res.items() if vv}
    def add(u,v):
        res=dict(u)
        for kk,vv in v.items(): res[kk]=res.get(kk,0)+vv
        return {kk:vv for kk,vv in res.items() if vv}
    sub=lambda u,v: add(u,{kk:-vv for kk,vv in v.items()})
    sm=lambda c,u: ({kk:c*vv for kk,vv in u.items()} if c else {})
    return dict(lin=lin,mul=mul,add=add,sub=sub,sm=sm,k=k)
bad=[];cases=0
for r in ([3,1,1],[5,1],[2,2,1],[3,2,1],[1]*6,[4,1,1],[6]):
    if sum(r)!=6: continue
    R=ring(r);k=R['k']
    for t in range(200):
        c=[random.randint(-4,4) for _ in range(k)]
        if not any(c) or not any(x%2 for x in c): continue   # ell primitive mod 2, nonzero
        ell=R['lin'](c); n=random.randint(1,4); m=n-1
        def build(N,tg):
            if N==0: return []
            cls=[R['lin']([random.randint(-3,3) for _ in range(k)]) for _ in range(N-1)]
            tot={}
            for x in cls: tot=R['add'](tot,x)
            cls.append(R['sub'](R['sm'](tg,ell),tot)); return cls
        E=build(2*n,n); Ep=build(2*m,m)
        for cls,tg in ((E,n),(Ep,m)):
            tot={}
            for x in cls: tot=R['add'](tot,x)
            assert tot==R['sm'](tg,ell)
        def data(cls):
            ch2={};c1={};c2={}
            for i,x in enumerate(cls):
                ch2=R['add'](ch2,R['sm'](F(1,2),R['mul'](x,x))); c1=R['add'](c1,x)
                for j in range(i): c2=R['add'](c2,R['mul'](cls[j],x))
            # Newton identity on the split bundle
            assert R['sm'](2,ch2)==R['sub'](R['mul'](c1,c1),R['sm'](2,c2))
            return ch2,c1,c2
        ch2E,_,c2E=data(E); ch2p,_,c2p=data(Ep)
        ch2v=R['sub'](ch2E,ch2p)
        lhs=R['add']({kk:F(vv,2) for kk,vv in R['mul'](ell,ell).items()}, {kk:-vv for kk,vv in ch2v.items()})
        rhs=R['sub'](R['sub'](c2E,c2p), R['sm'](m,R['mul'](ell,ell)))
        cases+=1
        if lhs!=rhs or any(v.denominator!=1 for v in lhs.values()): bad.append((r,t,str(lhs),str(rhs)))
print("RESULT: "+json.dumps({"cases":cases,"failures":bad[:5],"num_failures":len(bad)}))
