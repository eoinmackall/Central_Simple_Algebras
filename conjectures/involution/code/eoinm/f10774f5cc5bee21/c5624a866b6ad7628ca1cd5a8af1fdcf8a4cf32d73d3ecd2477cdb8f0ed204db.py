import json, random

# ---------------------------------------------------------------------------
# Exact model of H^*(Y) = H^*(S)[eta]/(eta^3), Y = S x P^2, S a K3 surface with
# NS(S) = Z h, and of integration over the divisor X of class p^*h + 2 eta:
#      int_X i^*(gamma) = int_Y gamma * (p^*h + 2 eta).
# Basis of H^2(S): h, lam, t  with pairings h.lam = 0, h.t, lam.t = m (from the
# K3 lattice data: the lattice is even so h.h, lam.lam, t.t are even).
# ---------------------------------------------------------------------------
GGRAM={}
def setgram(d,a,b,m,hl,ht):
    global GGRAM
    GGRAM={(0,0):2*d,(1,1):2*a,(2,2):2*b,(1,2):m,(2,1):m,(0,1):hl,(1,0):hl,(0,2):ht,(2,0):ht}
def pairvec(u,v):
    return sum(u[i]*v[j]*GGRAM[(i,j)] for i in range(3) for j in range(3))

class SC:                                   # class of H^*(S)
    def __init__(s,a0=0,v=(0,0,0),a4=0): s.a0=a0; s.v=tuple(v); s.a4=a4
    def __add__(s,o): return SC(s.a0+o.a0, tuple(x+y for x,y in zip(s.v,o.v)), s.a4+o.a4)
    def scale(s,n): return SC(n*s.a0, tuple(n*x for x in s.v), n*s.a4)
    def __neg__(s): return s.scale(-1)
    def __sub__(s,o): return s+(-o)
    def __mul__(s,o):
        deg_s = 0 if (s.a0 or s.v==(0,0,0)) and s.a4==0 and s.a0!=0 else (4 if s.a4 and not s.a0 and s.v==(0,0,0) else 2)
        if s.a0 and not s.v!=(0,0,0) and s.a4==0: deg_s=0
        elif s.a4 and not s.a0 and s.v==(0,0,0): deg_s=4
        else: deg_s=2
        if o.a0 and not o.v!=(0,0,0) and o.a4==0: deg_o=0
        elif o.a4 and not o.a0 and o.v==(0,0,0): deg_o=4
        else: deg_o=2
        if deg_s==0: return o.scale(s.a0)
        if deg_o==0: return s.scale(o.a0)
        if deg_s==4 or deg_o==4: return SC()          # degree >=6 on a surface, or 8
        return SC(0,(0,0,0), pairvec(s.v,o.v))        # both of degree 2
    def __repr__(s): return f"({s.a0},{s.v},{s.a4})"

class YC:                                   # class of H^*(Y) = H^*(S)[eta]/(eta^3)
    def __init__(s,parts): s.parts=list(parts)
    def __add__(s,o): return YC([a+b for a,b in zip(s.parts,o.parts)])
    def scale(s,n): return YC([p.scale(n) for p in s.parts])
    def __neg__(s): return s.scale(-1)
    def __sub__(s,o): return s+(-o)
    def __mul__(s,o):
        r=[SC(),SC(),SC()]
        for i in range(3):
            for j in range(3):
                if i+j<=2: r[i+j]=r[i+j]+s.parts[i]*o.parts[j]
        return YC(r)
def pS(c): return YC([c,SC(),SC()])
def etaPow(m):
    v=[SC(),SC(),SC()]
    if m<=2: v[m]=SC(1)
    return YC(v)
def intY(y): return y.parts[2].a4

hv=lambda: SC(0,(1,0,0)); lv=lambda: SC(0,(0,1,0)); tv=lambda: SC(0,(0,0,1))

random.seed(20240517)
checks={'9271dd':0,'247553':0,'trilinear':0,'parity':0}
cases=[]
for trial in range(80):
    d=random.randint(-6,6)+1; a=random.randint(-5,5); b=random.randint(-5,5)
    m=random.choice([1,-1,3,-5,7,-9]); hl=random.randint(-3,3); ht=random.randint(-3,3)
    setgram(d,a,b,m,hl,ht)
    hY=pS(hv()); lamY=pS(lv()); tY=pS(tv()); e=etaPow(1); clX=hY+e.scale(2)
    for A in [(1,0,0),(0,1,0),(0,0,1),(2,-1,3)]:
        for M in [(1,0,0),(0,1,0),(0,0,1),(-4,2,1)]:
            lhs=intY(pS(SC(0,A))*pS(SC(0,M))*e*clX); rhs=2*pairvec(A,M)
            assert lhs==rhs,("9271dd",A,M,lhs,rhs); checks['9271dd']+=1
    if ht==0:
        ell=lamY+e
        lhs=intY(tY*ell*ell*clX); rhs=4*pairvec((0,0,1),(0,1,0))
        assert lhs==rhs,("247553",lhs,rhs); checks['247553']+=1
    for (aS,k,bS,j) in [((1,0,0),0,(0,1,0),1),((0,1,0),2,(1,1,0),-3),((1,2,3),1,(0,0,5),4),
                        ((0,0,1),-1,(2,0,0),0),((1,1,1),7,(-2,3,4),-5)]:
        A=pS(SC(0,aS))+e.scale(k); B=pS(SC(0,bS))+e.scale(j)
        lhs=intY(tY*A*B*clX)
        rhs=2*j*pairvec((0,0,1),aS)+2*k*pairvec((0,0,1),bS)+k*j*pairvec((0,0,1),(1,0,0))
        assert lhs==rhs,("trilinear",aS,k,bS,j,lhs,rhs); checks['trilinear']+=1
    if ht==0 and m%2==1:
        ell=lamY+e
        q=intY(tY*ell*ell*clX)
        assert q%4==0 and (q//4)%2==1,("oddquarter",q,m); checks['parity']+=1
        for (aS,k) in [((1,0,0),0),((0,1,0),1),((2,-3,4),-2),((0,0,1),5),((1,1,0),3)]:
            A=pS(SC(0,aS))+e.scale(k)
            c2=A*(ell-A)
            val=intY(tY*c2*clX)
            assert val%2==0,("even",aS,k,val)
            assert val != q//4
        cases.append((d,a,b,m,hl,ht,q))

out=dict(checks=checks,num_cases=len(cases),seed=20240517,example=cases[0])
print("RESULT: "+json.dumps(out,sort_keys=True))
