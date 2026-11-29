import json, random
from itertools import product
from fractions import Fraction

E = [(A, B) for A in range(-4, 5) for B in range(-4, 5) if (A + B) % 2 == 1]
assert len(E) == 40                      # 5even*4odd + 4odd*5even

# (1) parametrisation: (A+iB)/2 = m + n*tau - 1/2,  n = B, m = (A+B+1)/2
for A, B in E:
    m = (A + B + 1) // 2; n = B
    assert Fraction(2*m - n - 1, 2) == Fraction(A, 2) and Fraction(n, 2) == Fraction(B, 2)

def gauss(c, d):                          # P + iQ = 4*c*d
    A, B = c; C, D = d
    return (A*C - B*D, A*D + B*C)

# (2) every product of two such elements has P + Q odd
for c in E:
    for d in E:
        P, Q = gauss(c, d)
        assert (P + Q) % 2 == 1

small = [(A,B) for A in range(-2,3) for B in range(-2,3) if (A+B) % 2 == 1]
assert len(small) == 12

fails = 0; tested = 0
# r = 1, 2 : exhaustive over 'small', all coefficient tuples |n|<=2 with odd sum
for r in (1, 2):
    for ns in product(range(-2, 3), repeat=r):
        if sum(ns) % 2 == 0: continue
        for cs in product(small, repeat=r):
            for ds in product(small, repeat=r):
                SP = sum(n*gauss(c,d)[0] for n,c,d in zip(ns,cs,ds))
                SQ = sum(n*gauss(c,d)[1] for n,c,d in zip(ns,cs,ds))
                tested += 1
                if SP == 0 and SQ == 0: fails += 1
# r = 3 : exhaustive over 'small' with coefficient tuples summing oddly, |n|<=1
for ns in product(range(-1, 2), repeat=3):
    if sum(ns) % 2 == 0: continue
    for cs in product(small, repeat=3):
        for ds in product(small, repeat=3):
            SP = sum(n*gauss(c,d)[0] for n,c,d in zip(ns,cs,ds))
            SQ = sum(n*gauss(c,d)[1] for n,c,d in zip(ns,cs,ds))
            tested += 1
            if SP == 0 and SQ == 0: fails += 1

# (4) seeded random sweep for larger r
random.seed(12345)
rf = 0; rt = 0
for _ in range(300000):
    r = random.choice([4,5,6,8])
    ns = [random.randint(-5,5) for _ in range(r)]
    if sum(ns) % 2 == 0: continue
    cs = [random.choice(E) for _ in range(r)]
    ds = [random.choice(E) for _ in range(r)]
    SP = sum(n*gauss(c,d)[0] for n,c,d in zip(ns,cs,ds))
    SQ = sum(n*gauss(c,d)[1] for n,c,d in zip(ns,cs,ds))
    rt += 1
    if SP == 0 and SQ == 0: rf += 1

# (5) oddness of sum(n_j) is exactly what is used: with even sum vanishing occurs
n = (1, -1); c1, d1 = E[0], E[3]
assert sum(n) % 2 == 0
assert n[0]*gauss(c1,d1)[0] + n[1]*gauss(c1,d1)[0] == 0
assert n[0]*gauss(c1,d1)[1] + n[1]*gauss(c1,d1)[1] == 0

# (6) cross-check gauss against exact complex arithmetic via Fraction pairs
def cmul(x, y):
    a, b = Fraction(x[0],2), Fraction(x[1],2)
    c, d = Fraction(y[0],2), Fraction(y[1],2)
    return (a*c - b*d, a*d + b*c)
for c in E[:15]:
    for d in E[:15]:
        re, im = cmul(c, d)
        P, Q = gauss(c, d)
        assert re == Fraction(P,4) and im == Fraction(Q,4)

print("RESULT: " + json.dumps({"exhaustive_failures": fails, "exhaustive_tested": tested,
  "random_failures": rf, "random_tested": rt, "oddness_needed": True}))
