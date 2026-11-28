from fractions import Fraction
import random, json, itertools

# ---- exact exterior algebra over Q on letters ('z',i) (type (1,0)) and ('w',i) (type (0,1)) ----
def sgn(word):
    inv = 0
    for i in range(len(word)):
        for j in range(i+1, len(word)):
            if word[i] > word[j]:
                inv += 1
    return -1 if inv % 2 else 1

def mul(m1, m2):
    for x in m1:
        if x in m2:
            return None
    w = list(m1) + list(m2)
    return (sgn(w), tuple(sorted(w)))

class E(object):
    def __init__(self, d=None):
        self.d = {}
        if d:
            for k, v in d.items():
                if v != 0:
                    self.d[k] = v
    def add(self, o):
        r = dict(self.d)
        for k, v in o.d.items():
            r[k] = r.get(k, Fraction(0)) + v
            if r[k] == 0:
                del r[k]
        return r and E(r) or E(r)
    def scale(self, c):
        return E({k: v * c for k, v in self.d.items() if v * c != 0})
    def mul(self, o):
        r = E()
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                res = mul(k1, k2)
                if res is None:
                    continue
                s, m = res
                r = r.add(E({m: v1 * v2 * s}))
        return r
    def __eq__(self, o):
        return self.d == o.d

def mono(*letters):
    return E({tuple(sorted(letters)): Fraction(1)})

Z = [('z', i) for i in range(4)]
W = [('w', i) for i in range(4)]

Om1, bOm1 = mono(Z[0], Z[1]), mono(W[0], W[1])
Om2, bOm2 = mono(Z[2], Z[3]), mono(W[2], W[3])

def type_of(m):
    p = sum(1 for c in m if c[0] == 'z')
    return (p, len(m) - p)

def component(x, pq):
    return E({m: v for m, v in x.d.items() if type_of(m) == pq})

# ---------- (0) exhaustive bidegree bookkeeping for the 9 cells ----------
cells = []
for (a, b) in [(2, 0), (1, 1), (0, 2)]:
    for (c, d) in [(2, 0), (1, 1), (0, 2)]:
        cells.append(((a, b), (c, d), (a + c, b + d)))
tab40 = [((ab), (cd)) for ab, cd, pq in cells if pq == (4, 0)]
tab04 = [((ab), (cd)) for ab, cd, pq in cells if pq == (0, 4)]
tab22 = [((ab), (cd)) for ab, cd, pq in cells if pq == (2, 2)]
tab31 = [((ab), (cd)) for ab, cd, pq in cells if pq == (3, 1)]
tab13 = [((ab), (cd)) for ab, cd, pq in cells if pq == (1, 3)]
assert tab40 == [((2, 0), (2, 0))], tab40
assert tab04 == [((0, 2), (0, 2))], tab04
assert tab22 == [((2, 0), (0, 2)), ((1, 1), (1, 1)), ((0, 2), (2, 0))], tab22
assert tab31 == [((2, 0), (1, 1)), ((1, 1), (2, 0))], tab31
assert tab13 == [((1, 1), (0, 2)), ((0, 2), (1, 1))], tab13
assert sorted(set(str(p) for _, _, p in cells)) == ["(0, 4)", "(1, 3)", "(2, 2)", "(3, 1)", "(4, 0)"]
# no cell has type (2,2) coming from (1,1)x(0,2):
assert ((1, 1), (0, 2)) in tab13 and ((1, 1), (0, 2)) not in tab22

# ---------- (1) randomised exact check of every Hodge component ----------
def rand():
    return Fraction(random.randint(-7, 7), random.choice([1, 2, 3, 5]))

random.seed(20240518)
trials = 0
for t in range(200):
    a1, b1, a2, b2 = rand(), rand(), rand(), rand()
    c = {(i, j): rand() for i in (0, 1) for j in (0, 1)}
    d = {(i, j): rand() for i in (2, 3) for j in (2, 3)}
    v1 = E(); v2 = E()
    for (i, j), val in c.items():
        v1 = v1.add(mono(Z[i], W[j]).scale(val))
    for (i, j), val in d.items():
        v2 = v2.add(mono(Z[i], W[j]).scale(val))
    u1 = Om1.scale(a1).add(v1).add(bOm1.scale(b1))
    u2 = Om2.scale(a2).add(v2).add(bOm2.scale(b2))
    prod = u1.mul(u2)                      # = p1^*u1 cup p2^*u2, S1 letters first

    # corner claims of the lemma
    assert component(prod, (4, 0)) == Om1.mul(Om2).scale(a1 * a2)
    assert component(prod, (0, 4)) == bOm1.mul(bOm2).scale(b1 * b2)
    # corrected non-corner components (fixing the earlier bidegree error)
    assert component(prod, (2, 2)) == Om1.mul(bOm2).scale(a1 * b2).add(v1.mul(v2)).add(bOm1.mul(Om2).scale(b1 * a2))
    assert component(prod, (3, 1)) == Om1.mul(v2).scale(a1).add(v1.mul(Om2).scale(a2))
    assert component(prod, (1, 3)) == bOm1.mul(v2).scale(b1).add(v1.mul(bOm2).scale(b2))
    assert component(prod, (4, 0)).add(component(prod, (3, 1))).add(component(prod, (2, 2)))\
           .add(component(prod, (1, 3))).add(component(prod, (0, 4))) == prod
    # the (1,1)x(0,2) term really is (1,3), not (2,2):
    assert component(v1.mul(bOm2), (1, 3)) == v1.mul(bOm2) and component(v1.mul(bOm2), (2, 2)) == E()
    trials += 1

print("RESULT: " + json.dumps({
    "trials": trials, "all_asserts_passed": True, "seed": 20240518,
    "cells_landing_in_(4,0)": [str(x) for x in tab40],
    "cells_landing_in_(0,4)": [str(x) for x in tab04],
    "cells_landing_in_(2,2)": [str(x) for x in tab22],
    "cells_landing_in_(3,1)": [str(x) for x in tab31],
    "cells_landing_in_(1,3)": [str(x) for x in tab13]}))
