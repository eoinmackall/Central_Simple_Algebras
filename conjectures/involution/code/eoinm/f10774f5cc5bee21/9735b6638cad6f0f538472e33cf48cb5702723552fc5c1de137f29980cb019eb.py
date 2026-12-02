import itertools, json, random

# Small exact arithmetic check of the ring-theoretic reduction used in the proof:
# H2 = Z^2 with basis g1,g2, H4 = Z^3 with basis e1,e2,e3, cup a symmetric Z-bilinear
# map H2 x H2 -> H4 (extended so that classes of degree >=5 vanish), rho = mod-2 reduction.
# Claim checked: if rho(c) = rho(a)^2 + rho(l)*rho(a) with c = a^2 + a.l + 2x in H4,
# and t.(p.q) is even for all p,q in H2, then t.c is even.
random.seed(7)
cases = 0
for trial in range(30):
    A = [[[0]*3 for _ in range(2)] for __ in range(2)]
    for i in range(2):
        for j in range(i,2):
            for k in range(3):
                v = random.randint(-3,3)
                A[i][j][k] = A[j][i][k] = v
    t = [random.randint(-3,3) for _ in range(3)]
    def cup(P,Q): return [sum(P[i]*Q[j]*A[i][j][k] for i in range(2) for j in range(2)) for k in range(3)]
    def deg(Z4):  return sum(t[k]*Z4[k] for k in range(3))
    # hypothesis (2) tested on the generating pairs of g1,g2 (bilinearity => all pairs)
    hyp = all(deg(cup(p,q)) % 2 == 0 for p in itertools.product([0,1],repeat=2)
                                      for q in itertools.product([0,1],repeat=2))
    pairs = list(itertools.product([-2,-1,0,1,2],repeat=2))
    for a in pairs:
        for l in pairs:
            for x in [[0,0,0],[1,0,0],[0,1,0],[0,0,1],[3,-2,5]]:
                c = [cup(a,a)[k] + cup(a,l)[k] + 2*x[k] for k in range(3)]
                if not hyp:
                    continue
                assert deg(c) % 2 == 0, (trial,a,l,x,c,deg(c))
                cases += 1
                # also verify the mod 2 identity rho(c) = rho(a)^2 + rho(l)rho(a) holds on nose
                assert [deg(c) % 2] == [(deg(cup(a,a)) + deg(cup(a,l))) % 2]
print("cases:", cases)
print("RESULT: " + json.dumps({"cases": cases, "all_even": True}))