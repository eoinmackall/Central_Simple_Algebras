import json

# Corrected Hodge structures (previous script wrongly used b_3(S)=2 for the K3).
# S: smooth projective K3 surface, complex dimension 2.
#   Standard K3 facts: c_1(T_S)=0, c_2(T_S)=e(S)=24, omega_S trivial, h^0(O_S)=1.
#   Noether: chi(O_S) = (c_1^2+c_2)/12 = 2; Serre duality: h^2(O_S)=h^0(omega_S)=1,
#   hence h^1(O_S)=2-1-1=0, so b_1=0; Poincare duality: b_3=b_1=0; then
#   e(S)=b_0-b_1+b_2-b_3+b_4=24 gives b_2=22; h^{2,0}=h^0(omega_S)=1.
H_S = {
  0: {(0,0):1},
  1: {},                                # H^1(S,C)=0
  2: {(2,0):1, (1,1):20, (0,2):1},
  3: {},                                # H^3(S,C)=0
  4: {(2,2):1},
}
# E: elliptic curve, complex dimension 1: H^k(E,C)=0 for k>=3;
#   H^1 = H^{1,0} directsum H^{0,1} (1 each); H^2 = H^{1,1} (1).
H_E = {
  0: {(0,0):1},
  1: {(1,0):1, (0,1):1},
  2: {(1,1):1},
}
def getH(fac, d):
    return fac.get(d, {})

# Kunneth: H^4(X,C) = directsum_{a+b=4} H^a(S,C) x H^b(E,C); Hodge types add.
bytype = {}
for a in range(5):
    for b in range(5):
        if a + b != 4:
            continue
        for (p1,q1),d1 in getH(H_S,a).items():
            for (p2,q2),d2 in getH(H_E,b).items():
                t = (p1+p2,q1+q2)
                bytype[t] = bytype.get(t,0) + d1*d2

total = sum(bytype.values())
# Betti cross-check: b_4(X) = sum_{a+b=4} b_a(S) b_{4-a}(E)
bS = {0:1, 1:0, 2:22, 3:0, 4:1}
bE = {0:1, 1:2, 2:1}
b4 = sum(bS.get(a,0)*bE.get(4-a,0) for a in range(5))
assert bytype == {(2,2):21, (3,1):1, (1,3):1}
assert total == 23 and b4 == total
assert bytype.get((4,0),0) == 0 and bytype.get((0,4),0) == 0

# Direct Kunneth check of H^{4,0}(X,C)=H^{0,4}(X,C)=0
h40 = sum(getH(H_S,a).get((a,0),0)*getH(H_E,b).get((b,0),0) for a in range(5) for b in range(5) if a+b==4)
h04 = sum(getH(H_S,a).get((0,a),0)*getH(H_E,b).get((0,b),0) for a in range(5) for b in range(5) if a+b==4)
assert h40 == 0 and h04 == 0

print("Kunneth H^4(X,C) by Hodge type (type:dim):", dict(sorted(bytype.items())))
print("total complex dim H^4(X,C):", total, " b4(X) via Betti numbers:", b4)
print("dim H^{4,0}(X,C):", h40, " dim H^{0,4}(X,C):", h04)
print("RESULT:", json.dumps({"types": {str(k): v for k, v in sorted(bytype.items())}, "total": total, "b4": b4, "h40": h40, "h04": h04}, sort_keys=True))
