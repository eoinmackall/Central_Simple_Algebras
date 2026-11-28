import json
# Cross-check the arithmetic of the two cited component formulas (c031bb, 26f0da)
# against the direct expansion, using the same weight bookkeeping.
S = PolynomialRing(QQ, 'a,b,c,d')
a, b, c, d = S.gens()
T = PolynomialRing(S, 't')
t = T.gen()
ch2 = b**2/2 - c            # ch_2(v), weight 2
ch3 = b**3/6 - b*c/2 + d/2  # ch_3(v), weight 3
r = 2
# c031bb formula: ch_2 - (r/8)*ell^2 ; 26f0da formula: ch_3 - ell*ch_2/2 + (r/24)*ell^3
F4 = ch2 - (r/8)*a**2
F6 = ch3 - (a*ch2)/2 + (r/24)*a**3
# Direct: e^{-ell/2} ch(v) = (1 - ell/2 + ell^2/8 - ell^3/48)(2 + c1 + ch2 + ch3)
E = (1 - t*a/2 + (t*a)**2/8 - (t*a)**3/48) * (2 + t*b + ch2*t**2 + ch3*t**3)
assert F4.subs(b=a) == E[2].subs(b=a)
assert F6.subs(b=a) == E[3].subs(b=a)
print("F4|b=a =", F4.subs(b=a))
print("F6|b=a =", F6.subs(b=a))
print("RESULT: " + json.dumps({"F4": "ell^2/4 - c2 under c1=ell",
                                "F6": "c3/2 under c1=ell", "consistent": True}, sort_keys=True))