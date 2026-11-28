import json
# Weight bookkeeping: cohomological degree / 2 = weight.
# ell = t*a, c1 = t*b, c2 = t^2*c, c3 = t^3*d ; t tracks the weight.
S = PolynomialRing(QQ, 'a,b,c,d')
a, b, c, d = S.gens()
T = PolynomialRing(S, 't')
t = T.gen()

ch_v  = T(2) + t*T(b) + (T(b)**2/2 - T(c))*t**2 + (T(b)**3/6 - T(b)*T(c)/2 + T(d)/2)*t**3
ch_vd = T(2) - t*T(b) + (T(b)**2/2 - T(c))*t**2 + (-T(b)**3/6 + T(b)*T(c)/2 - T(d)/2)*t**3
ch_L  = T(1) + t*T(a) + (T(a)**2/2)*t**2
e     = T(1) - t*T(a)/2 + (T(a)**2/8)*t**2 - (T(a)**3/48)*t**3

D = ch_L*ch_vd - ch_v      # ch([L]v^vee) - ch(v)
E = e*ch_v                 # e^{-ell/2} ch(v)

D1, D2, D3 = D[1], D[2], D[3]
E1, E2, E3 = E[1], E[2], E[3]

# (1) The involution constraint in degree 2 forces c1 = ell:
assert D1 == 2*a - 2*b, D1
# (2) degree 4 of the difference vanishes exactly when c1 = ell:
assert D2 == a**2 - a*b, D2
assert D2.subs(b=a) == 0
# (3) with c1 = ell, the residual degree-6 constraint from ch([L]v^vee)=ch(v):
assert D3.subs(b=a) == -a**3/3 - d, D3.subs(b=a)
# (4) e^{-ell/2} ch(v) with c1 = ell:
assert E1.subs(b=a) == 0, E1.subs(b=a)          # H^2 component vanishes
assert E2.subs(b=a) == a**2/4 - c, E2.subs(b=a) # H^4 component = ell^2/4 - c2
assert E3.subs(b=a) == d/2, E3.subs(b=a)        # H^6 component = c3/2
print("D1 =", D1)
print("D2 =", D2)
print("D3|b=a =", D3.subs(b=a))
print("E1|b=a =", E1.subs(b=a))
print("E2|b=a =", E2.subs(b=a))
print("E3|b=a =", E3.subs(b=a))
print("RESULT: " + json.dumps({"D1": "2a-2b", "D2": "a^2-ab", "D3_b=a": "-a^3/3-d",
                                "E1_b=a": "0", "E2_b=a": "a^2/4-c", "E3_b=a": "d/2",
                                "ok": True}, sort_keys=True))