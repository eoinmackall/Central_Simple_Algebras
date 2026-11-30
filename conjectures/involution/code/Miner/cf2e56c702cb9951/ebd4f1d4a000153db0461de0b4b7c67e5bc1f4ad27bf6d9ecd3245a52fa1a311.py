import json
# Sanity-check the coefficient arithmetic of the final formula symbolically.
import sympy as sp
r = sp.symbols('r', integer=True)
# non-(2,2) ch_2 = (r/8) * (2*p^*(l20+l02) q*mu)  -> coefficient of the base class
ch2 = sp.Rational(1,8)*r*2
# 2*ch2 = (r^2/4)*2 - 2*c2coef  =>  c2coef = (r^2/4*2 - 2*ch2)/2
c2coef = (sp.Rational(1,4)*r**2*2 - 2*ch2)/2
print(sp.simplify(c2coef - r*(r-1)/4))
assert sp.simplify(c2coef - r*(r-1)/4) == 0
print("RESULT:", json.dumps({"c2 coefficient simplified": str(sp.simplify(c2coef))}))
