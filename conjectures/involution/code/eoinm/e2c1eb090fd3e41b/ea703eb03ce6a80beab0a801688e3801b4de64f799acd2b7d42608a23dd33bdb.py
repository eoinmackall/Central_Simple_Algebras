# Double-check the exact formal identity with distinct symbols for a^2, a*b, b^2,
# imposing graded commutativity b*a = + a*b (degree 2 x 2) and b^2 = 0.
import sympy as sp, json
A, B, C = sp.symbols('A B C')  # A = a^2, B = a*b, C = b^2
# expansion (a+b)^2 = a^2 + a*b + b*a + b^2 ; b*a = (+1)*B ; b^2 = C
lhs = A + B + B + C
rhs = A + 2*B          # p^*(lambda^2) + 2 p^*lambda q^*mu, with b^2 = 0 i.e. C -> 0
assert sp.simplify(lhs.subs(C, 0) - rhs) == 0
# also verify the sign claim directly
assert (-1)**(2*2) == 1
print("RESULT: " + json.dumps({"lhs": str(lhs), "rhs": str(rhs), "sign": 1, "equal": True}, sort_keys=True))
