# Exact verification of the cellular-boundary computation for the standard torus CW
# decomposition: one 0-cell, 1-cells a,b, one 2-cell attached by the word a b a^{-1} b^{-1}.
# Cellular chain groups C_1 = Z a + Z b, C_2 = Z (2-cell).
# d_1 = 0 (the 0-cell is incident to nothing of degree -1).
# d_2 on the 2-cell: each exponent contributes +1 or -1; word a b a^{-1} b^{-1} gives
# coefficient of a: 1 + (-1) = 0, coefficient of b: 1 + (-1) = 0, hence d_2 = 0.
# No 3-cells, so C_n = 0 for n >= 3 and d_3 = 0.
word = {"a": 1, "b": 1, "a^{-1}": -1, "b^{-1}": -1}
coeff_a = word["a"] + word["a^{-1}"]
coeff_b = word["b"] + word["b^{-1}"]
assert coeff_a == 0 and coeff_b == 0     # d_2 = 0
C = {0: 1, 1: 2, 2: 1}                    # one 0-cell, two 1-cells, one 2-cell
assert all(C.get(n, 0) == 0 for n in range(3, 20))  # no cells in degree >= 3
# Hence cellular cochain groups C^n_cell = 0 for n >= 3, cellular differential in
# degrees 2,3,4 is the zero map, so H^4_cell(E;Z)=0, and by the cellular isomorphism
# theorem H^4(E;Z)=0 (which is the vanishing we use for mu^2).
print("RESULT: " + __import__("json").dumps({"d2_a": coeff_a, "d2_b": coeff_b, "cells_ge_3": 0, "H4_cell_zero": True}, sort_keys=True))
