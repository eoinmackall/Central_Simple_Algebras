
import json, math, random
random.seed(20240517)

def in_2A_plus_B(a):
    # a: tuple in Z^n = coefficient of the p^*H^2(S,Z)-summand; second summand is Z (always absorbable)
    return all(c % 2 == 0 for c in a)

n = 22
ok = True
checked_primitive = 0
checked_nonprim = 0
for trial in range(20000):
    v = [random.randint(-5, 5) for _ in range(n)]
    g = 0
    for x in v: g = math.gcd(g, abs(x))
    if g != 1:
        continue
    checked_primitive += 1
    # (v, 1) in 2A + Z  <=>  v in 2A; a primitive v is never in 2A, so membership must fail
    if in_2A_plus_B(v):
        ok = False
        print("FAIL", v)
        break
    # non-primitive v = 2w must be in 2A, so (v,1) must be in 2A + Z
    w = [random.randint(-3, 3) for _ in range(n)]
    v2 = [2*x for x in w]
    assert in_2A_plus_B(v2)
    checked_nonprim += 1

print("RESULT: " + json.dumps({"reduction_holds": ok, "primitive_vectors_checked": checked_primitive, "nonprimitive_checked": checked_nonprim, "seed": 20240517}, sort_keys=True))
