import json

# Hodge-decomposition facts that make the Hodge condition automatic.
h = {(2,0):1,(0,2):1,(1,1):20}
b2 = sum(h.values()); assert b2 == 22

types_p4 = [(p,q) for p in range(3) for q in range(3) if p+q==4]
assert types_p4 == [(2,2)]

# existence of lambda: need 2^{rho} < 2^{22} for the non-containment in 2H^2 + Pic,
# which holds for any rho < 22.
for rho in [1, 2, 21]:
    assert 2**rho < 2**22

print("b2(K3) =", b2, "; H^4(S,C) types =", types_p4)
print("RESULT: " + json.dumps({"b2": 22, "H4_types": types_p4, "exists_for_rho_lt_22": True}))
