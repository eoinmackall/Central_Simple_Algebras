import json, itertools

# Each u_i has three Hodge pieces of fixed types (summands of H^2): (2,0),(1,1),(0,2)
pieces = [(2,0),(1,1),(0,2)]

def add_type(t1,t2):
    return (t1[0]+t2[0], t1[1]+t2[1])

# labels
labels = {(2,0):"(2,0)",(1,1):"(1,1)",(0,2):"(0,2)"}

# coefficients on the (2,0) piece: alpha_i * Omega_i ; on (0,2) piece: beta_i * conj(Omega_i)
# Build the nine terms p_1^*u_1 cup p_2^*u_2, each of pure type add_type(t1,t2).
terms = []
for t1 in pieces:
    for t2 in pieces:
        ty = add_type(t1,t2)
        terms.append((t1,t2,ty))

table = sorted(terms, key=lambda x:(x[2],x[0],x[1]))
print("Nine terms (u1-piece, u2-piece) -> Hodge type of p_1^*u_1 cup p_2^*u_2 term:")
for t1,t2,ty in table:
    print(f"  {labels[t1]} x {labels[t2]}  ->  {ty}")

# Which terms are (4,0) and which are (0,4)?
is40 = [ (t1,t2) for t1,t2,ty in terms if ty==(4,0) ]
is04 = [ (t1,t2) for t1,t2,ty in terms if ty==(0,4) ]
print("type (4,0) terms:", [ (labels[a],labels[b]) for a,b in is40 ])
print("type (0,4) terms:", [ (labels[a],labels[b]) for a,b in is04 ])

# Assertions: exactly one (4,0) = (2,0)x(2,0); exactly one (0,4) = (0,2)x(0,2)
assert is40 == [( (2,0),(2,0) )], is40
assert is04 == [( (0,2),(0,2) )], is04

# Confirm no other term is (4,0) or (0,4): the other 7 are (3,1),(2,2),(1,3)
rest = [ ty for t1,t2,ty in terms if (t1,t2) not in (is40+is04) ]
assert sorted(rest) == sorted([(3,1),(2,2),(1,3),(2,2),(3,1),(2,2),(1,3)]), rest

# Coefficient check: (4,0) term = alpha_1*alpha_2 * p_1^*O_1 cup p_2^*O_2
# (0,4) term = beta_1*beta_2 * p_1^*conjO_1 cup p_2^*conjO_2
print("coefficient(4,0)=alpha_1*alpha_2 ; coefficient(0,4)=beta_1*beta_2")

result = {
  "table": [ [labels[a],labels[b],list(ty)] for a,b,ty in table ],
  "only_40": labels[(2,0)]+" x "+labels[(2,0)],
  "only_04": labels[(0,2)]+" x "+labels[(0,2)],
  "other_types": sorted(rest)
}
print("RESULT: " + json.dumps(result, sort_keys=True))
