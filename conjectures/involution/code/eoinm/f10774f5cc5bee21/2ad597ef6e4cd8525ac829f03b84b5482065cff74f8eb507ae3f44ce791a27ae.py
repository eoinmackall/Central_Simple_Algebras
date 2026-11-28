import sympy as sp
import json

# Work over the free commutative ring Z[la] with la a central indeterminate standing for
# the local generator of L (so "nondegenerate up to a unit of the structure sheaf" = the
# Gram matrix has determinant a unit times la^4, here la^4 since la is invertible as a
# local frame of a line bundle).
la = sp.symbols('la')

# Basis of V: e1,e2 ; omega = e1^e2 ; alpha(omega) = la.
# psi: V -> V^* otimes det V,  psi(v)(w) = alpha(v wedge w).
# Matrix of psi in basis (e1,e2) / dual basis (e1*,e2*) times omega:
# psi(e1)(e1)=0, psi(e1)(e2)=+1  -> row for e1: (0, 1)
# psi(e2)(e1)=-1, psi(e2)(e2)=0  -> row for e2: (-1, 0)
J = sp.Matrix([[0,1],[-1,0]])
assert J.det() == 1          # psi is a fibre-wise isomorphism  (rank-2 wedge map)

# Basis of V (+) V : E1=(e1,0),E2=(e2,0),E3=(0,e1),E4=(0,e2)
# b((v,v'),(w,w')) = alpha(v wedge w') + alpha(w wedge v')
# Gram entry G_ij = b(E_i,E_j)/la  in Z.
G = sp.Matrix(4,4, lambda i,j: 0)
# v-part index 0,1 ; w'-part...  build explicitly:
# first summand alpha(v wedge w') : nonzero only for (E1,E4)=+1,(E2,E3)=-1
# second summand alpha(w wedge v'): (E4,E1)=+1,(E3,E2)=-1
G[0,3]=1; G[1,2]=-1; G[3,0]=1; G[2,1]=-1
assert G == G.T, "form not symmetric"
assert G.det() == 1, G.det()      # adjoint (V(+)V) -> (V(+))^* (x) L is a fibre-wise iso
# consistency with the block description [[0,J],[J^T,0]]
Z2 = sp.zeros(2,2)
H = Z2.row_join(J).col_join(J.T.row_join(Z2))
assert H == G

# fibre-wise check over an arbitrary commutative ring element-wise: symmetry of the formula
a1,a2,b1,b2,c1,c2,d1,d2 = sp.symbols('a1 a2 b1 b2 c1 c2 d1 d2')
v  = sp.Matrix([a1,a2]); vp = sp.Matrix([b1,b2])
w  = sp.Matrix([c1,c2]); wp = sp.Matrix([d1,d2])
alb = lambda x,y: x[0]*y[1]-x[1]*y[0]      # alpha(x wedge y)/la
lhs = sp.expand(alb(v,wp)+alb(w,vp))
rhs = sp.expand(alb(w,vp)+alb(v,wp))
assert lhs == rhs
# adjoint matrix applied: b((v,v'),-) =  psi(v')(v-part functional) + psi(v)(w'-part)
assert sp.simplify((sp.Matrix([v[0],v[1],vp[0],vp[1]]).T * la * G * sp.Matrix([w[0],w[1],wp[0],wp[1]]))[0]
                   - la*(alb(v,wp)+alb(w,vp))) == 0

result = {"psi_invertible": True, "gram_symmetric": True, "gram_det": str(G.det()),
          "rank": 4, "hyperbolic_block_form": "b((v,v'),(w,w'))=alpha(v^w')+alpha(w^v')"}
print("RESULT: " + json.dumps(result, sort_keys=True))
