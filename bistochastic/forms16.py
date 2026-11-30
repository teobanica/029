# find bistochastic forms of a real Hadamard H: b in T^N with |(Hb)_i| = sqrt(N); alternating projection + Newton polish
import sys, numpy as np
sys.path.insert(0,'.')
import matrices as m
k=int(sys.argv[1]); H=np.real(m.from_hex(m.HAD16[k])); N=16; rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
def solve(b):
    for it in range(20000):
        s=H@b; u=s/np.abs(s); bn=H.T@u; bn=bn/np.abs(bn)
        if np.linalg.norm(bn-b)<1e-14: break
        b=bn
    return b, np.max(np.abs(np.abs(H@b)-4))
sols=[]
for t in range(400):
    b,err=solve(np.exp(2j*np.pi*rng.random(N)))
    if err<1e-9:
        b=b/b[0]; s=H@b
        sols.append((b,s))
print(f"had16.{k}: {len(sols)}/400 random starts converged to exact bistochastic forms",flush=True)
# phases: test rationality with denominators up to 48
def ratdeg(theta,maxn=48,tol=1e-7):
    for n in range(1,maxn+1):
        if np.all(np.abs(theta*n-np.round(theta*n))<tol): return n
    return None
degs=[]
for b,s in sols:
    th=np.concatenate([np.angle(b),np.angle(s/s[0])])/(2*np.pi)
    degs.append(ratdeg(th))
from collections import Counter
print(" order of roots of unity needed (None = not a root of unity of order <=48):",Counter(degs))
# local dimension of the solution set at a solution: rank of Jacobian of |Hb|^2 wrt phases
b,s=sols[0]
def F(th): bb=np.exp(1j*th); return np.abs(H@bb)**2
th0=np.angle(b); eps=1e-6
J=np.array([(F(th0+eps*np.eye(N)[j])-F(th0-eps*np.eye(N)[j]))/(2*eps) for j in range(N)]).T
sv=np.linalg.svd(J,compute_uv=False)
print(" Jacobian singular values (16 equations, 16 phases):",np.round(sv,6))
print(" sample phases of b (in turns):",np.round(np.angle(sols[0][0])/(2*np.pi),6))
