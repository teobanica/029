# Exact complete search: columns of a +-1 Hadamard H (N=16) multiplied by v in mu_6, all row sums in 4*mu_6.
# v = x + y w, x,y in {0,+-1}^N; allowed (x_j,y_j): (1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)   [1,-1,w,-w,w^2,-w^2]
# row sums (Hx)_i + (Hy)_i w must be 4*unit: allowed ((Hx)_i,(Hy)_i)/4 in the same 6 pairs.
import sys, numpy as np, itertools, time
sys.path.insert(0,'.')
import matrices as m
k=int(sys.argv[1]); H=np.real(m.from_hex(m.HAD16[k])).astype(np.int16); N=16
t0=time.time()
# enumerate ternary x with Hx in {0,+-4}^N: meet in the middle, halves of 8
half=np.array(list(itertools.product([-1,0,1],repeat=8)),dtype=np.int16)    # 6561
SL=half@H[:,:8].T; SR=half@H[:,8:].T                                          # partial sums
# need SL[a]+SR[b] in {0,+-4} for all rows: for each a, match b. Use row 0 bucket then filter.
X=[]
from collections import defaultdict
okvals=np.array([-4,0,4],dtype=np.int16)
for a in range(len(half)):
    s=SL[a][None,:]+SR
    good=np.all((s==0)|(s==4)|(s==-4),axis=1)
    for b in np.nonzero(good)[0]: X.append(np.r_[half[a],half[b]])
X=np.array(X,dtype=np.int16); HX=X@H.T
print(f"had16.{k}: |X| = {len(X)} ternary x with Hx in {{0,+-4}}^16  ({time.time()-t0:.0f}s)",flush=True)
allowed=set([(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)])
code=lambda a,b: (a+1)*3+(b+1)
okpair=np.zeros(9,bool)
for p in allowed: okpair[code(*p)]=True
# pair search: for each x, compatible y must satisfy entrywise and row-sum patterns
sols=[]
Xc=X.astype(np.int32); HXc=(HX//4).astype(np.int32)
for i in range(len(X)):
    e=okpair[(Xc[i][None,:]+1)*3+(Xc+1)].all(1)
    if not e.any(): continue
    J=np.nonzero(e)[0]
    r=okpair[(HXc[i][None,:]+1)*3+(HXc[J]+1)].all(1)
    for j in J[r]: sols.append((i,j))
print(f"had16.{k}: {len(sols)} vectors v in mu_6^16 (all global phases counted)  ({time.time()-t0:.0f}s)",flush=True)
if sols:
    w=np.exp(2j*np.pi/3)
    i,j=sols[0]; v=X[i]+X[j]*w
    S=H@v; u=S/4; L=np.diag(u.conj())@H@np.diag(v)
    print("  check: |v|=1",np.allclose(abs(v),1),"row sums",np.unique(np.round(L.sum(1),9)),"col sums",np.unique(np.round(L.sum(0),9)),"Hadamard",np.allclose(L@L.conj().T,16*np.eye(16)))
    sixth=np.exp(2j*np.pi/6)
    ev=np.round(np.angle(v)/(2*np.pi)*6).astype(int)%6; eu=np.round(np.angle(u.conj())/(2*np.pi)*6).astype(int)%6
    print("  column exponents (w6=e^{2pi i/6}):",ev.tolist()); print("  row exponents:",eu.tolist())
    nreal=sum(1 for i,j in sols if not X[j].any() or not X[i].any())
    print("  of which with v in a coset of {+-1}^16 (real up to a global phase):", sum(1 for i,j in sols if len(set(np.round(np.angle(X[i]+X[j]*w)%np.pi,6)))==1))
