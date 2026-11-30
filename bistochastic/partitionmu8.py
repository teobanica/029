# Exact complete search: had16.k over mu_8 (or mu_4 with --mu4), via the decomposition b = sum_r zeta^r x^(r),
# x^(r) ternary with disjoint supports, H x^(r) in {0,+-4}^16, row supports partitioning the rows.
import sys, numpy as np, itertools, time
sys.path.insert(0,'..'); sys.path.insert(0,'.')
import matrices as m
k=int(sys.argv[1]); mu4='--mu4' in sys.argv
H=np.real(m.from_hex(m.HAD16[k])).astype(np.int16); N=16; FULL=(1<<N)-1
t0=time.time()
half=np.array(list(itertools.product([-1,0,1],repeat=8)),dtype=np.int16)
SL=half@H[:,:8].T; SR=half@H[:,8:].T
X=[]
for a in range(len(half)):
    s=SL[a][None,:]+SR
    good=np.all((s==0)|(s==4)|(s==-4),axis=1)
    for b in np.nonzero(good)[0]: X.append(np.r_[half[a],half[b]])
X=np.array(X,dtype=np.int16); HX=X.astype(int)@H.T.astype(int)
w=1<<np.arange(N)
cm=((X!=0)*w).sum(1); rm=((HX!=0)*w).sum(1)
print(f"had16.{k}: |X|={len(X)}  ({time.time()-t0:.0f}s)",flush=True)
from collections import defaultdict
bycm=defaultdict(list)
for i,c in enumerate(cm): bycm[int(c)].append(i)
zero=int(np.nonzero(cm==0)[0][0])
sols=[]
I0=np.nonzero((X[:,0]==1))[0]
labels=[0,2] if mu4 else [0,1,2,3]
for i0 in I0:
    C0=FULL^int(cm[i0]); R0=FULL^int(rm[i0])
    if mu4:
        # x^(2) must have colmask C0 exactly, rowmask R0
        for i2 in bycm.get(C0,[]):
            if int(rm[i2])==R0: sols.append((i0,zero,i2,zero))
        continue
    J=np.nonzero(((cm & ~C0)==0) & ((rm & ~R0)==0))[0]
    for i1 in J:
        C1=C0^int(cm[i1]); R1=R0^int(rm[i1])
        K=J[((cm[J] & ~C1)==0) & ((rm[J] & ~R1)==0)]
        for i2 in K:
            C2=C1^int(cm[i2]); R2=R1^int(rm[i2])
            for i3 in bycm.get(C2,[]):
                if int(rm[i3])==R2: sols.append((i0,i1,i2,i3))
print(f"had16.{k} over {'mu_4' if mu4 else 'mu_8'}: {len(sols)} bistochastic column vectors b (b_0=1)  ({time.time()-t0:.0f}s)",flush=True)
z=np.exp(1j*np.pi/4)
for s in sols[:3]:
    b=sum(z**r*X[i] for r,i in zip(range(4),s)); S=H@b
    print("  check: |b|=1",np.allclose(abs(b),1)," |Hb|=4",np.allclose(abs(S),4)," exponents",(np.round(np.angle(b)/(np.pi/4)).astype(int)%8).tolist())
