# order20.py -- bistochastic forms of the 3 real Hadamard matrices of order 20 (McKay): find, cluster, isolation, degree.
import numpy as np, sys, time
from collections import defaultdict
sys.path.insert(0,'..')
import matrices as m
from formdegree import degree
rng=np.random.default_rng(0)
for k in range(3):
    H=np.real(m.from_hex(m.HAD20[k])).astype(int); N=20; E=np.where(H>0,0,1)
    B=np.exp(2j*np.pi*rng.random((2000,N)))
    for it in range(5000):
        U=B@H.T; U/=abs(U); B=U@H; B/=abs(B)
    res=np.abs(abs(B@H.T)-np.sqrt(N)).max(1); B=B[res<1e-10]
    S=B@H.T; J=2*np.real(np.conj(S)[:,:,None]*1j*H[None]*B[:,None,:]); sv=np.linalg.svd(J,compute_uv=False)
    rk=(sv>1e-6*sv[:,:1]).sum(1)
    A=np.conj(S/abs(S)); M=A[:,:,None]*H[None]*B[:,None,:]
    fp=np.round(np.concatenate([np.sort(abs((M*M).sum(2)),1),np.sort(abs((M*M*M).sum(2)),1)],1),4)
    groups=defaultdict(list)
    for i,f in enumerate(fp): groups[(f.tobytes(),rk[i])].append(i)
    print(f"had20.{k}: {len(B)} converged of 2000; ranks {dict(zip(*np.unique(rk,return_counts=True)))}; {len(groups)} invariant classes; sizes {sorted([len(v) for v in groups.values()],reverse=True)[:12]}",flush=True)
    # degree of the representatives of the smallest clusters (rarest forms are the most special so far)
    for (key,r),ks in sorted(groups.items(),key=lambda kv:len(kv[1]))[:3]:
        t=time.time(); d,h,err=degree(E,2,B[ks[0]],maxdegs=(4,8,16,24,32),prec=1600)
        print(f"   cluster of {len(ks)}: rank {r}, degree of real field {d if d else '> 32'} (height {h}, {time.time()-t:.0f}s)",flush=True)
