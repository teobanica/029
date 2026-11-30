import sys, numpy as np, itertools, time
sys.path.insert(0,'.')
import matrices as m
r=int(sys.argv[1]); k=int(sys.argv[2])
H=np.real(m.from_hex(m.HAD16[k])); N=16
roots=np.exp(2j*np.pi*np.arange(r)/r)
nA=7
A_idx=np.array(list(itertools.product(range(r),repeat=nA)))
B_idx=np.array(list(itertools.product(range(r),repeat=N-1-nA)))
A=np.hstack([np.ones((len(A_idx),1)),roots[A_idx]]); B=roots[B_idx]
SA=A@H[:,:nA+1].T; SB=B@H[:,nA+1:].T
found=[]; t0=time.time(); ch=64
for s in range(0,len(SA),ch):
    sa=SA[s:s+ch]
    I,J=np.nonzero(np.abs(np.abs(sa[:,None,0]+SB[None,:,0])**2-N)<1e-6)
    for row in range(1,N):
        if len(I)==0: break
        keep=np.abs(np.abs(sa[I,row]+SB[J,row])**2-N)<1e-6; I,J=I[keep],J[keep]
    for i,j in zip(I,J): found.append((np.r_[0,A_idx[s+i],B_idx[j]],sa[i]+SB[j]))
print(f"had16.{k} over mu_{r}: {len(found)} column vectors (b_0=1), {time.time()-t0:.0f}s",flush=True)
if found:
    e,S=found[0]; w=np.exp(2j*np.pi/r)
    rat=np.angle(S/S[0])/(2*np.pi)*r; print(" row-sum ratio exponents:",np.round(rat,3).tolist())
    good=[x for x in found if np.allclose(np.angle(x[1]/x[1][0])/(2*np.pi)*r,np.round(np.angle(x[1]/x[1][0])/(2*np.pi)*r),atol=1e-6)]
    print(" with row phases also in mu_r:",len(good))
    if good:
        e,S=good[0]; e1=(-np.round(np.angle(S/S[0])/(2*np.pi)*r)).astype(int)%r
        L=np.diag(w**e1)@H@np.diag(w**e); lam=L.sum(1)[0]
        print(" explicit: col exps",e.tolist()," row exps",e1.tolist()," bistochastic:",np.allclose(L.sum(1),lam),np.allclose(L.sum(0),lam)," lambda=",np.round(lam,6))
