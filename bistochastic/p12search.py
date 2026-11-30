# search b in mu_r^N (b_0=1) with |(Hb)_i|^2 = N for all i; report row-sum phase ratios
import sys, numpy as np, itertools, time
sys.path.insert(0,'.')
import matrices as m
r=int(sys.argv[1]); H=np.real(m.paley1(11)); N=12
roots=np.exp(2j*np.pi*np.arange(r)/r)

A_idx=np.array(list(itertools.product(range(r),repeat=5)))
B_idx=np.array(list(itertools.product(range(r),repeat=6)))
A=roots[A_idx]; A=np.hstack([np.ones((len(A),1)),A])        # b_0..b_5
B=roots[B_idx]                                              # b_6..b_11
SA=A@H[:,:6].T; SB=B@H[:,6:].T                              # partial row sums
found=[]; t0=time.time(); ch=24
for s in range(0,len(SA),ch):
    sa=SA[s:s+ch]
    S0=sa[:,None,0]+SB[None,:,0]
    I,J=np.nonzero(np.abs(np.abs(S0)**2-N)<1e-6)
    for row in range(1,N):
        if len(I)==0: break
        Sr=sa[I,row]+SB[J,row]
        keep=np.abs(np.abs(Sr)**2-N)<1e-6
        I,J=I[keep],J[keep]
    for i,j in zip(I,J):
        found.append((A_idx[s+i],B_idx[j],sa[i]+SB[j]))
print(f"mu_{r}: {len(found)} solutions b (b_0=1), {time.time()-t0:.0f}s",flush=True)
with open(f'p12_mu{r}.log','w') as f:
    for a,b,S in found[:2000]:
        ratios=np.angle(S/S[0])/(2*np.pi)*r
        f.write(f"{list(a)} {list(b)} ratio-exponents {np.round(ratios,3).tolist()}\n")
if found:
    a,b,S=found[0]; ratios=np.angle(S/S[0])/(2*np.pi)*r
    print("first: row-sum phase ratios in units 2pi/r:",np.round(ratios,4))
    allint=[np.allclose(np.angle(S/S[0])/(2*np.pi)*r,np.round(np.angle(S/S[0])/(2*np.pi)*r),atol=1e-6) for a,b,S in found]
    print("solutions with all row-sum ratios in mu_r:",sum(allint))
