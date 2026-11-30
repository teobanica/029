# For BH(8,8) matrices K: bistochastic Butson form over mu_{2^a} for SOME a >= 3  <=>  exact cover of
# 8 columns + 8 rows by supports (cols(x), rows(Kx)), x in X_K = {x in (mu_8 U 0)^8 : Kx in (0 U 2(1+i)mu_8)^8}.
import numpy as np, itertools, sys, time
L=[l.strip() for l in open('bh88.txt') if l.strip()]
targets=[int(t) for t in sys.argv[1].split(',')] if len(sys.argv)>1 else range(1,len(L)+1)
z=np.exp(2j*np.pi/8); vals=np.r_[0,z**np.arange(8)]
half=np.array(list(itertools.product(range(9),repeat=4)))
HV=vals[half]
w=1<<np.arange(8)
def ok_entries(S):
    a=np.abs(S); zero=a<1e-9; flat=np.abs(a-np.sqrt(8))<1e-9
    ph=np.angle(S/(2*(1+1j)))/(2*np.pi)*8; inmu=np.abs(ph-np.round(ph))<1e-7
    return zero|(flat&inmu)
def covers(sets,items):
    FULL=(1<<items)-1; by=[[s for s in sets if s>>i&1] for i in range(items)]
    def rec(cov):
        if cov==FULL: return True
        best=None
        for i in range(items):
            if not cov>>i&1:
                c=[s for s in by[i] if s&cov==0]
                if best is None or len(c)<len(best):
                    best=c
                    if not c: return False
        return any(rec(cov|s) for s in best)
    return rec(0)
out=[]
for t in targets:
    E=np.array([int(c) for c in L[t-1][6:]]).reshape(8,8); K=z**E
    SL=HV@K[:,:4].T; SR=HV@K[:,4:].T
    sets=set()
    for a in range(len(half)):
        S=SL[a][None,:]+SR; g=np.all(ok_entries(S),axis=1)
        for b in np.nonzero(g)[0]:
            x=np.r_[half[a],half[b]]; cm=int(((x!=0)*w).sum()); rm=int(((np.abs(S[b])>1e-9)*w).sum())
            if cm: sets.add(cm|(rm<<8))
    c=covers(sorted(sets),16)
    out.append((t,c)); print(f"BH(8,8) #{t}: {len(sets)} supports, bistochastic over some mu_(2^a): {c}",flush=True)
print("NO 2-power bistochastic form:",[t for t,c in out if not c])
