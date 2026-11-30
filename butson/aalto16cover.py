# Exact cover test (bistochastic Butson form over some mu_{2^a}) for real Hadamard matrices of order 16, Aalto format.
import sys, numpy as np, itertools
f=sys.argv[1]; L=[l.strip() for l in open(f) if l.strip()]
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
half=np.array(list(itertools.product([-1,0,1],repeat=8)),dtype=np.int16); w=1<<np.arange(16)
for t,l in enumerate(L):
    H=((-1)**np.array([int(c) for c in l[6:]])).reshape(16,16).astype(np.int16)
    assert (H@H.T==16*np.eye(16)).all()
    SL=half@H[:,:8].T; SR=half@H[:,8:].T; sets=set(); nX=0
    for a in range(len(half)):
        s=SL[a][None,:]+SR; good=np.all((s==0)|(s==4)|(s==-4),axis=1)
        for b in np.nonzero(good)[0]:
            nX+=1; x=np.r_[half[a],half[b]]; cm=int(((x!=0)*w).sum()); rm=int(((s[b]!=0)*w).sum())
            if cm: sets.add(cm|(rm<<16))
    # equivalence fingerprint: c_2-type invariant = number of x in X (invariant under equivalence)
    print(f"Aalto BH(16,2) #{t+1}: |X|={nX}, bistochastic over some mu_(2^a): {covers(sorted(sets),32)}",flush=True)
