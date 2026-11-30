# rare8.py -- many random starts for one BH(8,q) class, to find rare form clusters (the special ones so far)
import numpy as np, sys
from collections import Counter
fname,c,nst=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
L=[l.strip() for l in open(fname) if l.strip()]; line=L[c-1]; q=int(line[5])
E=np.array([ord(x)-48 for x in line[6:70]]).reshape(8,8); H=np.exp(2j*np.pi*E/q); N=8
rng=np.random.default_rng(11); cnt=Counter(); reps={}
for batch in range(nst//5000):
    B=np.exp(2j*np.pi*rng.random((5000,N)))
    for it in range(3000):
        U=B@H.T; U/=abs(U); B=U@H.conj(); B/=abs(B)
    S=B@H.T; ok=np.abs(abs(S)-np.sqrt(N)).max(1)<1e-10; B=B[ok]; S=S[ok]
    A=np.conj(S/abs(S)); M=A[:,:,None]*H[None]*B[:,None,:]
    fp=np.round(np.concatenate([np.sort(abs((M*M).sum(2)),1),np.sort(abs((M*M*M).sum(2)),1)],1),5)
    for k,f in enumerate(fp):
        key=f.tobytes(); cnt[key]+=1; reps.setdefault(key,B[k])
    print(f"batch {batch}: clusters {sorted(cnt.values())}",flush=True)
np.save(f'rare8_{q}_{c}.npy',np.array([reps[k] for k in sorted(cnt,key=lambda k:cnt[k])]))
