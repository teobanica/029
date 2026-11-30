# reduce16.py -- the bistochastic forms of had16.3 coming from the reduction to coset sums (reduce.py), for the normal
# subgroups G0 of D8 on which the cocycle is a coboundary over T (first structure in cocycle163.json): for each of them
# we solve the k x k problem U c
# unimodular, k = [D8:G0], by the alternating iteration from random starts, and we sort the resulting forms of
# had16.3 into its 10 orbits of bistochastic forms (had163reps.txt), by the invariants of formclasses.py.
import numpy as np, json, itertools
from collections import Counter
H=np.loadtxt('had163.txt'); N=16
C=json.load(open('cocycle163.json'))[0]
rl,cl,mult,psi=C['rows'],C['cols'],np.array(C['mult']),np.array(C['psi'],float)
Mx=H[np.ix_(rl,cl)]; cs=Mx[0,:]
inv=[int(np.nonzero(mult[a]==0)[0][0]) for a in range(N)]
def key(b):
    s=H@b; a=np.conj(s/abs(s)); B=a[:,None]*H*b[None,:]; B2=B*B; B3=B2*B
    return tuple(np.round(np.concatenate([np.sort(abs(B2.sum(1))),np.sort(abs(B2.sum(0))),np.sort(abs(B3.sum(1))),np.sort(abs(B3.sum(0)))]),4))
reps=np.loadtxt('had163reps.txt'); classkey={key(np.exp(2j*np.pi*r)):k for k,r in enumerate(reps)}
def gen(S):
    S=set(S)|{0}
    while True:
        T=S|{int(mult[a][b]) for a in S for b in S}
        if T==S: return frozenset(S)
        S=T
subs={gen(c) for r in (1,2) for c in itertools.combinations(range(N),r)}
normal=[K for K in subs if 1<len(K)<N and all(int(mult[mult[g][x]][inv[g]]) in K for g in range(N) for x in K)]
rng=np.random.default_rng(7)
for G0 in sorted(normal,key=lambda K:(-len(K),sorted(K))):
    G0s=sorted(G0); k=N//len(G0)
    gens=next(list(c) for r in (1,2) for c in itertools.combinations([a for a in G0s if a],r) if gen(c)==G0)
    zN=np.exp(2j*np.pi/N); phi0=None
    for vals in itertools.product(range(N),repeat=len(gens)):
        phi={0:1+0j}; fr=[0]
        while fr:
            new=[]
            for x in fr:
                for g,v in zip(gens,vals):
                    y=int(mult[x][g])
                    if y not in phi: phi[y]=phi[x]*zN**v/psi[x,g]; new.append(y)
            fr=new
        if all(abs(psi[x,y]-phi[x]*phi[y]/phi[int(mult[x][y])])<1e-9 for x in G0s for y in G0s): phi0=phi; break
    if phi0 is None: print(f"index {k}, G0 = {G0s}: psi not trivial on G0"); continue
    cos=[]; seen=set()
    for g in range(N):
        if g in seen: continue
        c_=sorted({int(mult[x][g]) for x in G0s}); seen|=set(c_); cos.append((g,c_))
    coset=np.zeros(N,int)
    for j,(g,c_) in enumerate(cos): coset[c_]=j
    phi=dict(phi0)
    for j,(t,c_) in enumerate(cos):
        if j: 
            for x in G0s: phi[int(mult[x][t])]=psi[x,t]*phi0[x]
    f=np.array([np.conj(phi[h]) for h in range(N)])
    Hp=psi*np.conj([phi[g] for g in range(N)])[:,None]*f[None,:]
    A=np.array([[ (Hp@(coset==p))[cos[q][0]] for p in range(k)] for q in range(k)]); U=A/np.sqrt(N)
    assert np.allclose(U.conj().T@U,np.eye(k))
    found=Counter()
    for trial in range(400):
        c=np.exp(2j*np.pi*rng.random(k))
        for it in range(4000):
            u=U@c; u/=abs(u); c=U.conj().T@u; c/=abs(c)
        if not np.allclose(abs(U@c),1,atol=1e-9): continue
        beta=f*c[coset]; b=np.zeros(N,complex); b[cl]=cs*beta
        assert np.allclose(abs(H@b),4,atol=1e-6)
        found[classkey.get(key(b),'new')]+=1
    print(f"index {k}, G0 = {G0s}: forms by class {dict(sorted(found.items(),key=str))}",flush=True)
