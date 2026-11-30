# reduce.py -- the reduction to coset sums: for a cocyclic Hadamard matrix H = (psi(g,h)) over G (cocycle.json) and a
# normal subgroup G0 of index k on which psi is a coboundary over T, the bistochastic forms with column multipliers
# conj(phi) * c, c constant on the cosets of G0, correspond to the vectors c in T^k with U c unimodular, where
# U = A/sqrt(N) is the k x k unitary matrix of coset sums.  We build U, check that it is unitary, find the vectors c
# by the alternating iteration from random starts, and test the resulting forms of H for entries in roots of unity.
# Only the first cocyclic structure of each type (group, coboundary or not) in the json file is treated.
import numpy as np, json, sys, itertools
from collections import Counter
H=np.loadtxt(sys.argv[1]); N=len(H); kmax=int(sys.argv[3]) if len(sys.argv)>3 else 4
data=json.load(open(sys.argv[2] if len(sys.argv)>2 else 'cocycle.json'))
from groups import name_table
rng=np.random.default_rng(1)
def rootorder(z,nmax=1000):
    t=(np.angle(z)/(2*np.pi))%1
    for n in range(1,nmax+1):
        if abs(t*n-round(t*n))<1e-7: return n
    return 0
seen_types=set()
for C in data:
    if (C.get('group'),C['z_in_commutator']) in seen_types: continue
    seen_types.add((C.get('group'),C['z_in_commutator']))
    rl,cl,mult,psi=C['rows'],C['cols'],np.array(C['mult']),np.array(C['psi'],float)
    Mx=H[np.ix_(rl,cl)]; cs=Mx[0,:]
    inv=[int(np.nonzero(mult[a]==0)[0][0]) for a in range(N)]
    def gen(S):
        S=set(S)|{0}
        while True:
            T=S|{int(mult[a][b]) for a in S for b in S}
            if T==S: return frozenset(S)
            S=T
    subs={gen(c) for r in (1,2) for c in itertools.combinations(range(N),r)}
    normal=[K for K in subs if 1<N//len(K)<=kmax and all(int(mult[mult[g][x]][inv[g]]) in K for g in range(N) for x in K)]
    print(f"\n=== G = {name_table(mult.tolist())}")
    for G0 in sorted(normal,key=lambda K:(-len(K),sorted(K))):
        G0s=sorted(G0); k=N//len(G0)
        gens=next(list(c) for r in (1,2,3) for c in itertools.combinations([a for a in G0s if a],r) if gen(c)==G0)
        zN=np.exp(2j*np.pi/N); sols=[]
        for vals in itertools.product(range(N),repeat=len(gens)):
            phi={0:1+0j}; fr=[0]
            while fr:
                new=[]
                for x in fr:
                    for g,v in zip(gens,vals):
                        y=int(mult[x][g])
                        if y not in phi: phi[y]=phi[x]*zN**v/psi[x,g]; new.append(y)
                fr=new
            if all(abs(psi[x,y]-phi[x]*phi[y]/phi[int(mult[x][y])])<1e-9 for x in G0s for y in G0s): sols.append(phi); break
        sub=[[G0s.index(int(mult[a][b])) for b in G0s] for a in G0s]
        if not sols: print(f"  G0 = {name_table(sub)}, index {k}: psi not trivial on G0"); continue
        phi0=sols[0]
        cos=[]; seen=set()
        for g in range(N):
            if g in seen: continue
            cs_=sorted({int(mult[x][g]) for x in G0s}); seen|=set(cs_); cos.append((g,cs_))
        coset=np.zeros(N,int)
        for j,(g,cs_) in enumerate(cos): coset[cs_]=j
        phi=dict(phi0)
        for j,(t,cs_) in enumerate(cos):
            if j==0: continue
            for x in G0s: phi[int(mult[x][t])]=psi[x,t]*phi0[x]
        assert all(abs(psi[x,h]-phi[x]*phi[h]/phi[int(mult[x][h])])<1e-9 for x in G0s for h in range(N))
        f=np.array([np.conj(phi[h]) for h in range(N)])
        Hp=psi*np.conj([phi[g] for g in range(N)])[:,None]*f[None,:]        # D_conj(phi) H D_conj(phi)
        # coset sums: rows within a coset have row sums R_g = (unit) * (A c)_q
        A=np.zeros((k,k),complex)
        for p in range(k):
            R=Hp@(coset==p)
            for q in range(k):
                g=cos[q][0]; A[q,p]=R[g]
            for q in range(k):
                rows=[g for g in range(N) if coset[g]==q]
                assert np.allclose(abs(R[rows]),abs(R[rows[0]]))
        U=A/np.sqrt(N); assert np.allclose(U.conj().T@U,np.eye(k))
        stats=Counter()
        for trial in range(200):
            c=np.exp(2j*np.pi*rng.random(k))
            for it in range(3000):
                u=U@c; u=u/abs(u); c=U.conj().T@u; c=c/abs(c)
            if not np.allclose(abs(U@c),1,atol=1e-10): continue
            c=c/c[0]
            beta=f*c[coset]; assert np.allclose(abs(Hp@c[coset]),np.sqrt(N))
            b=np.zeros(N,complex); b[cl]=cs*beta
            s=H@b; a=np.conj(s/abs(s)); B=a[:,None]*H*b[None,:]; B=B/B[0,0]
            ords=[rootorder(x) for x in B.flatten()]
            n=int(np.lcm.reduce(ords)) if all(ords) else 0
            stats[(tuple(np.round(np.angle(c)/(2*np.pi)%1,5)%1),n)]+=1
        print(f"  G0 = {name_table(sub)}, index {k}: U unitary; {len(stats)} vectors c found, (c in turns, entries in mu_n or 0):")
        for key,v in sorted(stats.items(),key=lambda kv:-kv[1])[:12]: print("     ",key)
