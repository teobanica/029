# cosetforms.py -- which of the 10 orbits of bistochastic forms of had16.3 come from a reduction to coset sums.
# A form, with column multipliers b, comes from the reduction along a subgroup G0 of D8, normal or not (for one of the
# cocyclic structures R found by cocyclic16.py, cocycle163.json) when b, written on D8 and multiplied by a
# trivialization phi of the cocycle on G0 (extended as in reduce.py), is constant on the cosets of G0.  We test all
# the forms of each orbit (images of the representative in had163reps.txt under the symmetry group, aut163.npy) against
# all the 64 cocyclic structures, all the proper nontrivial subgroups with trivial restriction, normal or not, the
# columns being grouped along the right cosets G0g, and all the trivializations, and record the indices, separately
# for the normal and the nonnormal subgroups.  Usage: cosetforms.py [matrix cocycles.json aut.npy reps.txt], the
# default being had163.txt cocycle163.json aut163.npy had163reps.txt; for the Paley matrix of order 12, with the 2
# orbits of forms over mu_6 of section 4, the arguments are p12.txt cocycle_p12.json aut_p12.npy p12reps.txt.
import numpy as np, json, itertools, sys
arg=sys.argv[1:] or ['had163.txt','cocycle163.json','aut163.npy','had163reps.txt']
H=np.loadtxt(arg[0]); N=len(H)
data=json.load(open(arg[1])); Qs=np.load(arg[2]); reps=np.atleast_2d(np.loadtxt(arg[3]))
orbits=[]
for r in reps:
    B=np.einsum('kij,j->ki',Qs,np.exp(2j*np.pi*r)); B=B/B[:,:1]
    _,u=np.unique(np.round(B,6),axis=0,return_index=True); orbits.append(B[u])
print("orbit sizes (forms up to global phase):",[len(o) for o in orbits],flush=True)
result={}
for nC,C in enumerate(data):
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
    isnormal=lambda K: all(int(mult[mult[g][x]][inv[g]]) in K for g in range(N) for x in K)
    for G0 in [K for K in subs if 1<len(K)<N]:
        tag="normal" if isnormal(G0) else "nonnormal"
        G0s=sorted(G0); k=N//len(G0)
        gens=next(list(c) for r in (1,2) for c in itertools.combinations([a for a in G0s if a],r) if gen(c)==G0)
        zN=np.exp(2j*np.pi/N); triv=[]
        for vals in itertools.product(range(N),repeat=len(gens)):
            phi={0:1+0j}; fr=[0]
            while fr:
                new=[]
                for x in fr:
                    for g,v in zip(gens,vals):
                        y=int(mult[x][g])
                        if y not in phi: phi[y]=phi[x]*zN**v/psi[x,g]; new.append(y)
                fr=new
            if all(abs(psi[x,y]-phi[x]*phi[y]/phi[int(mult[x][y])])<1e-9 for x in G0s for y in G0s): triv.append(phi)
        if not triv: continue
        cos=[]; seen=set()
        for g in range(N):
            if g in seen: continue
            c_=sorted({int(mult[x][g]) for x in G0s}); seen|=set(c_); cos.append((g,c_))
        for phi0 in triv:
            phi=dict(phi0)
            for j,(t,c_) in enumerate(cos):
                if j:
                    for x in G0s: phi[int(mult[x][t])]=psi[x,t]*phi0[x]
            v=cs*np.array([phi[h] for h in range(N)])
            for kc,O in enumerate(orbits):
                X=O[:,cl]*v[None,:]
                ok=np.ones(len(O),bool)
                for g,c_ in cos: ok&=np.all(np.abs(X[:,c_]-X[:,c_[:1]])<1e-6,axis=1)
                if ok.any(): result.setdefault(kc,set()).add((k,tag))
    if nC%16==15 or nC==len(data)-1: print(f"  {nC+1} cocyclic structures done: {dict(sorted((k,sorted(v)) for k,v in result.items()))}",flush=True)
print("orbits coming from a reduction, with the indices [G:G0] which produce them, and the type of G0:")
for kc in range(len(reps)): print(f"  orbit {kc}: {sorted(result.get(kc,[])) or 'none'}")
