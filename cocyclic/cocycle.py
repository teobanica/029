# cocycle.py -- from the centrally regular subgroups R (usage: cocycle.py matrix.txt R.npy out.json, with R.npy written
# by cocyclic16.py or cocyclicodd.py), extract for each of them an explicit
# cocycle psi : G x G -> {-1,1} with H equivalent to (psi(g,h)), check the cocycle identity, build the extension group
# E = {-1,1} x G, with (e,g)(f,h) = (e f psi(g,h), gh), and decide whether psi is a coboundary over T, that is,
# whether z = (-1,1) is outside [E,E].  Writes the labelings, the group table of G and psi to cocycle.json (or to the file given as 3rd argument).
import numpy as np, sys, json, itertools
H=np.loadtxt(sys.argv[1] if len(sys.argv)>1 else 'had163.txt').astype(int); N=len(H)
Rs=np.load(sys.argv[2] if len(sys.argv)>2 else 'cocyclic16_R.npy')
Rs=[R for R in Rs]
def pmul(a,b): return tuple(a[x] for x in b)
def pinv(a):
    r=[0]*len(a)
    for i,x in enumerate(a): r[x]=i
    return tuple(r)
def qmat(g):
    Q=np.zeros((N,N),int)
    for j in range(N): c=int(g[j]); Q[c%N,j]=1 if c<N else -1
    return Q
def sperm(M):  # signed permutation matrix -> (perm, signs) with M e_j = s_j e_perm(j)
    p=[int(np.nonzero(M[:,j])[0][0]) for j in range(N)]; return tuple(p),tuple(int(M[p[j],j]) for j in range(N))
out=[]
for R in Rs:
    R=[tuple(int(v) for v in g) for g in R]
    # the quotient G = R/<z> acting on columns (unsigned), each element with one lift
    lift={}
    for g in R:
        k=tuple(x%N for x in g[:N])
        lift.setdefault(k,g)
    G=sorted(lift); e=tuple(range(N)); assert len(G)==N and e in G
    ix={g:k for k,g in enumerate(G)}
    mult=[[ix[pmul(a,b)] for b in G] for a in G]
    # row action: P H Q = H with P = H Q^T H^T / N; unsigned row permutation
    rowp={g:sperm(np.rint(H@qmat(lift[g]).T@H.T/N).astype(int))[0] for g in G}
    colp={g:g for g in G}
    found=None
    for ri,ci in itertools.product((False,True),repeat=2):
        rl=[ (rowp[pinv(g)] if ri else rowp[g])[0] for g in G]   # row label of g: image of row 0
        cl=[ (colp[pinv(g)] if ci else colp[g])[0] for g in G]
        if len(set(rl))<N or len(set(cl))<N: continue
        Mx=H[np.ix_(rl,cl)]
        psi=Mx*Mx[0,0]*Mx[:,:1]*Mx[:1,:]      # normalized: first row and column +1 (G[0] is the identity)
        ok=all(psi[a,b]*psi[mult[a][b],c]==psi[a,mult[b][c]]*psi[b,c] for a in range(N) for b in range(N) for c in range(N))
        if ok: found=(ri,ci,rl,cl,psi); break
    assert found, "no labeling gives a cocycle"
    ri,ci,rl,cl,psi=found
    assert (psi@psi.T==N*np.eye(N)).all()
    # extension group E: elements (s,g), s in {0,1}
    E=[(s,g) for s in range(2) for g in range(N)]
    emul=lambda x,y:((x[0]+y[0]+(psi[x[1],y[1]]<0))%2,mult[x[1]][y[1]])
    inv=lambda x:next(y for y in E if emul(x,y)==(0,0))
    comms={emul(emul(x,y),emul(inv(x),inv(y))) for x in E for y in E}
    D=set(comms); fr=list(D)
    while fr:
        new=[]
        for x in fr:
            for y in comms:
                z=emul(x,y)
                if z not in D: D.add(z); new.append(z)
        fr=new
    zin=(1,0) in D
    sym=bool((psi==psi.T).all())
    from groups import name_table
    gname=name_table(mult)
    print(f"G = {gname}: labeling (rows inverted {ri}, columns inverted {ci}); cocycle identity holds; "
          f"(psi(g,h)) is Hadamard; psi symmetric: {sym}; |[E,E]| = {len(D)}; z in [E,E]: {zin}")
    print("  so psi is", "NOT a coboundary over T" if zin else "a coboundary over T")
    out.append({"group":gname,"rows":rl,"cols":cl,"mult":mult,"psi":psi.tolist(),"z_in_commutator":zin})
json.dump(out,open(sys.argv[3] if len(sys.argv)>3 else 'cocycle.json','w'))
from collections import Counter
print("summary:",dict(Counter((o["group"],o["z_in_commutator"]) for o in out)))
print("cocyclic matrix (psi(g,h)) of the first one, + and - for 1 and -1:")
for row in out[0]["psi"]: print("  "+"".join('+' if v>0 else '-' for v in row))
