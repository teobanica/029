# fourthroots20.py -- which bistochastic forms over Z_4 of the 3 real Hadamard matrices of order 20 come from the twists
# along a cyclic subgroup Z_10, as in section 6.  We count the vectors b in Z_4^20 (4-th roots of unity), with b_1 = 1,
# whose row sums Hb all lie in (4+2i)Z_4.  By Proposition 3.4 and its converse for cyclic subgroups, such a b comes
# from a twist along Z_10 when it is fixed, up to a scalar eta, by the column action Q of a symmetry generating Z_10,
# whose permutation has 2 cycles of length 10.  Upper bound: all the symmetries (aut_had20_k.npy, from autgroup.py)
# whose permutation has 2 cycles of length 10.  Lower bound: the conjugates of the elements of order 10, modulo -1, of
# the centrally regular subgroups found by cocyclicodd.py (R_had20_k.npy), which come from actual cocyclic structures.
# Q b = eta b is solved by propagation along the 2 cycles, and the row sums are tested in exact Gaussian integers.
import numpy as np, itertools
N=20; I=np.eye(N,dtype=np.int8)
def qmat(g):
    Q=np.zeros((N,N),np.int8)
    for j in range(N): c=int(g[j]); Q[c%N,j]=1 if c<N else -1
    return Q
def cycles(Q):
    p=[int(np.nonzero(Q[:,j])[0][0]) for j in range(N)]; seen=set(); cy=[]
    for j in range(N):
        if j in seen: continue
        c=[j]; seen.add(j)
        while p[c[-1]] not in seen: c.append(p[c[-1]]); seen.add(c[-1])
        cy.append(c)
    return p,cy
def fixed(H,Q):
    # vectors b in Z_4^20 (exponents e), b_1 = 1, with Q b = eta b, eta in Z_4, and Hb in (4+2i)Z_4
    p,cy=cycles(Q); s=[int(Q[p[j],j]) for j in range(N)]; out=set()
    if sorted(map(len,cy))!=[10,10]: return out
    for eta,v in itertools.product(range(4),range(4)):
        e=[None]*N; good=True
        for c,start in zip(cy,(0,v)):
            e[c[0]]=start
            for k in range(len(c)):
                j=c[k]; nxt=(e[j]+(2 if s[j]<0 else 0)-eta)%4      # b_{p(j)} = s_j b_j / eta
                if k<len(c)-1: e[p[j]]=nxt
                elif nxt!=e[c[0]]: good=False
        if not good: continue
        u=np.array([1,1j,-1,-1j])[e]; S=H@u
        if all(abs(x/(4+2j)-np.round(x/(4+2j)))<1e-9 and abs(abs(x)**2-20)<1e-9 and round((x/(4+2j)).real)**2+round((x/(4+2j)).imag)**2==1 for x in S):
            out.add(tuple(e))
    return out
for k in range(3):
    H=np.loadtxt(f'had20_{k}.txt'); Qs=np.rint(np.load(f'aut_had20_{k}.npy')).astype(np.int8)
    up=set()
    for Q in Qs: up|=fixed(H,Q)
    low=set()
    for R in np.load(f'R_had20_{k}.npy', allow_pickle=True):
        for g in R:
            m=qmat(g); p=m.astype(int); o=1
            while not (np.array_equal(p,I) or np.array_equal(p,-I)): p=p@m; o+=1
            if o!=10: continue
            for h in Qs: low|=fixed(H,h@m@h.T)
    print(f"had20.{k}: {len(up)} vectors from the symmetries with 2 cycles of length 10, {len(low)} from the cocyclic "
          f"structures, the 2 sets being {'equal' if up==low else 'DIFFERENT'}",flush=True)
