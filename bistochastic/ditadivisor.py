# ditadivisor.py -- bistochastic forms of the Dita products H (x)_Q F_N, with H Hadamard of order M dividing N, and
# Q in M_{M x N}(T) arbitrary: (H (x)_Q F_N)_{sa,jt} = Q_st H_sj (F_N)_at.  Writing t = p + M u, with 0 <= p < M, the
# column (j,t) is multiplied by conj(H_pj) g_u / Q_pt, with g a Chu sequence of length L = N/M, so that F_L g has
# constant modulus sqrt(L).  The row (s,a) sum is then M w^(as) (F_L g)_a, of modulus sqrt(MN), with w = exp(2 pi i/N).
# Checked for random Q and for H a Fourier matrix, scrambled by phases and permutations, or a Walsh matrix.
import numpy as np
rng=np.random.default_rng(1)
F=lambda n: np.exp(2j*np.pi*np.outer(range(n),range(n))/n)
def walsh(n):
    W=np.array([[1.]])
    while len(W)<n: W=np.block([[W,W],[W,-W]])
    return W
def scramble(H):
    n=len(H); P=np.eye(n)[rng.permutation(n)]; R=np.eye(n)[rng.permutation(n)]
    return np.diag(np.exp(2j*np.pi*rng.random(n)))@P@H@R@np.diag(np.exp(2j*np.pi*rng.random(n)))
worst=0
for M,N in [(2,4),(2,6),(2,8),(3,6),(3,9),(4,8),(2,12),(3,12),(4,12),(6,12),(4,16)]:
    L=N//M; g=np.exp(-1j*np.pi*np.arange(L)*(np.arange(L)+L)/L)
    for H in [F(M),scramble(F(M))]+([walsh(M)] if M in (2,4) else []):
        for trial in range(5):
            Q=np.exp(2j*np.pi*rng.random((M,N)))
            D=np.array([[Q[s,t]*H[s,j]*F(N)[a,t] for j in range(M) for t in range(N)] for s in range(M) for a in range(N)])
            b=np.array([np.conj(H[t%M,j])*g[t//M]/Q[t%M,t] for j in range(M) for t in range(N)])
            r=D@b; worst=max(worst,np.abs(np.abs(r)-np.sqrt(M*N)).max())
            B=np.diag(np.conj(r/abs(r)))@D@np.diag(b)
            worst=max(worst,np.abs(B.sum(0)-np.sqrt(M*N)).max(),np.abs(B.sum(1)-np.sqrt(M*N)).max())
    print(f"M = {M}, N = {N}: bistochastic, all line sums sqrt(MN), largest error so far {worst:.1e}")
