# hpform.py -- refine a bistochastic form of a Hadamard matrix H (entries given as complex numbers, exactly
# representable via a callback) to high precision with Decimal Newton.  Unknowns: b_j = x_j + i y_j, j=1..N-1 (b_0 = 1).
# Equations: x_j^2+y_j^2 = 1 (j=1..N-1), |(Hb)_i|^2 = N (i=1..N-1; the last one follows from sum_i |(Hb)_i|^2 = N^2).
from decimal import Decimal as D, getcontext
def refine(Hre, Him, b0, prec=400, iters=40):
    """Hre,Him: N x N lists of Decimal (exact entries); b0: list of complex (float) start. Returns lists X,Y of Decimal."""
    getcontext().prec=prec+20
    N=len(Hre); X=[D(float(z.real)) for z in b0]; Y=[D(float(z.imag)) for z in b0]
    # rotate so b_0 = 1
    tol=D(10)**(-prec)
    for it in range(iters):
        # residuals
        S=[(sum(Hre[i][j]*X[j]-Him[i][j]*Y[j] for j in range(N)), sum(Hre[i][j]*Y[j]+Him[i][j]*X[j] for j in range(N))) for i in range(N)]
        F=[X[j]*X[j]+Y[j]*Y[j]-1 for j in range(1,N)]+[S[i][0]**2+S[i][1]**2-N for i in range(N-1)]
        err=max(abs(f) for f in F)
        if err<tol: break
        # Jacobian wrt (x_1..x_{N-1}, y_1..y_{N-1})
        J=[]
        for j in range(1,N):
            row=[D(0)]*(2*N-2); row[j-1]=2*X[j]; row[N-2+j]=2*Y[j]; J.append(row)
        for i in range(N-1):
            sr,si=S[i]
            row=[2*(sr*Hre[i][j]+si*Him[i][j]) for j in range(1,N)]+[2*(-sr*Him[i][j]+si*Hre[i][j]) for j in range(1,N)]
            J.append(row)
        # solve J d = -F by Gaussian elimination with partial pivoting
        n=2*N-2; A=[J[r]+[-F[r]] for r in range(n)]
        for c in range(n):
            p=max(range(c,n),key=lambda r:abs(A[r][c])); A[c],A[p]=A[p],A[c]
            for r in range(c+1,n):
                f=A[r][c]/A[c][c]
                if f: A[r]=[A[r][k]-f*A[c][k] for k in range(n+1)]
        d=[D(0)]*n
        for c in range(n-1,-1,-1):
            d[c]=(A[c][n]-sum(A[c][k]*d[k] for k in range(c+1,n)))/A[c][c]
        for j in range(1,N): X[j]+=d[j-1]; Y[j]+=d[N-2+j]
    return X,Y,err
