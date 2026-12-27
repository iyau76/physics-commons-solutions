"""Refine the near-threshold eigenspace by one block inverse iteration.
The same quadrature, Hamiltonian, filling and acceptance thresholds as
hartree_scf.py.  Usage: python code/near.py 96:555:1.42
"""
import hartree_scf as hs
from hartree_scf import np,sys
from scipy.linalg import qr,svd,lu_factor,lu_solve
base=hs.eigh
def ritz_refine(H, U, mask):
    B=U[:,mask]
    # Diagonal equilibration bounds the largest matrix entry at small r.
    scale=1/np.sqrt(1.e-24+abs(np.diag(H)))
    T=scale[:,None]*H*scale
    Y=lu_solve(lu_factor(T,check_finite=False),scale[:,None]*B,check_finite=False)*scale[:,None]
    X=qr(Y,mode='economic',check_finite=False)[0]
    # Align the orthonormal bases by the polar factor. Then X'B is
    # positive and C -> C-(B+X)(I+X'B)^(-1)X'C is an isometry B^perp to X^perp.
    L,s,R=svd(X.T@B,check_finite=False)
    if s.min()<.1:raise RuntimeError(('angle',s.min()))
    X=X@(L@R)
    C=U[:,~mask]
    U[:,~mask]=C-((B+X)@R.T)@((R@(X.T@C))/(1+s[:,None]))
    U[:,mask]=X
    return U
def install(k,M):
    def refined(H,**kwargs):
        e,U=base(H,**kwargs)
        if len(H)==M-1:
            mask=abs(e)<4/k**2
            if np.any(mask) and np.min(e)<.1/k**2 and mask.sum()<len(e)-1:
                U=ritz_refine(H,U,mask)
        return e,U
    hs.eigh=refined
def run(arg):
    k,M,c=arg.split(':')
    install(float(k),int(M))
    z=hs.go(float(k),int(M),float(c))
    print('orth error',max(np.max(abs(U.T@U-np.eye(len(e)))) for e,U in z.states),file=sys.stderr)
if __name__=='__main__':
    print(hs.fields,flush=True)
    for arg in sys.argv[1:]:run(arg)
