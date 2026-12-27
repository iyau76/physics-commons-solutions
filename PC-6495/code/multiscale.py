"""Reproject a broad low-energy block before the small valence block.
Hamiltonian, filling and tolerances identical to hartree_scf.py.
"""
import hartree_scf as hs
from near import base,ritz_refine
from hartree_scf import np,sys
def install(k,M,broad=0.4):
    def refined(H,**kwargs):
        e,U=base(H,**kwargs)
        if len(H)==M-1:
            for cutoff in [broad,4/k**2]:
                mask=abs(e)<cutoff
                if not np.any(mask) or np.min(e)>.1/k**2 or mask.sum()>=len(e)-1:continue
                U=ritz_refine(H,U,mask)
                if cutoff>4/k**2:
                    V=U[:,mask]
                    e[mask],w=base(V.T@(H@V),driver="evd",check_finite=False)
                    U[:,mask]=V@w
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
