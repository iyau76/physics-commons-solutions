"""Fixed-fraction positive ions.  Prescribed Thomas-Fermi profiles and
self-consistent reduced Hartree occupancies with a positive chemical offset.
Same radial Fock quadrature as the neutral code. No interacting atom is simulated.
Run: python code/ion_atom.py results_key 1 tf:0.5:20 sc:0.5:20
"""
from hartree_scf import Atom,np,pi,time,sys,Path,csv,solve_ivp
from multiscale import install
from scipy.optimize import brentq
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import lru_cache
@lru_cache(None)
def tf_ion(eta,tol=3.e-13):
    # χ = r(U−λ); t²=r/R. Integrate from the true free boundary.
    assert 0<eta<1
    alpha=4*2**1.5/(3*pi)
    b=1-eta
    def ivp(R):
        def eq(t,y):return t*y[1],4*alpha*R**1.5*max(y[0],0)**1.5
        def stop(t,y):return y[0]-2
        stop.terminal=True
        return solve_ivp(eq,(1,0),[0,-2*b],events=stop,dense_output=True,
                    rtol=tol,atol=tol/50,method='DOP853')
    hi=.5
    while ivp(hi).y[0,-1]<1:hi*=2
    R=brentq(lambda R:ivp(R).y[0,-1]-1,0,hi,xtol=5.e-15)
    sol=ivp(R)
    assert sol.status==0 and abs(sol.y[0,-1]-1)<2e-12
    def U(r):
        x=np.sqrt(np.minimum(1,r/R))
        return np.where(r<R,sol.sol(x)[0]/r+b/R,b/r)
    return R,b/R,U
class Ion(Atom):
    def __init__(self,k,M,L,eta,system):
        assert system in ('tf','sc')
        z=int(k**3)
        target=round(k**3*eta)
        if system=='sc':eta=target/z
        super().__init__(k,M,L,target=target,mode='hartree' if system=='sc' else 'tf')
        R,mu,U=tf_ion(eta)
        self.v0=-U(self.r)
        self.nuclear=z;self.eta=eta; self.r0=R; self.lambda0=mu
        self.coul*=target/z
        self.offset=mu*(1 if system=='tf' else min(.9,1-3/k))
    def orbitals(self,v):
        # A scalar shift limits the angular loop to shells below
        # a fixed strictly negative ceiling; it is removed from all
        # ensemble energies in the SCF. Denominators are unchanged.
        super().orbitals(v+self.offset)
        if self.mode=='hartree':
            self.E-=self.offset
def run(arg):
    system,targ,k,*rest=arg.split(':');k=int(k);eta=float(targ)
    M=int(rest[0]) if rest else int(5.5*k+38)
    L=float(rest[1]) if len(rest)>1 else 1.42
    t=time.monotonic()
    if system=='sc':install(k,M)
    else:
        import hartree_scf,near
        hartree_scf.eigh=near.base
    z=Ion(k,M,L,eta,system).compute(False)
    it,res,gap=z.info
    if system=='sc':
        assert res<1.e-9 and gap<2.e-6
        assert z.Z==round(eta*k**3)
        chem=-max(z.E[z.m>1.e-8])
        assert chem>z.offset,(chem,z.offset)
        # With radial norm weights, new shell l=len(states)
        # has no occupied level if its entire centrifugal diagonal
        # lies above the Fermi energy. The discrete Laplacian is positive.
        ell=len(z.states)
        assert (z.v+ell*(ell+1)/(2*k*k*z.lap)).min()>-chem
        R=np.interp(-chem,z.v,z.r)
    else:
        chem=z.lambda0
        R=z.r0
    orth=max(np.max(abs(U[:,o>1.e-8].T@U[:,o>1.e-8]-np.eye(np.sum(o>1.e-8))),initial=0)
             for (e,U),o in zip(z.states,z.m.reshape(-1,M-1)))
    assert orth<1.e-9
    openm=int(np.count_nonzero((z.m>1.e-8)&(z.m<z.cap-1.e-8)))
    z.exchange()
    p=dict(system=system,eta=eta,k=k,M=M,length=L,N=z.Z,Z=z.nuclear,R0=z.r0,R=R,
           chemical=chem,ceiling=z.offset,openm=openm,orth=orth,residual=res,gap=gap,
           D=z.R,X=z.x.sum(),Dirac=z.lda.sum(),
           inner=np.exp(-(z.r*k**.75)**2)@z.D,edge=np.exp(-((z.r/R-1)*k**.3333333333333333)**2)@z.D,
           seconds=time.monotonic()-t)
    return p
def main(tag,workers,jobs):
    cases=[]
    for job in jobs:
        if '-' not in job:cases.append(job);continue
        mode,eta,group=job.split(':')
        i,j,k=map(int,group.split('-'))
        cases+=[f'{mode}:{eta}:{z}' for z in range(i,j+1,k)]
    out=Path(__file__).resolve().parents[1]/'results'/(tag+'.csv')
    with out.open('x',newline='') as o,ProcessPoolExecutor(max_workers=workers) as pool:
        wr=None;fs={pool.submit(run,a):a for a in cases}
        for f in as_completed(fs):
            try:z=f.result()
            except Exception as e:print('failed',fs[f],repr(e),flush=True);continue
            if wr is None:
                wr=csv.DictWriter(o,fieldnames=list(z))
                wr.writeheader()
            wr.writerow(z);o.flush()
            print(fs[f],z['N'],*[round(float(z[g]),8) for g in ('D','inner','edge','seconds')],flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),sys.argv[3:])
