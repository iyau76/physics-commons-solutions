"""Resolve the crossing between shells K and K+1 along a sequence of ions.
Physical coordinates are k^2/Z and energies are Z^2/k^2.  A radial
spin-unpolarized reduced Hartree-Fock calculation, not an interacting CI.
Python split_ion.py tag workers K:c[:M:L[:exchange]] ...
"""
from hartree_scf import Atom,np,pi,sys,Path,csv,time
from multiscale import install
from concurrent.futures import ProcessPoolExecutor,as_completed
from scipy.special import betainc,betaincc
from scipy.optimize import brentq

def vh(r):
    t=np.clip(np.asarray(r)*.5,0.,1.)
    return betainc(1.5,2.5,t)/r+3*betaincc(.5,2.5,t)
def ave(J):
    t=np.arange(320)*pi/320+pi/640
    r=1-np.sqrt(1-np.asarray(J)[...,None]**2)*np.cos(t)
    return (r*(vh(r)-.5)).mean(axis=-1)
def limiting_upper(c):
    # Fraction of an entire spin shell, valid through c < 2/(a1-a0).
    width=112/(9*pi*pi)-10/(3*pi)
    if c*width<=1:return 0.
    if c*width>=2:raise ValueError(c)
    return brentq(lambda y:c*(ave(np.sqrt(1-y))-ave(np.sqrt(y)))-1,0,.5)
class SplitIon(Atom):
    def __init__(self,K,c,M,L):
        N=K*(K+1)*(2*K+1)//3
        k=(1.5*N)**(1/3)
        nu=c/k
        assert 0<nu<.72
        super().__init__(k,M,L,N,'hartree')
        self.coul*=nu
        self.v0=nu*vh(self.r)-1/self.r
        self.nu=nu
        self.K=K
        self.shift=.45*(1-nu)**2
    def orbitals(self,v):
        super().orbitals(v+self.shift)
        self.E-=self.shift

def run(arg):
    K,c,*extra=arg.split(':')
    K=int(K);c=float(c)
    M=int(extra[0]) if extra else int(4.8*K+42)
    L=float(extra[1]) if extra else 1.2
    ex=bool(int(extra[2])) if len(extra)>2 else K<=64
    start=time.monotonic()
    install((K*(K+1)*(K+.5))**(1/3),M)
    s=SplitIon(K,c,M,L).compute(False)
    it,res,gap=s.info
    k=s.k
    el=len(s.states)
    chem=-max(s.E[s.m>1.e-8])
    assert chem>s.shift
    assert (s.v+el*(el+1)/(2*k*k*s.lap)).min()>-chem
    assert res<1.e-9 and gap<2.e-6 and abs(sum(s.m)-s.Z)<1.e-5
    orth=max(np.max(abs(U[:,o>1.e-8].T@U[:,o>1.e-8]-np.eye(np.sum(o>1.e-8))),initial=0)
         for (e,U),o in zip(s.states,s.m.reshape(-1,M-1)))
    assert orth<1.e-9
    l,i=np.indices((el,M-1)).reshape(2,-1)
    n=l+i+1
    e=s.E
    occ=s.m
    cap=s.cap
    nxt=n==K+1; last=n==K
    assert nxt.sum()==K+1 and last.sum()==K
    ref1=-k*k/(2*K*K)
    ref2=-k*k/(2*(K+1)**2)
    top=max(e[last])
    bottom=min(e[nxt])
    split= k*(bottom-top)
    left=(cap[last]-occ[last]).sum()
    right=occ[nxt].sum()
    gap_lower=k*(min(e[last])-max(e[n==K-1]))
    above=occ[n>K+1].sum()
    below=(cap[n<K]-occ[n<K]).sum()
    assert abs(left+below-right-above)<1.e-5
    j1=(l[last]+.5)/K
    j2=(l[nxt]+.5)/(K+1)
    err1=(e[last]-ref1)/s.nu-.5-ave(j1)
    err2=(e[nxt]-ref2)/s.nu-.5-ave(j2)
    smallerr=abs(np.r_[err1,err2]).max()
    if ex:s.exchange()
    ans=dict(K=K,c=c,N=s.Z,k=k,nu=s.nu,Z=s.Z/s.nu,M=M,length=L,
             angular=el,it=it,res=res,gap=gap,orth=orth,
             shift=s.shift,chemical=chem,firstgap=split,lowergap=gap_lower,
             lower_holes=below,upper_count=above,xfer=right/(2*K*K),
             limit=limiting_upper(c),predgap=1-c*(112/(9*pi*pi)-10/(3*pi)),
             stop=int(l[last][np.argmax(e[last])]),start=int(l[nxt][np.argmin(e[nxt])]),
             bare_A0=(bottom-ref2)/s.nu-.5,bare_A1=(top-ref1)/s.nu-.5,
             maxerr=smallerr,D=s.R if ex else np.nan,
             seconds=time.monotonic()-start)
    rows=[dict(K=K,c=c,M=M,length=L,n=n[u],l=l[u],subshell=occ[u],cap=cap[u],
            scaled=k*(e[u]+.5),HF=(e[u]+.5*(k/n[u])**2)/s.nu-.5)
        for u in np.flatnonzero(last|nxt)]
    return ans,rows

def main(tag,workers,jobs):
    target=Path(__file__).resolve().parents[1]/'results'
    with (target/(tag+'.csv')).open('x',newline='') as o,(target/(tag+'_bands.csv')).open('x',newline='') as b,ProcessPoolExecutor(max_workers=workers) as pool:
        wr=None;fs={pool.submit(run,a):a for a in jobs}
        for f in as_completed(fs):
            try:z,rows=f.result()
            except Exception as e:print('failed',fs[f],repr(e),flush=True);continue
            if wr is None:
                wr=csv.DictWriter(o,fieldnames=list(z))
                wr.writeheader()
                wb=csv.DictWriter(b,fieldnames=list(rows[0]))
                wb.writeheader()
            wr.writerow(z);wb.writerows(rows);o.flush();b.flush()
            print(fs[f],*[float(z[g]) for g in ('firstgap','xfer','maxerr','seconds')],flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),sys.argv[3:])
