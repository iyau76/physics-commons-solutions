"""Spin-balanced, rotationally invariant HF at integer nuclear charge.
Real radial rational-Lobatto collocation with independent spin pair weights.
Use the exact exchange derivative of the same quadrature as hartree_scf.
Convergence tests check stationarity and the variational comparison. No global
minimum is inferred. Also report the rHF(SCF without Fock) at the same mesh.

python code/fock_scf.py demo 1 Z2 Z4 Z10 Z18 8 12:126:1.42
"""
from hartree_scf import np,pi,sys,time,Path,csv,Atom,inv
import hartree_scf as hs
from multiscale import install
from concurrent.futures import ProcessPoolExecutor,as_completed
from near import base
import copy
RESULTS=Path(__file__).resolve().parent.parent/'results'

class RadialExchange:
    def __init__(self,a,L):
        self.n=n=a.M-1
        self.L=L
        # Coulomb Green matrix F_j=r_<^j/r_>^(j+1) in
        # collocation. Use only the upper triangle including the diagonal.
        self.ij=ii=np.triu_indices(n)
        self.d=np.where(ii[0]==ii[1],1.,2.)
        F=np.empty((2*L-1,len(self.d)))
        for j in range(2*L-1):
            D=a.D.copy();D[a.Di]+=j*(j+1)/a.lap
            C=inv(D,check_finite=False)*(2*j+1)/a.wr[:,None]/a.wr
            F[j]=((C+C.T)*.5)[ii]
        u,w=np.polynomial.legendre.leggauss(2*L)
        A=np.polynomial.legendre.legvander(u,2*L-2)
        self.B=np.ascontiguousarray(A[:,:L])
        self.S=((w/2)[:,None]*A)@F
    def P(self,a,m):
        Q=np.zeros((self.L,len(self.d)))
        for l,((e,V),o) in enumerate(zip(a.states,m.reshape(-1,self.n))):
            j=o>1.e-12
            if j.any():
                U=V[:,j]
                Q[l]=((U*(.5*o[j]))@U.T)[self.ij]
        return Q
    def deriv(self,P):
        return self.B.T@(self.S*(self.B@P))
    def tr(self,P,K):
        return np.einsum('li,li,i->',P,K,self.d)
    def sym(self,V):
        T=np.empty((self.n,self.n))
        T[self.ij]=V;T[self.ij[::-1]]=V
        return T

def diagonalize(a,V,G,K):
    out=[]
    for l,K0 in enumerate(K):
        H=a.t0-G.sym(K0)/a.Z
        H[a.Di]+=l*(l+1)/(2*a.k**2*a.lap)+V
        e,U=hs.eigh(H,driver='evd',check_finite=False)
        idx=abs(e)<4/a.k**2
        B=U[:,idx]
        if B.shape[1]>1:
            _,W=base(B.T@(H@B),driver='evd',check_finite=False)
            U[:,idx]=B@W
        e=np.sum(U*(H@U),axis=0)
        j=np.argsort(e);out.append((e[j],U[:,j]))
    a.states=out
    a.E=np.concatenate([x for x,u in out])
    a.cap=np.repeat(4*np.arange(len(out))+2,a.M-1)
    a.C=np.hstack([u for x,u in out]);a.b=a.C*a.C

def terms(a,m,X):
    # physical energies in Ha. Store D=-pi^2 * (Ex - ExLDA)/Z
    n=a.b@m
    R=a.r
    k=a.k
    E0=0.
    for l,((_,U),o) in enumerate(zip(a.states,m.reshape(-1,a.M-1))):
        j=o>1.e-12
        if not j.any():continue
        W=U[:,j]
        E0+=o[j]@np.sum(W*(a.t0@W+(l*(l+1)/(2*k*k*R*R)-1/R)[:,None]*W),axis=0)
    ld=.75*(3/pi)**(1/3)*(n@np.cbrt(n/(4*pi*R*R*a.dr)))
    J=.5*(n@a.coul@n)
    return dict(Etot=k**4*E0+k*(J-X),X=k*X,Dirac=k*ld,D=(X-ld)*pi*pi*k/a.Z)

def solve_one(arg,verbose=False):
    start=time.monotonic()
    spec,*opts=arg.split(':')
    if spec.startswith('Z'):
        z=int(spec[1:]);k=np.cbrt(z)
    else:k=float(spec);z=round(k**3);assert z==k**3
    M=int(opts[0]) if opts else max(92,int(5.6*k+38))
    radius=float(opts[1]) if len(opts)>1 else 1.42
    extra=int(opts[2]) if len(opts)>2 else 2
    damping=float(opts[3]) if len(opts)>3 else 1.
    hs.eigh=base
    if k>=16:install(k,M)
    a=Atom(k,M,radius).compute(False)
    L=len(a.states)+extra
    G=RadialExchange(a,L)
    Pr=G.P(a,a.m)
    Kr=G.deriv(Pr)
    Xr=G.tr(Pr,Kr)
    ref=terms(a,a.m,Xr)
    E0=ref['Etot'];V=a.v.copy();Nr=a.b@a.m
    rn=len(a.m)
    mr=np.zeros((M-1)*L)
    mr[:rn]=a.m
    m=mr.copy()
    s0=a.states.copy()
    mu0=a.E[a.m>1e-8].max()
    K=Kr.copy()
    lock=len(opts)>4 and opts[4] in ('lock','locktrace')
    fixed=len(opts)>4 and opts[4]=='fill'
    if len(opts)>4 and opts[4]=='qr':
        from fock_min import Trial
        assert k==8 and extra==2
        starter=Trial(k,M,radius)
        starter.run()
        m[:]=0
        for sl,(_,_,_,p) in zip(m.reshape(L,M-1),starter.data):sl[:len(p)]=p
        K=starter.K
        V=a.coul@starter.n/z-1/a.r
    if fixed:
        # Alternate initial determinant obtained by placing the last
        # partial-shell electrons at the largest angular momentum.
        sel=np.where((m>1e-8)&(m<np.repeat(4*np.arange(L)+2,M-1)-1e-8))[0]
        assert len(sel)>0
        q=m[sel].sum()
        assert q<=4*(sel[-1]//(M-1))+2
        m[sel]=0;m[sel[-1]]=q
        K=G.deriv(G.P(a,m[:rn]))
    if verbose:
        print(arg,'rHF',L,ref,mu0*k**4,flush=True)
        diff=abs(copy.copy(a).exchange().R-ref['D'])
        assert diff<1e-8,(arg,diff)
        rng=np.random.default_rng(35)
        W=rng.normal(size=Pr.shape)
        W*=np.linalg.norm(Pr)/np.linalg.norm(W)
        dP=G.deriv(W);u=1e-4
        test=(G.tr(Pr+u*W,Kr+u*dP)-G.tr(Pr-u*W,Kr-u*dP))/(2*u)
        assert abs(test-2*G.tr(W,Kr))<1e-8*Xr
    # Newton for direct response and admissible subshell transfers.
    # Use a Picard step for the nonlocal operator of the transferred state.
    qr=(len(opts)>4 and opts[4]=="qr")
    memory=[]
    for i in range(245):
        diagonalize(a,V,G,K)
        if fixed or lock:
            h=a.coul@(a.b@m)/z-1/a.r-V
            dv=hs.solve(np.eye(M-1)+a.coul@a.response(m),h)
            mn=m
        else:
            dv,mn,_=a.update(V,m)
        dV=np.max(abs((a.coul@(a.b@m))/z-1/a.r-V)*np.minimum(a.r**1.2,k**3))
        mu=a.E[m>1e-8].max()
        gap=max(0,mu-a.E[m<a.cap-1.e-8].min())*k**4
        if lock:
            # A multiplier is allowed separately for every angular momentum.
            # Report the violation of the global Aufbau rule separately.
            unrelaxed_gap=gap
            gap=max([0.]+[max(e[u>1.e-8])-min(e[u<4*l+2-1.e-8])
                for l,((e,_),u) in enumerate(zip(a.states,m.reshape(L,M-1))) if max(u)>1.e-8])*k**4
        P=G.P(a,mn); Kn=G.deriv(P)
        dK=np.sqrt(G.tr(Kn-K,Kn-K))/np.sqrt(G.tr(Kr,Kr))
        dm=np.max(abs(mn-m))
        if verbose:print(i,'dv,gap,dK,dm',*(f'{x:.2e}' for x in [dV,gap,dK,dm]),'mu',mu*k**4,'partial',np.round(m[(m>1.e-8)&(m<a.cap-1.e-8)],5),flush=True)
        if dV<3.e-9 and gap<2.e-6 and dK<5.e-9 and dm<1.e-5:break
        beta=damping
        if i>14:beta=min(beta,.66)
        if i>38:beta=min(beta,.36)
        if i>100:beta=min(beta,.13)
        if fixed and i>10 and dV<1.e-9 and dK<1.e-9 and gap>1.e-6:fixed=False
        if qr and dm<1.e-7:
            # Extrapolate in the joint Hartree and exchange residual subspace.
            residual=np.concatenate([(a.coul@(a.b@m)/z-1/a.r-V)*z,(Kn-K).ravel()])
            memory.append((V+dv,Kn,residual))
            memory=memory[-7:]
            B=np.array([t[-1] for t in memory])
            T=B@B.T
            lam=np.linalg.solve(T+max(np.trace(T)*1.e-12,1.e-34)*np.eye(len(T)),np.ones(len(T)))
            lam/=np.sum(lam)
            V=sum(q*t[0] for q,t in zip(lam,memory))
            K=sum(q*t[1] for q,t in zip(lam,memory))
            m=mn
        else:
            V=V+beta*dv
            K=K+beta*(Kn-K)
            m=m+beta*(mn-m)
    else: raise RuntimeError(('radial HF',arg,dV,gap,dK,dm))
    a.v=V;a.m=m
    P=G.P(a,m)
    Kn=G.deriv(P)
    X=G.tr(P,Kn)
    val=terms(a,m,X)
    dn=a.b@m-Nr
    U=.5*dn@a.coul@dn*k/z
    # nonnegative occupied/empty transition cost, relative to rHF
    T=0.
    for l,((e,u),p,mr0) in enumerate(zip(a.states,m.reshape(L,M-1),mr.reshape(L,M-1))):
        j=p>1.e-12
        if l>=len(s0):
            if not j.any():continue
            H=a.t0.copy()
            H[a.Di]+=l*(l+1)/(2*k*k*a.lap)+(a.coul@Nr)/z-1/a.r-mu0
            T+=p[j]@np.sum(u[:,j]*(H@u[:,j]),axis=0)
            continue
        e0,C=s0[l]
        # use all occupied-to-empty overlaps to avoid subtracting deep levels
        cap=4*l+2
        mred=mr0>1e-12
        R=(C.T@u)**2
        delta=np.where(mred,(cap-mr0)-R@(cap-p),R@p)
        T+=(e0-mu0)@delta
    T*=k
    gain=(X-Xr)*k/z-T-U
    dE=(E0-val['Etot'])/z
    # operator disagreement in physical Hartree on each occupied radial orbital
    err=max(np.max(np.linalg.norm(k*G.sym(F)@V[:,o>1.e-9],axis=0),initial=0)
            for (_,V),o,F in zip(a.states,m.reshape(L,M-1),Kn-K))
    if verbose:print('HF',val,'gain',gain,'dE',dE,'err',err)
    assert np.sum(m[-(M-1):])<1.e-8 and abs(m.sum()-z)<1.e-6 and abs(dE-gain)<5.e-6 and gain>=-1e-7
    extra_fields={}
    if lock:
        assert np.array_equal(m,mr)
        extra_fields['free_gap']=unrelaxed_gap
        extra_fields['original_mu']=mu0*k**4
    if len(opts)>4 and opts[4] in ('locktrace','trace','detail'):
        from phase_trace import measure
        assert not np.any(m[rn:]>1.e-10)
        detail=RESULTS/f'near_{int(k)}.npz' if opts[4]=='detail' else None
        extra_fields.update(measure(a,m,mr,Nr,s0,mu0,detail))
    return dict(job=arg,k=k,Z=z,M=M,radius=radius,L=L,steps=i+1,dV=dV,gap=gap,dK=dK,dm=dm,opHa=err,
                mu=k**4*mu,partial=sum((m>1e-8)&(m<a.cap-1e-8)),transferred=.5*abs(m-mr).sum(),
                rHFtot=E0,rHFX=ref['X'],rHFD=ref['D'],**val,
                kinetic=T,direct=U,dx=(X-Xr)*k/z,gain=gain,check=dE-gain,seconds=time.monotonic()-start,**extra_fields)

def jobs():
    tag=sys.argv[1];workers=int(sys.argv[2])
    def emit(fp,w,row):
        if w is None:
            w=csv.DictWriter(fp,fieldnames=row.keys());w.writeheader()
        w.writerow(row);fp.flush()
        print(row['job'],row['steps'],row['D'],row['rHFD'],row['gain'],row['seconds'],flush=True)
        return w
    if tag=='test':
        for p in sys.argv[3:]:print(solve_one(p,True))
        return
    RESULTS.mkdir(exist_ok=True)
    with (RESULTS/(tag+'.csv')).open('w',newline='') as fp, ProcessPoolExecutor(max_workers=workers) as pool:
        w=None
        fut={pool.submit(solve_one,q):q for q in sys.argv[3:]}
        for f in as_completed(fut):
            try:w=emit(fp,w,f.result())
            except Exception as ex:print('failed',fut[f],repr(ex),flush=True)
if __name__=='__main__':jobs()
