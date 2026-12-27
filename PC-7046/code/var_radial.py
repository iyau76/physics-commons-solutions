"""Two normalized density moments. Physical densities, lengths, and potentials.
Return the exact derivatives of the finite quadrature, including both arguments
of each kernel, the observation-point Fermi scale, and all denominator powers.
No XC quadrature matrix depends on a hard spatial box.
"""
from hartree_scf import np,pi,roots_jacobi,eval_legendre
from scipy.special import roots_legendre
from scipy.sparse import csr_matrix
cx=3/(4*pi)
g=(1-np.log(2))/pi**2
cap=.804
beta=.06672455060314922
A0=2.356687099418718
class Sample:
    """Interpolate the radial functions vanishing at both endpoints, then square.
    In collocation the basis absorbs both quadrature weights and alternating signs.
    """
    def __init__(self,A,L,oversample=4):
        M=A.M
        ns=int(np.ceil(M*oversample*.5))*2
        z,w=roots_legendre(ns)
        t=np.r_[-1.,roots_jacobi(M-1,1,1)[0],1.]
        b=1/eval_legendre(M,t)
        p=b[None,:]/(z[:,None]-t)
        p=p/p.sum(axis=1,keepdims=True)
        self.P=np.ascontiguousarray(np.sqrt(w)[:,None]*p[:,1:-1]*
                          ((-1.)**np.arange(M-1)/np.sqrt(2*b[1:-1]**2/(M*(M+1)))))
        # Correct the one highest polynomial mode underintegrated by Lobatto.
        self.P+=(np.sqrt((2*M+1)/(M+2))-1)*self.P.mean(axis=1,keepdims=True)
        assert max(abs((self.P.T@self.P-np.eye(M-1))).ravel())<2.e-9
        self.r=L*(1+z)/(1-z)/A.k
        self.vol=4*pi*self.r**2*(w*2*L/(1-z)**2/A.k)
    def density(self,A,m):
        sel=m>1.e-14
        return ((self.P@A.C[:,sel])**2@m[sel])/self.vol
    def proj(self,v):
        t=self.P.T@(v[:,None]*self.P)
        return .5*(t+t.T)

class Shell:
    """Local polynomial transfer of radial shell charges, diagonal adjoint.

    The angular coordinate t satisfies r=scale*tan(t/2)^2. An interpolated
    density divided by (1+cos t)^6 is regular at both ends for bound atoms.
    The volume cancellation leaves a weight sin(t)^5 on the shell charges.
    Column normalization preserves the particle number exactly.
    """
    def __init__(self,A,L,oversample=4,order=8):
        M=A.M
        ns=int(np.ceil(M*oversample*.5))*2
        z,w=roots_legendre(ns)
        t=-roots_jacobi(M-1,1,1)[0]
        tt=np.arccos(t);u=np.arccos(-z)
        sv=(1-t*t)**2
        v0=sv*(A.dr*(1+t)**2/(2*L))
        v1=w*(1-z*z)**2
        self.r=L*(1+z)/(1-z)/A.k
        self.vol=4*pi*self.r**2*(w*2*L/(1-z)**2/A.k)
        # Extend the first and last stencil by reflection around 0 or pi.
        nodes=np.r_[-tt[:order][::-1],tt,2*pi-tt[-order:][::-1]]
        code=np.r_[np.arange(order)[::-1],np.arange(M-1),np.arange(M-1-order,M-1)[::-1]]
        loc=np.searchsorted(nodes,u)[:,None]+np.arange(order)-order//2
        d=nodes[loc]
        y=d[:,:,None]-d[:,None,:]+np.eye(order)
        den=y.prod(axis=2)
        poly=(u[:,None,None]-d[:,None,:])*(1-np.eye(order))+np.eye(order)
        co=poly.prod(axis=2)/den
        self.P=np.zeros((ns,M-1))
        np.add.at(self.P,(np.arange(ns)[:,None],code[loc]),co)
        self.P*=v1[:,None]/v0
        self.P/=self.P.sum(axis=0)
        assert max(abs(self.P.sum(axis=0)-1))<1e-11
    def density(self,A,m):
        return (self.P@(A.b@m))/self.vol
    def proj(self,v):
        return np.diag(self.P.T@v)

class Stencil(Sample):
    """Compact interpolation of radial amplitudes, then a polar normalization.

    Near t=0 a regular reduced s orbital is proportional to r. Removing
    its reference envelope r/(1+r/scale)^3 leaves the measure sin(t)^5 dt.
    Each resulting stencil has compact support before orthogonalization.
    """
    def __init__(self,A,L,oversample=4,order=10):
        M=A.M
        ns=int(np.ceil(M*oversample*.5))*2
        z,w=roots_legendre(ns)
        t=-roots_jacobi(M-1,1,1)[0]
        tt=np.arccos(t);u=np.arccos(-z)
        v0=(1-t*t)**2*(A.dr*(1+t)**2/(2*L))
        v1=w*(1-z*z)**2
        self.r=L*(1+z)/(1-z)/A.k
        self.vol=4*pi*self.r**2*(w*2*L/(1-z)**2/A.k)
        nodes=np.r_[-tt[:order][::-1],tt,2*pi-tt[-order:][::-1]]
        code=np.r_[np.arange(order)[::-1],np.arange(M-1),np.arange(M-1-order,M-1)[::-1]]
        loc=np.searchsorted(nodes,u)[:,None]+np.arange(order)-order//2
        d=nodes[loc]
        y=d[:,:,None]-d[:,None,:]+np.eye(order)
        den=y.prod(axis=2)
        poly=(u[:,None,None]-d[:,None,:])*(1-np.eye(order))+np.eye(order)
        co=poly.prod(axis=2)/den
        P=np.zeros((ns,M-1))
        np.add.at(P,(np.arange(ns)[:,None],code[loc]),co)
        P*=np.sqrt(v1[:,None]/v0)
        d,C=np.linalg.eigh(P.T@P)
        assert d.min()>.01
        self.P=P@((C/np.sqrt(d))@C.T)*(-1.)**np.arange(M-1)
        assert np.max(abs(self.P.T@self.P-np.eye(M-1)))<1.e-11

def local(r,k,vol,n):
    """Angular integral of k^3 w and its first moment, and their k d/dk."""
    xr=k*r
    left=np.searchsorted(r,r-1/k,'left')
    right=np.searchsorted(r,r+1/k,'right')
    ct=right-left
    ia=np.r_[0,ct.cumsum()]
    ii=np.repeat(np.arange(len(r)),ct)
    jj=left[ii]+np.arange(ia[-1])-ia[ii]
    x=xr[ii];b=k[ii]*r[jj];d=xr[ii]*2*b
    full=x+b<=1
    a=1-x*x-b*b
    K0=2*a*a+(2/3)*d*d
    K1=4/3*b*a*d-x*K0
    d0=7*K0-8*a
    d1=8*K1-8/3*b*d+8*x*a
    u=~full
    q=1-(x[u]-b[u])**2
    s=q*q/(3*d[u])
    alpha=b[u]-x[u]-q/(8*x[u])
    K0[u]=q*s;d0[u]=(7*q-6)*s
    K1[u]=K0[u]*alpha;d1[u]=(d0[u]+K0[u])*alpha+K0[u]/(4*x[u])
    def op(v):return csr_matrix((105/(64*pi)*k[ii]**3*v,jj,ia),shape=(len(r),len(r)))
    G0=op(K0);G1=op(K1)
    p=vol*n
    return G0@p,G1@p,op(d0)@p,op(d1)@p,G0,G1

def remote(r,k,vol,n):
    """B and dB/dlog k for a frozen n. Cache only rows on the transition."""
    B=np.empty_like(r);B1=np.empty_like(B)
    j=[]; H=[]
    p=n**(8/3)*vol
    for i in range(0,len(r),192):
        l=slice(i,i+192)
        u=1/(1+(k[l,None]*(r[l,None]+r))**2)
        v=1/(1+(k[l,None]*(r[l,None]-r))**2)
        A=k[l,None]**3/pi**2*u*v/n[l,None]**(8/3)
        B[l]=A@p
        B1[l]=(A*(2*u+2*v-1))@p
        t=(B[l]>1.25)&(B[l]<2)
        if t.any():
            j.append(i+np.where(t)[0]);H.append(A[t])
    return B,B1,(np.concatenate(j),np.vstack(H)) if j else ([],None)

def xc(r_all,vol_all,density,mode='XC',a=2.2623,b=-.0033570119465188317,mu=17/81,
       info=None):
    s=density>1.e-35
    r=r_all[s];vol=vol_all[s];n=density[s]
    k=np.cbrt(3*pi**2*n)
    v=np.zeros_like(density)
    W=vol*n
    ld=cx*(W@k)
    if mode=='D':
        v[s]=-k/pi
        return -ld,0.,ld,v
    M0,M1,T0,T1,G0,G1=local(r,k,vol,n)
    B,B1,(j,H)=remote(r,k,vol,n)
    z=np.clip((B-1.25)/.75,0.,1.)
    theta=z**3*(10+z*(-15+6*z))
    denom=n+M0;u=9*M1/denom
    t=u*u
    x=10*t/81; y=mu*t*(1+t*np.exp(a))/(1+t*np.exp(-a))
    Fx=x/(1+x/cap); Fy=y/(1+y/cap)
    f=-cx*k*(1+Fx+theta*(Fy-Fx))
    fB=-cx*k*(Fy-Fx)*(40*z*z*(1-z)**2)
    yp=mu*(1+2*t*np.exp(a)+t*t)/(1+t*np.exp(-a))**2
    fu=-cx*k*(2*u)*((1-theta)*(10/81)/(1+x/cap)**2+theta*yp/(1+y/cap)**2)
    fk=f.copy()
    if mode=='XC':
        z=pi*k*t/4
        p=A0*k/(1+beta*z/g)*np.exp(-b/g*(z/(1+z))**2)
        c=-g*np.log1p(p)
        cp=(p/(1+p))*(beta/(1+beta*z/g)+2*b*z/(1+z)**3)
        fk+=-g*p/(1+p)+cp*z
        fu+=cp*(pi*k*u/2)
    else:
        assert mode=='X'
        c=np.zeros_like(f)
    y=f+c+fk/3+fu*((9*T1-u*T0)/3-u*n)/denom+fB*((B1-8*B)/3)
    D=W*fu/denom
    y+=G0.T@(-u*D)+G1.T@(9*D)
    if H is not None:y+=8./3*n**(5/3)*(H.T@(W[j]*fB[j]))
    v[s]=y
    if info is not None:
        info.update(r=r,n=n,M0=M0,M1=M1,k=k,B=B,theta=theta,s=u,v=y,vol=vol,f=f,c=c)
    return W@f,W@c,ld,v

def check():
    from scipy.integrate import quad
    from hartree_scf import Atom
    a=Atom(np.cbrt(10),92,1.42).compute(False)
    np.set_printoptions(precision=7)
    q=Sample(a,1.42,4)
    n=q.density(a,a.m)
    kw={}
    r,w=q.r,q.vol
    x,c,ld,v=xc(r,w,n,info=kw)
    print('Ne charge',w@n,'exchange',x,ld,'correlation',c)
    assert abs(w@n-10)<1e-9
    rng=np.random.default_rng(966)
    def value(n):
        X,C,LL,V=xc(r,w,n)
        return X+C
    for d in (np.ones_like(n), np.sin(3*r), rng.normal(size=n.shape),
              ((n>0)&(n<1e-4)).astype(float)):
        den=n*d
        eps=1.e-4
        def diff(h):return (value(n+h*den)-value(n-h*den))/(2*h)
        num=(4*diff(.5*eps)-diff(eps))/3
        ana=den@(w*v)
        print('potential',num,ana,num-ana)
        assert abs(num-ana)<3e-9
    # Homogeneous coordinate scaling holds for any common quadrature grid
    la=3.4
    X,C,LL,V=xc(r,w,n,'X')
    X1,C1,LL1,V1=xc(r/la,w/la**3,n*la**3,'X')
    assert abs(X1-la*X)<1.e-10 and np.max(abs(v*0+V1-la*V))<1.e-8
    print('scaling',X1-la*X,np.max(abs(V1-la*V)))
    # Response against an occupied/unoccupied orbital rotation.
    mat=q.proj(v)
    u=a.C[:,0];t=a.C[:,2];p=q.P@u;z=q.P@t
    def along(h):
        return value(n+a.m[0]*(np.sin(h)*z+(np.cos(h)+1)*p)*
                     (np.sin(h)*z-2*np.sin(.5*h)**2*p)/w)
    h=1.e-4
    def slope(h):return (along(h)-along(-h))/(2*h)
    ana=2*a.m[0]*u@mat@t
    num=(4*slope(.5*h)-slope(h))/3
    print('orbital',num,ana,num-ana)
    assert abs(num-ana)<1.e-9
if __name__=='__main__':check()
