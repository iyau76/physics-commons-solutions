"""Spherical neutral rHF. Rationally mapped Legendre-Lobatto collocation.
Unpolarized one-spin Fock square of the ensemble one-body matrix.
No identification of this square with the finite-Z ensemble derivative.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.special import roots_jacobi,eval_legendre
from scipy.linalg import eigh,solve,inv
from scipy.integrate import solve_ivp
from pathlib import Path
import csv, sys, time, math
from numpy import pi
try:
    from threadpoolctl import threadpool_limits
    threadpool_limits(limits=1)
except ImportError:
    def threadpool_limits(*args, **kwargs):
        return None
def tf(r):
    a=4*2**1.5/(3*pi)
    c=(12/a)**2
    sig=(np.sqrt(73)-7)/2
    start=16.;delta=np.exp(-sig*start)
    def rhs(s,y):
        l,w=y
        return 3-w,w+w*w-12*np.exp(l/2)
    sol=solve_ivp(rhs,(start,-40),[np.log1p(-delta),3-sig*delta],
                  method='DOP853',rtol=3.e-14,atol=2e-15,dense_output=True)
    b=sol.y[0,-1]+120
    z=np.log(r)-(b+np.log(c))/3
    return -np.exp(sol.sol(z)[0]-3*z-b)/r

def activity(E,capacity,N):
    order=np.argsort(E)
    m=np.zeros(len(E))
    m[order]=np.clip(N-np.cumsum(capacity[order])+capacity[order],0,capacity[order])
    return m

class Atom:
    def __init__(self,k,M=0,L=1.1,target=None,mode='hartree'):
        self.k=k; self.Z=round(k**3) if target is None else int(target)
        self.mode=mode
        n=self.M=int(M) if M else max(84,round(5.6*k+35))
        x=roots_jacobi(n-1,1,1)[0]
        self.r=r=L*(1+x)/(1-x)
        jac=2*L/(1-x)**2
        self.dr=2*jac/(n*(n+1)*eval_legendre(n,x)**2)
        self.D=2/((x[:,None]-x+np.eye(n-1))**2)
        np.fill_diagonal(self.D,n*(n+1)/(3*(1-x*x)))
        self.D/=jac[:,None]*jac
        self.t0=self.D/(2*k*k)
        self.lap=self.r**2
        self.Di=np.diag_indices(n-1)
        self.wr=r*np.sqrt(self.dr)*(-1.)**np.arange(n-1)
        self.coul=inv(self.D)/self.wr[:,None]/self.wr
        self.coul=(self.coul+self.coul.T)*.5
        self.v0=tf(r) if mode in ('hartree','tf') else (.5-1/r if mode=='bohr' else .5*r*r-1.)
    def orbitals(self,v):
        out=[]
        limit=2*max(2*self.k,1)
        for l in range(int(limit)+2):
            H=self.t0.copy()
            diag=l*(l+1)/(2*self.k**2*self.lap)+v
            if np.min(diag)>0 and l>0:break
            H[self.Di]+=diag
            # Standard real symmetric eigenproblem, re-evaluate Rayleigh values.
            e,U=eigh(H,driver='evd',check_finite=False)
            # Reproject the frontier. A raw diagonalization can mix levels
            # of energy O(k^-4) near the continuum after subtracting O(k^4)
            # matrix elements at the innermost node.
            near=abs(e)<4/self.k**2
            b=U[:,near]
            if b.shape[1]>1:
                _,w=eigh(b.T@(H@b),driver="evd",check_finite=False)
                U[:,near]=b@w
            e=np.sum(U*(H@U),axis=0)
            j=np.argsort(e)
            out.append((e[j],U[:,j]))
        if len(out)>limit: raise RuntimeError('angular cutoff')
        self.states=out
        self.E=np.concatenate([e for e,_ in out])
        self.C=np.hstack([u for _,u in out])
        self.cap=np.repeat(4*np.arange(len(out))+2,self.M-1)
        self.b=self.C**2
    def response(self,m):
        # Independent-particle static response at fixed subshell occupations.
        chi=0.
        for (e,u),o in zip(self.states,m.reshape(-1,self.M-1)):
            i,j=np.nonzero(np.triu(o[:,None]!=o,1))
            if not len(i):continue
            w=2*(o[i]-o[j])/(e[j]-e[i])/self.Z
            mat=u[:,i]*u[:,j]
            chi=chi+(mat*w)@mat.T
        return chi
    def update(self,v,m):
        # Screen the Hartree kernel by the orbital response.
        G=self.coul; B=self.b; E=self.E; cap=self.cap
        chi=self.response(m)
        f=(G@(B@m))/self.Z-1/self.r-v
        eye=np.eye(len(f))
        A=eye+G@chi
        ans=solve(A,np.column_stack([f,G/self.Z]),assume_a='gen',check_finite=False)
        p,K=ans[:,0],ans[:,1:]
        # Pairwise transfers are cheap in a small active set. Recheck all
        # subshells with the full linearized residual after each batch.
        t=m.copy(); lim=3.e-13/self.k**2
        used=0
        for outer in range(6):
            e=E+p@B
            lo=np.min(e[t<cap-1.e-10]); hi=np.max(e[t>1.e-10])
            if hi-lo<lim:break
            selected=(e>=lo-1./self.k**4)&(e<=hi+1./self.k**4)
            sel=np.where(selected)[0]
            u=t[sel];a=cap[sel];e=e[sel]
            T=np.ascontiguousarray(B[:,sel])
            for it in range(512):
                i=np.argmin(np.where(u<a-1.e-10,e,np.inf))
                j=np.argmax(np.where(u>1.e-10,e,-np.inf))
                if e[j]-e[i]<lim or i==j:break
                q=T[:,i]-T[:,j]
                d=K@q
                s=min(a[i]-u[i],u[j],(e[j]-e[i])/max(1.e-28,q@d))
                p+=d*s
                u[i]+=s;u[j]-=s
                e+=s*(d@T)
            used+=it
            t[sel]=u
        return p,t,used

    def compute(self,show=True,seed=None):
        k,r=self.k,self.r
        v=self.v0 if seed is None else seed
        m0=None
        for it in range(int(os.getenv('RHF_ITERATIONS','30'))):
            self.orbitals(v)
            if self.mode!='hartree':
                m=self.cap*(self.E<0)
                self.Z=int(sum(m));err=gap=np.nan;break
            m=activity(self.E,self.cap,self.Z)
            if m0 is not None:
                z=min(len(m0),len(m))
                if abs(m0[:z].sum()-self.Z)<1.e-6:
                    m[:]=0;m[:z]=m0[:z]
            d,t,nstep=self.update(v,m)
            gap=max(0,self.E[m>1e-8].max()-self.E[m<self.cap-1.e-8].min())*k**4
            err=np.max(abs((self.coul@(self.b@m))/self.Z-1/r-v)*np.minimum(r**1.2,k**3))
            if show:print('step',it, 'dV',f'{np.max(abs(d)*r):.3g}', 'res',f'{err:.2g}', 'gap',f'{gap:.2g}', 'mu',f'{self.E[m>1e-8].max()*k**4:.6g}','nmove',nstep,'Q',np.round(m[(m>1e-8)&(m<self.cap-1e-8)],4),file=sys.stderr,flush=True)
            if err<1.e-9 and gap<2.e-6: break
            omega=1.
            if it>=2 and gap>5.e-5 and err>2.e-6:
                omega=min(1.,max(0.06,0.0008/(np.max(abs(d)*r)*k)))
            v=v+d*omega
            m0=t
        else: raise RuntimeError(('SCF',k,err,gap))
        self.m=m;self.v=v
        self.mu=self.E[m>1e-8].max()*k**4
        self.info=(it,err,gap)
        return self

    def exchange(self):
        n=self.b@self.m
        k,r=self.k,self.r
        lda=.75*(3/pi)**(1/3)*n*np.cbrt(n/(4*pi*r**2*self.dr))
        L=len(self.states)
        u,w=np.polynomial.legendre.leggauss(2*L)
        A=np.polynomial.legendre.legvander(u,2*L-2)
        P=[]
        for (e,U),o in zip(self.states,self.m.reshape(-1,self.M-1)):
            j=o>1.e-10
            P.append(((U[:,j]*(.5*o[j])) @ U[:,j].T).ravel())
        Y=A[:,:L]@np.array(P)
        Y*=Y
        c=(A.T*(w/2))@Y
        x=np.zeros(len(r))
        for l,co in enumerate(c):
            m=self.D.copy();m[self.Di]+=l*(l+1)/r**2
            F=(2*l+1)*inv(m)/self.wr[:,None]/self.wr
            x+=np.einsum('ij,ij->i',F,co.reshape(m.shape))
        self.x=x*pi**2/k**2
        self.lda=lda*pi**2/k**2
        self.D=self.x-self.lda
        self.q=n
        self.R=self.D.sum()
        return self
def go(k,q=0,L=1.1,mode='hartree',show=True):
    t=time.monotonic()
    obj=Atom(k,q,L,mode=mode).compute(show).exchange()
    sub=(obj.m>1.e-8)&(obj.m<obj.cap-1.e-8)
    row=[mode,k,obj.M,L,obj.Z,len(obj.states),int(np.count_nonzero(obj.m>1e-8)),int(np.count_nonzero(sub)),*obj.info,obj.mu,obj.x.sum(),obj.lda.sum(),obj.R,*[np.exp(-(obj.r/d)**2)@obj.D for d in (.1,.3,1,3,8)],time.monotonic()-t]
    print(','.join(str(x) for x in row),flush=True)
    return obj
fields='mode,k,M,L,Z,Lmax,filled,open,iteration,residual,gap,mu,X,Dirac,D,d01,d03,d1,d3,d8,seconds'
if __name__=='__main__':
    print(fields,flush=True)
    for arg in sys.argv[1:]:
        a=arg.split(':');p=a[1:]
        go(float(a[0]),int(p[0]) if p else 0,float(p[1]) if len(p)>1 else 1.1,p[2] if len(p)>2 else 'hartree')
