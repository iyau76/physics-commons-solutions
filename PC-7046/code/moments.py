"""Two ratios for an independent gradient and atom logarithm. Hartree atomic units.
The nonlocal adjoint is evaluated on the same discretization as the energy.
Use unpolarized n and gradient, or apply exchange spin scaling separately.
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from math import pi
try:
    from threadpoolctl import threadpool_limits
    threadpool_limits(limits=1)
except ImportError:
    def threadpool_limits(*args, **kwargs):
        return None

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False
    def njit(*args, **kwargs):
        def _wrap(fn):
            return fn
        return _wrap

if HAS_NUMBA:
    @njit(cache=False,fastmath=True,error_model='numpy')
    def direct(x,w,k2,f,jmax):
        y=x[:,1].copy();z=x[:,2].copy();x=x[:,0].copy()
        g=f*w
        z2=np.zeros_like(f);z3=z2.copy();z4=z2.copy()
        for i in range(len(f)):
            a=b=c=0.
            xi=x[i];yi=y[i];zi=z[i];p=k2[i]
            for j in range(len(f)):
                dx=xi-x[j];dy=yi-y[j];dz=zi-z[j]
                u=1./(1.+p*(dx*dx+dy*dy+dz*dz))
                v=u*u*g[j]
                a+=v;b+=v*u
                if jmax>3:c+=v*u*u
            z2[i]=a;z3[i]=b;z4[i]=c
        return z2,z3,z4

    @njit(cache=False,fastmath=True,error_model='numpy')
    def reverse(x,w,k2,f2,f3):
        y=x[:,1].copy();z=x[:,2].copy();x=x[:,0].copy()
        g=f2*w;h=f3*w
        out=np.zeros_like(w)
        for i in range(len(w)):
            a=0.
            xi=x[i];yi=y[i];zi=z[i]
            for j in range(len(w)):
                dx=xi-x[j];dy=yi-y[j];dz=zi-z[j]
                u=1./(1.+k2[j]*(dx*dx+dy*dy+dz*dz))
                a+=u*u*(g[j]+u*h[j])
            out[i]=a
        return out
else:
    def direct(x,w,k2,f,jmax):
        g=f*w
        n=len(f)
        z2=np.zeros_like(f);z3=np.zeros_like(f);z4=np.zeros_like(f)
        for s in range(0,n,128):
            sl=slice(s,min(s+128,n))
            diff=x[sl,None,:]-x[None,:,:]
            r2=(diff*diff).sum(axis=2)
            u=1.0/(1.0+k2[sl,None]*r2)
            v=u*u
            z2[sl]=v@g
            vu=v*u
            z3[sl]=vu@g
            if jmax>3:
                z4[sl]=(vu*u)@g
        return z2,z3,z4

    def reverse(x,w,k2,f2,f3):
        g=f2*w;h=f3*w
        n=len(w)
        out=np.zeros_like(w)
        for s in range(0,n,128):
            sl=slice(s,min(s+128,n))
            diff=x[sl,None,:]-x[None,:,:]
            r2=(diff*diff).sum(axis=2)
            u=1.0/(1.0+k2[None,:]*r2)
            u2=u*u
            out[sl]=(u2*g[None,:]+u2*u*h[None,:]).sum(axis=1)
        return out

class Finite:
    def __init__(self,coords,weights,k2):
        self.x=np.ascontiguousarray(coords)
        self.w=np.ascontiguousarray(weights)
        self.k2=k2
    def apply(self,f,order):
        t,u,v=direct(self.x,self.w,self.k2,f,order+1)
        return t,u,(-4/3)*(t-u),-2*(u-v)
    def adjoint(self,a,b):
        return reverse(self.x,self.w,self.k2,a,b)

mu=10/81
kappa=.804
cx=.75*(3/pi)**(1/3)
eta_A=3/16
eta_H=17/144
class Moments:
    def __init__(self,rho,coords,w,op=Finite):
        self.rho=rho
        self.coords=coords
        self.weight=w
        self.mask=idx=(rho[0]>1.e-17) if op is Finite else np.ones(len(w),dtype=bool)
        self.w=w[idx]
        self.n=n=np.maximum(rho[0,idx],1.e-24)
        if not len(n):return
        self.grad=grad=rho[1:4,idx]
        k2=np.cbrt(3*pi**2*n)**2
        self.denom=4*k2*n*n
        self.C=cx*n**(4/3)
        ss=(grad*grad).sum(axis=0)/self.denom
        self.L=mu*ss/(1.+(mu/kappa)*ss)
        self.dL=mu/(1.+(mu/kappa)*ss)**2
        self.slope=self.dL*ss
        self.op=op(coords[idx],self.w,k2)
        t,_,dt,_=self.op.apply(n,2)
        self.M=M=3*t
        self.dM=3*dt
        self.S=S=(n*(2*M/(1+M)))**8
        self.T,U,self.dt,self.du=self.op.apply(S,3)
        self.a=U/self.T
        self.b8=(3*self.T)**.125/n**.875
        if np.any(self.a>1.+1.e-7) or np.any(self.a<0) or np.any(self.M<=0) or not np.isfinite(self.b8).all():
            raise FloatingPointError(('kernel',min(self.a),max(self.a),min(self.M)))
    def delta(self,eta,c=1.,deriv=True):
        """Change from PBEsol exchange and derivatives w.r.t. n, grad n."""
        if isinstance(eta,tuple):
            # Equal-weight mixing at the same trial density. Evaluate derivatives
            # before the Fock build, never average independently converged energies.
            if not eta:raise ValueError('empty mixture')
            parts=[self.delta(a,c,deriv) for a in eta]
            scale=1./len(parts)
            return scale*sum(t[0] for t in parts), (scale*sum(t[1] for t in parts) if deriv else None)
        if isinstance(eta,dict):return self.resolved(**eta,c=c,deriv=deriv)
        out=np.zeros_like(self.rho)
        if not len(self.n):return 0.,out
        v=np.maximum(self.b8-1.,0.)
        v4=v**4
        g=v4/(v4+c**4)
        dg=.5*self.b8*v**3*c**4/(v4+c**4)**2
        den=1+(eta/kappa-1)*self.a
        R=eta*self.a/den
        dR=eta/(den*den)
        cg=self.C*g
        delta=cg*(self.L-R)
        energy=self.w@delta
        if not deriv:return energy,None
        dB=self.C*dg*(self.L-R)
        da=-cg*dR
        t2=(dB-da*self.a)/self.T
        t3=da/self.T
        adjS=self.op.adjoint(t2,t3)
        ds=8*adjS*self.S
        adjM=ds/(self.M*(1.+self.M))
        nv=(4/3)*delta-(8/3)*cg*self.slope-7*dB+t2*self.dt+t3*self.du+ds+adjM*self.dM
        out[0,self.mask]=nv/self.n+self.op.adjoint(3*adjM,np.zeros_like(adjM))
        out[1:4,self.mask]=2*cg*self.dL/self.denom*self.grad
        return energy,out
    def resolved(self,eta,c=1.,deriv=True,muhi=1/3,threshold=2.,power=4,wave=1.,local_only=False,range_mix=False,bulk_mix=1/3,extra=0.,protect=0.,share=0):
        """Protect the inner valence region when the core distance is unresolved."""
        out=np.zeros_like(self.rho)
        if not len(self.n):return 0.,out
        y=(self.grad**2).sum(axis=0)/self.denom
        f=(y/threshold)**power
        f=f/(1+f)
        muv=mu+(muhi-mu)*f
        d=1+muv*y/kappa
        L=muv*y/d
        dL=(muv+power*(muhi-mu)*f*(1.-f))/d**2
        v=np.maximum(self.b8-1.,0.)
        v4=v**4
        g=v4/(v4+c**4)
        dg=.5*self.b8*v**3*c**4/(v4+c**4)**2
        u=np.maximum(1.-self.a,1.e-14)
        if protect:
            # The nuclear estimate and s^2 are comparable in a Coulomb annulus.
            # In a molecular core another heavy centre can distort only the first.
            phi=1/(1+(protect*y*y*u/self.a)**2)
            g=g*phi
            dg=dg*phi
            gp=2*g*(1-phi)
            gpa=gp/(u*self.a)
            gpy=-2*gp/np.maximum(y,1.e-50)
        t=((2*pi*wave)**2*self.a/u)**2
        W=np.exp(-t)
        dW=-2*t*W/(self.a*u)
        den=1+(eta/kappa-1)*self.a
        R=eta*self.a/den
        dR=eta/(den*den)
        if extra:
            if extra<0 or local_only:raise ValueError("nonnegative linear correction on a nonlocal model")
            x=extra*self.a**2*W
            dx=extra*self.a*(2*W+self.a*dW)
            dR=dR/(1+x)+(kappa-R)*dx/(1+x)**2
            R=R+(kappa-R)*x/(1+x)
        if local_only:W[:]=0.;dW[:]=0.
        if range_mix:
            N=self.n
            k2=np.cbrt(3*pi*pi*N)**2
            if not hasattr(self,'scaleop'):
                self.scaleop=[type(self.op)(self.coords[self.mask],self.w,k2/b**2) for b in (2*pi,4*pi)]
                self.scalevals=[op.apply(N,2) for op in self.scaleop]
            (P,_,dP,_),(Q,_,dQ,_)=self.scalevals
            q=Q/(8*P)
            assert np.min(q)>0
            r=np.maximum(1-q,0.)
            pool=r**4+q**4
            lam=r**4/pool
            lambda_log=-4*r**3*q**4/pool**2
        else:
            N=self.n;lam=1.;lambda_log=0.
        C=self.C
        m=bulk_mix*(1-lam)
        mix=W+m*(1.-W)
        A=lam*(1-g*W)
        B=g*mix
        # In the convex average of D and Y, share=+1 multiplies D by
        # H and share=-1 multiplies Y by 2-H. Both see the same density.
        # This is the exact derivative of H with respect to log(Q/8P).
        if share:
            assert share in (-1,1) and range_mix
            H=(1-lam)**4
            dH=-4*(1-lam)**3*lambda_log
            adjust=C*share*dH*(A*(self.L-L)+B*(self.L-R))
            C=C*(1+share*(H-1))
        delta=C*(A*(self.L-L)+B*(self.L-R))
        energy=self.w@delta
        if not deriv:return energy,None
        dB=C*dg*(-lam*W*(self.L-L)+mix*(self.L-R))
        da=C*(g*dW*(-lam*(self.L-L)+(1-m)*(self.L-R))-B*dR)
        dy=C*(A*(self.dL-dL)+B*self.dL)
        if protect:
            mixadj=C*(-lam*W*(self.L-L)+mix*(self.L-R))
            da+=mixadj*gpa
            dy+=mixadj*gpy
        dlog=C*lambda_log*((1-g*W)*(self.L-L)-g*bulk_mix*(1-W)*(self.L-R))
        if share:dlog+=adjust
        t2=(dB-da*self.a)/self.T
        t3=da/self.T
        ds=8*self.op.adjoint(t2,t3)*self.S
        adjM=ds/(self.M*(1+self.M))
        nv=(4/3)*delta-(8/3)*dy*y-7*dB+t2*self.dt+t3*self.du+ds+adjM*self.dM
        zero=np.zeros_like(adjM)
        if range_mix:
            nv+=dlog*(dQ/Q-dP/P)
            out[0,self.mask]=(nv/N+self.op.adjoint(3*adjM,zero)+
           self.scaleop[1].adjoint(dlog/Q,zero)-self.scaleop[0].adjoint(dlog/P,zero))
        else:
            out[0,self.mask]=nv/N+self.op.adjoint(3*adjM,zero)
        out[1:4,self.mask]=2*dy/self.denom*self.grad
        return energy,out

def finite_difference(coords,w,op=Finite):
    rng=np.random.default_rng(917)
    rho=.1*np.exp(rng.normal(size=(4,len(w))))
    rho[1:]-=.15
    p=rng.normal(size=rho.shape)*rho
    for eta in (eta_A,eta_H,dict(eta=eta_A),dict(eta=eta_H,wave=.25),dict(eta=eta_H,range_mix=True),dict(eta=eta_H,range_mix=True,extra=59.),dict(eta=eta_H,range_mix=True,protect=16.,extra=59.),
                (dict(eta=eta_H,range_mix=True),dict(eta=eta_H,range_mix=True,protect=4.,extra=59.03)),
                (dict(eta=eta_A,range_mix=True),dict(eta=eta_A,range_mix=True,protect=4.)),
                (dict(eta=eta_H,range_mix=True,share=1),dict(eta=eta_H,range_mix=True,share=-1,protect=4.,extra=59.03)),
                (dict(eta=eta_A,range_mix=True,share=1),dict(eta=eta_A,range_mix=True,share=-1,protect=4.))):
        E,V=Moments(rho,coords,w,op).delta(eta)
        dot=(V*p).sum(axis=0)@w
        def f(x):
            return Moments(rho+x*p,coords,w,op).delta(eta,deriv=False)[0]
        step=2.e-5
        fd=(f(step)-f(-step))/(2*step)
        print('FD',eta,E,dot,fd,abs(dot-fd))
        assert abs(dot-fd)<2.e-8*max(abs(E),abs(dot),1.e-4)
if __name__=='__main__':
    rng=np.random.default_rng(42)
    coords=rng.uniform(-2,2,(301,3))
    weights=rng.uniform(.04,.36,301)
    finite_difference(coords,weights)
    r=.1*np.exp(rng.normal(size=(4,301)))
    E,V=Moments(r,coords,weights).delta(eta_A)
    for scale in (.1,10.):
        a=r.copy()*scale**3
        a[1:]*=scale
        Es,Vs=Moments(a,coords/scale,weights/scale**3).delta(eta_A)
        print('scaling',scale,Es/scale-E)
        assert abs(Es/scale-E)<1.e-10
