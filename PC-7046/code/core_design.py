"""Hydrogenic integral in Eq. (twoC) of design.pdf. Numerical convergence study.
Usage: python code/core_design.py 64 16 480 18
One core.  No fits to neutral atoms.
"""
from hartree_scf import np, pi, tf, time, sys, Path, csv, threadpool_limits
from scipy.special import roots_legendre as gl
from parts import tailweights, orbitals
threadpool_limits(limits=1)
out=Path(__file__).resolve().parents[1]/'results'
def wave(x,N,m):
    r=x*x
    ns,w=tailweights(N,m)
    u,du=orbitals(x,ns,w)
    n=(w@(du*du+(2/r-1/ns[:,None]**2)*u*u))/(2*pi)
    dr=-(w@(u*u))/(pi*r*r)
    assert np.min(n)>0 and np.max(dr)<0
    return n,dr

def tfintegral():
    t,w=gl(240)
    u=np.exp(11*t-11);v=np.exp(6*t+6)
    # V is negative in hartree_scf.py
    return 2*(11*w@(-tf(u)*u-1)+6*w@(-tf(v)*v))

def kernel(r,k,w,f,c=1.,both=False):
    y=r[None,:];z=4*pi*w*f*r*r
    Z=np.empty_like(r);U=Z.copy()
    for j in range(0,len(r),96):
        s=slice(j,j+96)
        x=r[s,None];a=(k[s,None]/c)**2
        t=a*(y-x)**2;v=a*(y+x)**2
        m=1/((1+t)*(1+v))
        Z[s]=m@z
        if both:U[s]=(m**2*(1.+(v+t)/2))@z
    return (Z,U) if both else Z

def compute(L,order,N,m,expose=False):
    t,w0=gl(order)
    x=(.5*(1+t)+np.arange(L)[:,None]).ravel()
    r=x*x
    # Extend quadrature to infinity using a TF surrogate beyond L^2.
    v,w=gl(100)
    y=L*2/(1-v)
    w=np.r_[x*np.tile(w0,L),2*y*y*w/(1-v)]
    n,dn=wave(x,N,m)
    tail=y*y
    nt=(2/tail)**1.5/(3*pi*pi)
    n=np.r_[n,nt];dn=np.r_[dn,-1.5*nt/tail]
    r=np.r_[r,tail];k=np.cbrt(3*pi*pi*n)
    M=3*kernel(r,k,w,n)
    S=(n*(2*M/(1+M)))**8
    b,c=kernel(r,k,w,S,both=True)
    a=c/b
    B=3*b/n**7
    u=np.maximum(B**.125-1,0.)**4
    g=u/(1+u)
    P=kernel(r,k,w,n,2*pi)
    Q=kernel(r,k,w,n,4*pi)
    q=Q/(8*P)
    assert .125<=q.min() and q.max()<=2
    Lm=np.maximum(1-q,0.)**4
    lam=Lm/(Lm+q**4)
    W=np.exp(-(4*pi*pi*a/(1-a))**2)
    ss=(dn/(2*k*n))**2
    l=(10/81)*ss
    Lv=l+(1/3-10/81)*ss**5/(16+ss**4)
    l=l/(1+l/.804);Lv=Lv/(1+Lv/.804)
    if expose:
        ix=slice(0,len(x))
        return tuple(val[ix] for val in [r,w,k,n,g,a,lam,W,l,Lv])
    base=tfintegral()
    print('tail check k2 R/2',k[len(x)-1]**2*r[len(x)-1]/2,'TF constant',base,flush=True)
    results=[]
    ngrid=len(x)
    for name,eta in [('A',3/16),('H',17/144)]:
        T=eta*a/(1-a+eta*a/.804)
        simple=(1-g)*l+g*T
        res=(1-g*W)*Lv+g*W*T
        mix=g*(1+2*W)/3
        D=lam*res+(1-lam)*((1-mix)*l+mix*T)
        for label,vals in [('F',simple),('R',res),('D',D)]:
            summed=np.cumsum(w*r*r*k**4*vals)
            for j in [4,8,12,16,24,32,40,48,56,64,72,80,96,112,128]:
                if j>L:continue
                i=j*order-1
                core=summed[i]-4*eta*np.log(j)
                C=core+eta*base
                results.append([label,name,j*j,order,N,m,eta,core,eta*base,C,C/pi**2])
            print(label,name,'cutoff',results[-1][2],'C',np.round(results[-1][-2:],9))
    return results
if __name__=='__main__':
    L,q,N,m=map(int,sys.argv[1:5])
    t=time.monotonic()
    results=compute(L,q,N,m)
    f=out/('design_'+'_'.join(sys.argv[1:5])+'.csv')
    with f.open('w',newline='') as g:
        c=csv.writer(g);c.writerow('formula,eta_name,rmax,order,shells,interp,eta,C_nucleus,C_TF,C,C_per_pi2'.split(','))
        c.writerows(results)
    print(f.name,time.monotonic()-t)
