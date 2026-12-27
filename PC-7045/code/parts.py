"""Evaluate finite parts in the analytic expression by independent quadrature.
No shell fit is used here. The radial cutoff is averaged over its last half
with beta(10,10) weights. Comparisons at multiple cutoffs estimate convergence,
not rigorous enclosures. Units: pi^2 times energy magnitude per electron.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='3'
from math import sqrt,pi,log,ceil
import mpmath as mp
import numpy as np
from scipy.special import airy,eval_genlaguerre as lag,roots_legendre as gl,betainc
from scipy.ndimage import spline_filter,map_coordinates
import sys,csv
gamma=np.euler_gamma
def panels(end,q,step=1):
    t,w=gl(q)
    x=((t[None,:]+1)*.5+np.arange(ceil(end/step))[:,None])*step
    return x.ravel(),np.tile(w*step*.5,len(x))
def smooth_cut(r,R):
    return betainc(10,10,np.clip(2-2*r/R,0,1))
def logmean():
    # E log((1+t)/2) for t~beta(10,10)
    t,w=gl(50);u=.5+.5*t
    return np.average(np.log((1+u)/2),weights=w*(u*(1-u))**9)
def turning(Rlist,q=16,step=.25):
    k=2**(-1/3)
    def L(s):
        z=k*s; a,b=airy(z)[:2]
        g=k**3/6*(-2*z*(b*b-z*a*a)-a*b)
        return 4*np.abs(3*pi*g)**(4/3)
    s,w=panels(40,q,step)
    pos=w@L(s)
    s,w=panels(max(Rlist),q,step)
    res=w*(L(-s)-s*s)
    # add analytic outer constant for X
    tx=(5/3-5*log(2)-2*gamma)/8
    return [(R,tx,pos+res@smooth_cut(s,R)+(log(R)+logmean())/12) for R in Rlist]

def tailweights(N,m):
    """Interpolation of n^3 times a shell product at a=1/n^2,
    followed by summation with exact power moments zeta(3+2j,N+1).
    """
    mp.mp.dps=80
    extra=np.rint((N+.5)/np.sin((np.arange(m)+.5)*np.pi/(2*m))).astype(int)
    assert len(set(extra))==m and min(extra)>N
    A=mp.matrix([[(mp.mpf(N)/int(n))**(2*j) for n in extra] for j in range(m)])
    b=mp.matrix([mp.zeta(3+2*j,N+1)*N**(2*j) for j in range(m)])
    ww=mp.lu_solve(A,b)
    return np.r_[np.arange(1,N+1),extra],np.r_[np.arange(1,N+1,dtype=float)**-3,
        np.array([float(t) for t in ww])]
def orbitals(qx,ns,w):
    r=qx*qx
    u=np.zeros((len(ns),len(r)));d=np.zeros_like(u)
    for i,n in enumerate(ns):
        t=2*r/n
        ok=r<min(2*n*n+55*(n**(4/3)+n),660*n)
        y=t[ok];e=np.exp(-y/2)
        u[i,ok]=y*e*lag(n-1,1,y)
        d[i,ok]=2*e*lag(n-1,0,y)-u[i,ok]/n
    return u,d

def nucleus(roots,q=18,mesh=.025,nshell=None,tail=16,vorder=0):
    # roots are outer cutoffs in sqrt(s)
    L=max(roots)
    ns,w=tailweights(nshell or (55+6*L),tail)
    m=max(vorder,9*L+65)
    a,b=gl(m);a=.5*(1+a);b=b*.5
    fac=8*pi*pi*b*a*(1-(1-a*a)**2/3)/(1-a*a)
    tg,wg=panels(L,q)
    s=tg*tg
    u,d=orbitals(tg,ns,w)
    g=(w[:,None]*(d*d+(2/s-1/ns[:,None]**2)*u*u)).sum(0)/2
    loc=s*s*(3*pi*g)**(4/3)
    # Precompute the Wronskian on a uniform grid in square-root radii.
    pad=24
    grid=mesh*np.arange(-pad,ceil(sqrt(2)*L/mesh)+pad+1)
    ug,dg=orbitals(grid,ns,w)
    A=(dg.T*w)@ug;A-=A.T;A*=.5
    spline_filter(A,order=5,output=A)
    exch=np.empty_like(loc)
    for j in range(0,len(s),64):
        v=tg[j:j+64,None]
        args=np.array([v*np.sqrt(2-a*a)/mesh+pad,v*a/mesh+pad])
        kernel=map_coordinates(A,args,order=5,prefilter=False)
        exch[j:j+64]=s[j:j+64]**2*((kernel*kernel)@fac)
    out=[]
    for root in roots:
        R=root**2
        val=wg*2*tg*smooth_cut(s,R)
        ell=log(R)+logmean()
        out.append((R,val@(exch-4)-ell/8,val@(loc-4)+ell/12))
    return out

if __name__=='__main__':
    second=len(sys.argv)>1
    edges=turning([24,32,48,64,80,96,128,160,192,224,256],q=22 if second else 16)
    roots=[8,10,12,14,16,20,24,28,32,36,40,44,48,52,56,60,64]
    cores=nucleus(roots,q=24,mesh=.018,nshell=570,tail=20,vorder=940) if second else nucleus(roots)
    mX=2/9-log(2)/6+float(list(csv.reader(open('results/bulk.csv')))[-1][1]); mL=2/9-log(2)/6
    outname='results/parts'+('_check' if second else '')+'.csv'
    with open(outname,'w',newline='') as out:
        w=csv.writer(out); w.writerow(['region','cutoff','X','L','D'])
        for region,data in [('T',edges),('N',cores),('M',[(0,mX,mL)])]:
            for R,X,L in data:w.writerow([region,R,X,L,X-L])
    print(outname)
    print('T',edges[-3:]);print('N',cores[-3:]);print('M',mX,mL)
    print('totals at finite cutoffs',mX+edges[-1][1]+cores[-1][1],mL+edges[-1][2]+cores[-1][2])

