"""Airy exchange by direct real-space integration in two gauges.
No transform of the exchange density or asymptotic coefficient enters the integrals.
Force = 1. Wave functions are Ai(2^(1/3) * position).
"""
import os
for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[var]='1'
from functools import lru_cache
from pathlib import Path
import csv,sys,math
import numpy as np
from scipy.special import airy,kve,roots_legendre
from math import pi
k=2**(1/3)
@lru_cache(None)
def rule(N):
    return roots_legendre(N)
def panels(nodes,N):
    u,w=rule(N)
    a=np.asarray(nodes)
    m=(a[:-1]+a[1:])/2
    h=np.diff(a)/2
    return (m[:,None]+h[:,None]*u).ravel(),(h[:,None]*w).ravel()
def diagonal(mid,d,order=7):
    a,b=airy(mid)[:2]; D=[a,b]
    for n in range(2*order+1):
        D.append((mid*D[n]+(D[n-1] if n else 0))/((n+2)*(n+1)))
    ans=0
    for j in range(order,0,-1):
        m=2*j+1
        c=sum((-1)**(m-i)*D[i]*(m+1-i)*D[m+1-i] for i in range(m+1))
        ans=ans*d*d+(1-m)*c/2**(m-1)
    return ans
def G(x,ax,ap,y,by,bp,reg=True):
    d=x-y;m=(x+y)/2
    val=((ax*bp-ap*by)/d + m*ax*by-ap*bp)/(d*d)
    if reg:
        mask=abs(d)*np.sqrt(1+abs(m))<.32
        if np.any(mask):
            val[mask]=diagonal(m[mask],d[mask])
    return val
def H(v):
    """Ai(-v)-i Bi(-v), and its argument derivative, with exp(i phi) factored out."""
    c=-2/(pi*np.sqrt(3))
    z=-2j/3*v**1.5
    def mod(nu):
        w=np.empty_like(z)
        hi=(abs(z)>1.e6)
        w[~hi]=kve(nu,z[~hi]);u=z[hi];a=4*nu**2
        w[hi]=np.sqrt(pi/(2*u))*(1+(a-1)/(8*u)*(1+(a-9)/(16*u)))
        return w
    return 1j*c*np.sqrt(v)*mod(1/3), c*v*mod(2/3)
def row(E,n=16,l0=5):
    u=-k*E
    a0,b0=airy(u)[:2];B=b0*b0-u*a0*a0
    G0=-(2*u*B+a0*b0)/6
    density=2*G0/pi;pf=(3*pi*pi*density)**(1/3)
    s=k*B/(4*G0*pf)
    J=.75*(3/pi)**(1/3)*density**(4/3)
    cut=max(14.,u+9.)
    freq=math.sqrt(1+max(0,-u))
    start=max(4.,-u+l0/freq)
    # x above u, y below u. y in [-start,u] uses real Airy functions.
    npan=max(2,int((cut-u)*freq/5)+1)
    x,wx=panels(np.linspace(u,cut,1+npan),n)
    ax,ap=airy(x)[:2]
    y,wy=panels(np.linspace(-start,u,max(3,int((start+u)*np.sqrt(start)/3)+2)),n)
    by,bp=airy(y)[:2]
    X=wx@(G(x[:,None],ax[:,None],ap[:,None],y,by,bp)**2@wy)
    # y < -start. Smooth squared complex amplitude and real part of its square.
    length=start+u
    breaks=np.r_[0.,2.**np.arange(-max(1,int(np.log2(np.sqrt(start/length)))+1),1)]
    t,wt=panels(breaks,n)
    v=length/t**2-u
    by,bp=H(v)
    # Direct tail weight dv/dt times the 1/2 in (Re G)^2.
    mean=abs(G(x[:,None],ax[:,None],ap[:,None],-v,by,bp,False))**2
    X+=wx@(mean@(wt*length/t**3))
    t,wt=panels(np.array([0.,2.,5.,10.,20.,34.])/np.sqrt(start),n)
    v=start+1j*t
    by,bp=H(v)
    z=G(x[:,None],ax[:,None],ap[:,None],-v,by,bp,False)**2
    X+=np.real(.5j*(wx@(z@(wt*np.exp(4j/3*v**1.5)))))
    X*=k**4/pi
    # Midpoint.  x=u+d/2, y=u-d/2.
    d,wd=panels(np.linspace(0,2*(cut-u),npan*3+1),n)
    x=u+d/2;y=u-d/2
    a,ap=airy(x)[:2];b,bp=airy(y)[:2]
    W=k**4/pi*((d*wd)@(G(x,a,ap,y,b,bp)**2))
    return {'E':E,'n':density,'s':s,'J':J,'X':X,'W':W,'slater':(X/J-1)/s**2,
          'midpoint':(W/J-1)/s**2, 'XF':(X*pi**3-E**2)*E,'JF':(J*pi**3-E**2)*E,
          'WF':(W*pi**3-E**2)*E,'slater_scaled':(X-J)*E*pi**3,
          'midpoint_scaled':(W-J)*E*pi**3, 'phase':4*np.sqrt(2)/3*max(0,E)**1.5}
def run():
    out=Path(__file__).resolve().parents[1]/'results'
    pts=[-1.,0.,1.,2.,3.,4.,5.,6.,8.,10.,12.,16.,20.,22.,25.,32.,48.,64.,80.,100.]
    print('E slater_scaled midpoint_scaled midpoint_offset slater/s^2 raw_change')
    rows=[]
    for E in pts:
        a=row(E);b=row(E,24,9)
        b['method_change']=max(abs(a[p]-b[p]) for p in ['slater_scaled','midpoint_scaled'])
        b['midpoint_corrected']=b['midpoint_scaled']+np.sin(b['phase'])/8
        print(E,*[float('%.10g'%b[p]) for p in ['slater_scaled','midpoint_scaled','midpoint_corrected','slater','method_change']],flush=True)
        assert all(np.isfinite(v) for v in b.values()) and b['method_change']<2.e-6
        rows.append(b)
    with open(out/'airy_rows.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':run()
