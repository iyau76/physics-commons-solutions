"""Subleading terms in the parabolic flight for the physical TF field.
Use the first variation, not finite differences of two singular flight integrals.
The Gauss checks below are floating point, not intervals.
"""
from math import pi
import numpy as np
from scipy.special import roots_legendre,gamma,digamma
from math import comb
A=1.7937386
d0=8*np.sqrt(2)/(3*pi)
B=-4*d0/3
def rule(n,l,r):
    x,w=roots_legendre(n)
    return .5*((1-x)*l+(1+x)*r),w*.5*(r-l)
def moments(v,z,t,small=False):
    if small:
        x,w=rule(16,0.,1.)
        x=x[:,None,None]*v
        K=w[:,None,None]*v*np.sqrt((1-x)**2+2*(1+z)*x)
        return [(K*x**i).sum(0) for i in range(5)]
    b2=4*t*t*(1-t*t)
    def row(x,R):
        J=[(x*R+b2*np.arcsinh(x/np.sqrt(b2)))/2,R**3/3]
        for i in range(2,5):
            J.append((x**(i-1)*R**3-(i-1)*b2*J[i-2])/(i+2))
        return J
    J=[a-b for a,b in zip(row(z+v,np.sqrt((1-v)**2+4*v*t*t)),row(z,np.ones_like(z)))]
    return [sum(comb(i,m)*(-z)**(i-m)*J[m] for m in range(i+1)) for i in range(5)]
def variation(v,t,small=False):
    z=2*t*t-1
    s=(1-v)**2+4*t*t*v
    T=v*(1+z*v+v*v/3)
    dd=(2-v)**2+8*t*t*v
    I=moments(v,z,t,small)
    def integ(m,i):
        return sum(comb(m,k)*v**(m-k)*(-1)**k*I[k+i] for k in range(m+1))
    X=-1.5*integ(1,0);Y=-v/2-1.5*integ(1,1)
    sr=2*((1+v*z)*X+(v+z)*Y)
    Tr=-z*v**2/2-v**3/3-1.5*(integ(2,0)+2*z*integ(2,1)+integ(2,2))-z*integ(3,0)-integ(3,1)
    Dr=(X*z+Y)/v+((2+v*z)*X+(2*z+v)*Y)/dd
    return (sr-s*(.5+2*Tr/T+Dr))/(T/v)**2/(.5*np.sqrt(dd))
def integrate(n,b=.005):
    t,w=rule(n,0,1)
    # t and (v-2) both quadratic at the nearest-return corner.
    w=4*t**3*w;t=t**2
    def var(v,small=False):
        return variation(v[:,None],t[None,:],small)@w
    v,q=rule(n,0.,1.)
    u,z=rule(n,b,1.)
    lo=z@((var(u,True)-u*u/12)/u**3)
    vv=np.array([b,2*b])
    k=(var(vv,True)-vv*vv/12)/vv**4
    lo+=b*b/2*(4*k[0]-k[1])/3
    left=2-v**2;right=2+v**2
    mid=(2*q*v)@(var(left)/left**3+var(right)/right**3)
    hi=q@(var(3/v)*v/9)
    shift=-.25+np.log(2)/24
    total=lo+mid+hi+shift
    return [lo,mid,hi,total,B*(total+(np.log(4)+np.euler_gamma-3)/12)]
def correct(delta,constant):
    """Missing integral of the difference from the parabolic law."""
    linear=9/40*A*np.sqrt(pi)/2*delta
    off=delta**1.5*(gamma(.75)/2)*(constant-d0/18*(np.log(delta)+.5*digamma(.75)))
    return linear,off
if __name__=='__main__':
    from pathlib import Path
    import sys
    for n in [24,48,80,128,180]:
        a=integrate(n)
        print(n,*('%+.10f'%x for x in a))
    assert abs(a[-1]+.8351969413)<5.e-8
    for b in (.008,.012,.020,.03):
        trial=integrate(64,b)
        print("small interval",b,"C_TF",trial[-1])
        assert abs(trial[-1]-a[-1])<2.e-8
    print('small v limit 1/12')
    t,w=rule(48,0.,1.)
    h=np.array([.1,.03,.01,.003,.001])
    z=(variation(h[:,None],t[None,:],True)@(2*t*w))/h**2
    print(z)
    assert abs(z[-1]-1/12)<2.e-6
    for name in (sys.argv[1:] or ['off5']):
        raw=np.genfromtxt(Path('results')/('flight_'+name+'.csv'),names=True,delimiter=',')
        for row in raw[raw['R']>1.e7]:
            delta=row['R0'];x=row['classical'];p,q=correct(delta,a[-1])
            print('delta',delta,'before / linear / TF',x,x+p,x+p+q)
