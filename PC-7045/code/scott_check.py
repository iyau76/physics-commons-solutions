"""Direct Laguerre check of the two positions for Scott exchange.
This evaluates unexpanded orbitals. The finite integration limit and
interpolation of the Rydberg tail are numerical, not enclosures.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
import sys,csv
from scipy.special import roots_legendre,eval_genlaguerre
from math import sqrt,cos,pi,sin,ceil
from parts import tailweights
try:
    from threadpoolctl import threadpool_limits
except ImportError:
    from contextlib import nullcontext
    def threadpool_limits(limits=1): return nullcontext()

def orb(x,n):
    # n raised to the power 3/2 is absorbed into both columns.
    out=np.zeros((2,len(n),len(x)))
    for j,k in enumerate(n):
        z=2*x/k
        good=z<min(1380,4*k+120*(k**(1/3)+1))
        y=z[good]
        f=np.exp(-y*.5)
        out[0,j,good]=f*y*eval_genlaguerre(k-1,1,y)
        out[1,j,good]=2*f*eval_genlaguerre(k-1,0,y)-out[0,j,good]/k
    assert np.isfinite(out).all()
    return out

def grid(l,r,width,q):
    n=ceil((r-l)/width)
    a,w=roots_legendre(q)
    z=l+((a[:,None]+1)*.5+np.arange(n))*(r-l)/n
    z=z.ravel()
    return z*z,np.repeat(w,n)*z*(r-l)/n

def calc(s,cut,q,tol):
    M=s*cut
    n,w=tailweights(max(156,ceil(tol*M**.75)),18)
    x,dx=grid(sqrt(s),sqrt(M),2.,q)
    y,dy=grid(0.,sqrt(s),2.,q)
    u,du=orb(x,n);v,dv=orb(y,n)
    W=(du.T*w)@v-(u.T*w)@dv
    f=(x[:,None]+y-s)/(x[:,None]-y)**2
    X=pi*pi*s*(dx@(f*W**2)@dy)
    n,w=tailweights(max(156,ceil(tol*(2*s)**.75)),18)
    p,z=orb(np.array([s]),n)
    G=.5*np.sum(w*(z.ravel()**2+(2/s-1/n**2)*p.ravel()**2))
    L=s*s*(3*pi*G)**(4/3)
    a,c=roots_legendre(ceil(q*(sqrt(s)+3)))
    a=.5*(1+a)
    u,d=orb(s*(1+a),n);v,e=orb(s*(1-a),n)
    W=w@(d*v-u*e)
    Y=pi**2*s*s*.5*((c*(1/a-a/3))@(W*W))
    t=sqrt(8*s)
    return [s,cut,q,tol,sin(2*t),s*(L-4),-1/12-1.5*sin(2*t),s*(Y-L),5/24-1.5*sin(2*t),s*(X-L),7/24]
if __name__=='__main__':
    with threadpool_limits(limits=1),open('results/'+sys.argv[1]+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow('s cut q tail sin L asymL av asymAv end asymEnd'.split())
        for x in sys.argv[5:]:
            r=calc(float(x),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]))
            print(np.round(r,6),flush=True)
            w.writerow(r);f.flush()
