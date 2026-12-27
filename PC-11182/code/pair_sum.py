"""Independent floating checks of the Bessel sum, boundary sign and last shell.
No numerical input fixes a coefficient. Run from the paper directory with
python code/pair_sum.py [j_max=128] [quadrature scale=1].
"""
import numpy as np, csv, sys, math
from pathlib import Path
from scipy.special import jv, roots_legendre
from math import pi, log
out=Path(__file__).resolve().parents[1]/'results'
goal=-8/(3*pi**2)*(log(4/pi)+np.euler_gamma-3/4)
def wgt(q):
    # 2 z D(0,s), q=z^2=1-exp(-s). Series at the origin.
    y=np.empty_like(q)
    keep=q<.45
    y[keep]=np.polynomial.polynomial.polyval(q[keep],[48/(n+2)-150/(n+3)+105/(n+4) for n in range(52)])
    t=q[~keep]
    y[~keep]=-(((16*t-195)*t+210)*t+((96*t-300)*t+210)*np.log1p(-t))/(2*t**4)
    return y
p,wt=roots_legendre(12);p=(p+1)*.5;wt=wt*.5
def term(j,scale):
    # x=e^(s/2)=1+u^2, z=sqrt(x^2-1)/x
    cutoff=scale*1152*j**(-.50)
    n=math.ceil(j*cutoff*.39)
    u0=np.sqrt(cutoff*np.arange(n+1)/n)
    u=(u0[:-1,None]+np.diff(u0)[:,None]*p).ravel()
    wt0=(np.diff(u0)[:,None]*wt).ravel()
    x=1+u*u
    z=u*np.sqrt(2+u*u)/x
    jac=2/(x*x*np.sqrt(2+u*u))
    J=jv(j,j*x);Jd=J/x-jv(j+1,j*x)
    K=pi*j*x/2*(Jd**2+z*z*J**2)
    e=2/(3*pi**2*j*j)*np.dot(wt0,wgt(z*z)*(K-z)*jac)
    return e-1/(9*pi**2*j*j),e
def check(n=128,scale=1.):
    total=0.; regular=0.;rows=[]
    for j in range(1,n+1):
        D,e=term(j,scale)
        total+=D;regular+=e
        # Exact 1/j^2 tail correction, no extrapolation of the smaller terms.
        cut=regular-1./54
        rows.append([j,D,j*j*D,e,total,cut,cut-goal])
        if j in [1,2,4,8,16,32,64,128,256,512] or j==n:
            print('j',j,'j2D',j*j*D,'regularized sum',cut,'minus exact',cut-goal,flush=True)
    print('exact',goal)
    label=f'{scale:g}'.replace('.','p')
    with (out/('pair_sum_'+label+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow('j D_j j2D_j e_j sum_D_j plus_tail minus_rule'.split())
        w.writerows(rows)
    with (out/'extended.csv').open() as f: a=list(csv.DictReader(f))
    with (out/'pair_rows.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['n','scaled_log_coefficient','defect','c_X_series','c_X_leading'])
        from decimal import Decimal as R,localcontext
        with localcontext() as cx:
            cx.prec=32;pi2=R('9.86960440108935861883449099987615')
            c0=R(7)*R('0.5772156649015328606065120900824')/9-R(2)/3
            for r in a:
                k=R(r['K']);H=k+R('0.5')
                coeff=k*(pi2*R(r['increment'])-16*k/3)
                defect=coeff-7/R(9)
                c0+=defect/k
                c1=pi2*R(r['X'])-8*H**2/3-7*H.ln()/9
                w.writerow([k,coeff,defect,c0,c1])
                if k in [1,8,32,64,104]:print('n',k,'coefficient, c_X',float(coeff),float(c0),float(c1))
if __name__=='__main__':
    check(int(sys.argv[1]) if len(sys.argv)>1 else 128,float(sys.argv[2]) if len(sys.argv)>2 else 1.)
