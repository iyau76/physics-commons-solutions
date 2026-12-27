"""Continuous tuning of the linear term in the D family. Positive shift only.
The target 1.274 is a quadrature estimate in units pi^2, not an enclosure.
"""
from core_design import *
from scipy.optimize import brentq
def terms(args,eta):
    g,a,lam,W,l,Lv=args
    T=eta*a/(1-a+eta*a/.804)
    mix=g*(W+(1-W)*(1-lam)/3)
    D=l+lam*(1-g*W)*(Lv-l)+mix*(T-l)
    return D,mix*(.804-T),a,W
def tune(L,order,N,m,target,eta):
    r,w,k,n,*args=compute(L,order,N,m,expose=True)
    D,h,a,W=terms(args,eta)
    wt=w*r*r*k**4
    d0=wt@D-4*eta*np.log(L)+eta*tfintegral()
    def solve(pow):
        A=a*a*W**pow
        cum=wt*h
        def err(t):
            x=A*t
            tail=.804*t/L**2-(.804+eta*.5)*t/(2*L**4)
            return d0+cum@(x/(1+x))+tail-target
        x=brentq(err,0.,1.e7)
        v=x*A/(1+x)*cum
        return x,r[np.searchsorted(np.cumsum(v),.5*v.sum())],d0
    return solve
def pilot(eta):
    from control import load
    data,ev=load()
    n,w,y,M,b,a=data[:6]
    z=(1-a)/a
    g=np.maximum(b-1,0)**4;g=g/(1+g)
    W=np.exp(-((2*pi)**2/np.maximum(z,1.e-30))**2)
    def F(m):return m*y/(1+m*y/.804)
    q=data[8]/data[7]
    vac=np.maximum(1-q,0)**4
    lam=vac/(vac+q**4)
    mu=10/81
    D,h,a,W=terms([g,a,lam,W,F(mu),F(mu+(1/3-mu)*(y/2)**4/(1.+(y/2)**4))],eta)
    def E(power,t):
        x=t*a*a*W**power
        return ev(D+h*x/(1+x))
    return E
if __name__=='__main__':
    T=1.274
    eta=17/144
    L,q,N,m=map(int,sys.argv[1:5])
    f=tune(L,q,N,m,T,eta)
    test='pilot' in sys.argv
    if test:E=pilot(eta)
    with (out/('both_'+'_'.join(sys.argv[1:5])+'.csv')).open('w',newline='') as g:
        c=csv.writer(g);c.writerow('pow,match_t,median,C0,linear_target'.split(','))
        for p in [0.,.25,.5,1.,2.,4.,9.,16.,25.,36.,49.,64.,81.,100.]:
            t,r,d0=f(p)
            c.writerow([p,t,r,d0,T])
            if test:
                e,shift=E(p,t)
                print(p,round(t,5),round(r,2),round(np.mean(abs(e)),4),round(np.max(abs(e-E(p,0)[0])),5),np.round(shift,3))
            else:print(p,t,r,d0)
