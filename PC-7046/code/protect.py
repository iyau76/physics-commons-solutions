"""Internal checks on the atomic moment and the local gradient."""
from both import *
def shield(g,a,y,p):
    return g/(1+(p*y*y*(1-a)/a)**2)
def main(L,q,N,m,target=1.274):
    r,w,k,n,g,a,lam,W,l,Lv=compute(L,q,N,m,expose=True)
    y=l/(1-l/.804)/(10/81)
    wt=w*r*r*k**4
    vals=[]
    for p in (0.,1.,4.,16.,64.,256.):
        for eta in [17/144,3/16]:
            g1=shield(g,a,y,p)
            base,h,a,W=terms([g1,a,lam,W,l,Lv],eta)
            c0=wt@base-4*eta*np.log(L)+eta*tfintegral()
            def C(t):
                j=t*a*a*W
                tail=.804*t/L**2-(.804+eta*.5)*t/(2*L**4)
                return c0+wt@(h*(j/(1+j)))+tail
            t=brentq(lambda x:C(x)-target,0.,500.) if c0<target else -1.
            row=[L,q,N,m,p,eta,c0,t,C(round(t)),C(59.)]
            vals.append(row)
            print(np.round(row[4:],8))
    with (out/('guard_'+'_'.join(sys.argv[1:5])+'.csv')).open('w',newline='') as f:
        c=csv.writer(f);c.writerow('L,q,N,m,protect,eta,C_base,t,C_round,C_59'.split(','));c.writerows(vals)
if __name__=='__main__':main(*map(int,sys.argv[1:5]))
