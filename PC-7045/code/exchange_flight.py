"""Independent Thomas--Fermi flights for the order-Z exchange term in finite.tex.
Periodic anomaly quadrature with a finite part at the direct ray.
These are resolution checks, not rigorous numerical enclosures."""
from hartree import np,pi,tf,time,math,Path,csv,sys
from scipy.optimize import brentq,minimize_scalar
from scipy.interpolate import make_interp_spline
from scipy.special import roots_legendre, zeta, digamma
from numba import njit
res=Path(__file__).resolve().parents[1]/'results'
kappa=7/24
def scott():
    """Use only the midpoints of the independent Coulomb enclosures in core_cert.py."""
    import json
    cert = json.loads((res/'core_bounds.json').read_text())
    def val(x): return float(x.removeprefix('[').split()[0])
    C=val(cert['constants']['C_S'])
    H=val(cert['offsets']['H_star'])
    nD=val(cert['panels'][-1]['nD'])
    assert abs(H+(np.log(4*np.sqrt(2))+np.euler_gamma-1.5)/6+nD-C)<3e-15
    return C,H,nD
def field():
    s=np.linspace(-37.,14.,22001)
    # U=log(r^2 p^2)
    U=make_interp_spline(s,np.log(-2*tf(np.exp(s)))+2*s,k=5)
    peak=brentq(lambda x:U(x,1),-5,5)
    return U,peak,np.exp(.5*U(peak))
def interval(j,U,peak):
    c=2*np.log(j)
    a=brentq(lambda x:U(x)-c,-37,peak,xtol=1.e-14)
    b=brentq(lambda x:U(x)-c,peak,14,xtol=1.e-14)
    return a,b
def orbit(j,U,peak,n,shift=.15):
    # At multiples of du=2pi/n: sources, at half intervals: targets.
    # The whole mesh is translated off the turning points.
    a,b=interval(j,U,peak); w=(b-a)/2
    h=pi/n
    def curve(u):
        t=u% (2*pi)
        da=2*w*np.sin(t/2)**2
        db=2*w*np.cos(t/2)**2
        s=np.where(da<db,a+da,b-db)
        y=U(s)-2*np.log(j)
        # Compute divided differences near the endpoints without loss of precision.
        for base,q in [(a,da),(b,-db)]:
            idx=(abs(q)<np.minimum(.010,w))
            if np.any(idx):
                z=q[idx]
                x=base+z*.5
                y[idx]=z*(U(x,1)+U(x,3)*z**2/24+U(x,5)*z**4/1920)
        assert y.min()>0,(j,y.min(),a,b)
        gap=np.expm1(y)
        dt=np.exp(2*s)*np.sqrt(da*db/gap)/j
        return s,dt,y
    u=(np.arange(2*n)+shift)*h
    s,dt,y=curve(u)
    x0,t0=roots_legendre(8)
    sg,dg,yg=curve(u[:,None]+.5*h*(1+x0[None,:]))
    da=j*.5*h*((dg*np.exp(-2*sg))@t0)
    ds=.5*h*(dg@t0)
    # coefficients in t(u+v)-t(u)=C v (1+c v+e v^2+...)
    a1=U(s,1)
    a2=U(s,2)
    t1=w*np.sin(u);t2=w*np.cos(u)
    y1=a1*t1;y2=a2*t1**2+a1*t2
    z=-np.expm1(-y)
    l=2*t1+np.cos(u)/np.sin(u)-.5*y1/z
    lp=2*t2-1/np.sin(u)**2-.5*(y2/z-y1*y1*np.exp(-y)/z**2)
    c=.5*l;e=(lp+l*l)/6
    p=j*np.exp(y*.5-s)
    u_r=t1*np.exp(s)/dt/p
    V=-.5*p*p
    Vr=V*(a1-2)*np.exp(-s)
    d=-4/(3*pi)*p**3
    Hess=Vr*np.exp(-s)+(d-3*Vr*np.exp(-s))*u_r**2
    aa=Vr*u_r/(2*p)
    dd=(3*u_r**2-1)*Vr**2/(8*p**2)+Hess/6
    # Recover time finite part from anomaly with the midpoint quadrature offset 1/2.
    du=2*h
    C0=1/(p*dt**2)
    C1=(aa/dt-c/dt**2)/p
    C2=dd/p
    adj=-C0*zeta(3,.5)/du**2-C1*zeta(2,.5)/du+C2*(np.log(du)+digamma(.5))
    adj+=(e-1.5*c*c)*C0+aa*c/(p*dt)+C2*np.log(dt)
    # extra Laplacian term, average angularly before replacing 2D by d/(9p)
    adj+=d/(18*p)*(np.log(2*p*p)+np.euler_gamma-3)
    return np.exp(s),dt,ds,da,adj
@njit(cache=False)
def paths(r,dt,ds,da,adj,m):
    # Linearity of each column: direct part and further radial periods.
    # Include both signs of initial radial velocity by averaging the two staggered grids.
    n=len(r);h=4*pi/n
    T=ds.sum();Q=da.sum()
    cos_q=np.cos(np.arange(m+1)*Q)
    sin_q=np.sin(np.arange(m+1)*Q)
    out=np.zeros((n,m+1))
    for i in range(n):
        t=0.;az=0.
        for delta in range(1,n,2):
            a=(i+delta-1)%n;b=(a+1)%n
            t+=ds[a];az+=da[a]
            # chord^2 = dr^2 + 4rr' sin^2(phi/2)
            ss=math.sin(az*.5)
            d=(r[i]-r[b])**2;R=4*r[i]*r[b]
            factor=h*dt[b]
            out[i,0]+=factor/(math.sqrt(d+R*ss*ss)*t*t)
            ss=math.sin(az);cc=math.cos(az)
            for k in range(1,m+1):
                gap=max(0.,1.-cc*cos_q[k]+ss*sin_q[k])
                out[i,k]+=factor/(math.sqrt(d+R*.5*gap)*(t+k*T)**2)
            t+=ds[b];az+=da[b]
        out[i,0]+=adj[i]
    for i in range(n):
        for k in range(m+1):out[i,k]*=dt[i]*h*.5
    return out
def sample(name,nj,n,m,r0s,offset=.5,shift=.15):
    U,peak,jc=field()
    cs,scott_shift,nn=scott()
    print('Cs,H_star,n_D',cs,scott_shift,nn,flush=True)
    print('Jmax',jc,'ngrid',n,'nj',nj,'m',m,flush=True)
    Rs=np.array([.01,.03,.1,.3,1.,3.,8.,1.e9])
    base=np.r_[Rs,r0s]
    # midpoint or shifted sampling in J at internal nodes. At J=0 a Gaussian removes the logarithm.
    t=time.monotonic()
    data=[]
    for i in range(nj):
        j=jc*(i+offset)/nj
        r,dt,ds,da,adj=orbit(j,U,peak,n,shift)
        M=paths(r,dt,ds,da,adj,m)
        row=np.exp(-(r[None,:]/base[:,None])**2)@M*j*jc/nj
        data.append(row)
        if (i+1)%max(1,nj//8)==0:
            print(i+1,'of',nj,'elapsed',time.monotonic()-t,flush=True)
    data=np.array(data)
    assert np.isfinite(data).all()
    np.savez(res/('flights_'+name+'.npz'),data=data,Rs=Rs,r0s=r0s,scott=cs,n=n,m=m,nj=nj,offset=offset,shift=shift)
    evaluate(name)
def evaluate(name):
    z=np.load(res/('flights_'+name+'.npz'))
    r0s,Rs=z['r0s'],z['Rs'];cs=scott()[0]  # the stored trajectories do not contain the nuclear addend
    a=z['data'].sum(0)
    m=a.shape[-1]-1
    err=np.genfromtxt(res/'windows.csv',names=True,delimiter=',',dtype=None,encoding='utf8')
    err=err[err['k']==max(err['k'])]
    assert np.allclose(Rs,err['radius'])
    ref=err['D']-err['prediction']*np.log(err['k'].astype(float))
    print('at k=',max(err['k']),np.round(ref,7))
    rows=[]
    for j,R0 in enumerate(r0s):
        v=a[:len(Rs)]-a[j+len(Rs)]
        sc=cs+kappa*(np.log(R0)-np.euler_gamma*.5)
        # Smooth the end of the image sum by fitting its tail to c/(m+1/2)^2.
        t=np.arange(m+1)
        b=v[:,m//2+1:].sum(axis=-1)/(zeta(2,m//2+1.5)-zeta(2,m+1.5))*zeta(2,m+1.5)
        result=sc+v.sum(axis=-1)+b
        print('R0',R0,'C=',np.round(result,7),'tail',b[-1])
        for i,R in enumerate(Rs):
            rows.append([R0,R,ref[i],sc,v[i,0],v[i,1:].sum(),b[i],result[i]])
    with (res/('flight_'+name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('R0','R','quantum96','scott','principal','returns','est_tail','classical'))
        w.writerows(rows)
if __name__=='__main__':
    name,nj,n,m=sys.argv[1:5]
    sample(name,int(nj),int(n),int(m),[.0001,.0003,.001,.003,.01],*map(float,sys.argv[5:]))
