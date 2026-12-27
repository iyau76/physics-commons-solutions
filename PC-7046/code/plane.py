"""Plane-wave evaluation of periodic convolutions on the primitive-cell grid.
Cubic interpolation of the Fourier symbol in log k_F. Exact transpose of that interpolation.
"""
from moments import *
import scipy.fft as fft

if HAS_NUMBA:
    @njit(cache=False,fastmath=True)
    def folded(n,kind,q,cutoff):
        width=int(cutoff/q)+1
        L=width*width+1
        t=q*np.sqrt(np.arange(L,dtype=np.float64))
        f=np.exp(-t)
        g=.25*(1.+t)*f
        y=np.zeros((n,n,n//2+1))
        z=y.copy()
        for i in range(-width,width+1):
            a=i%n
            for j in range(-width,width+1):
                b=j%n
                if i*i+j*j>width*width:continue
                for k in range(-width,width+1):
                    c=k%n
                    if c>n//2:continue
                    s=i*i+j*j+k*k
                    if kind==2:s=4*s-(i+j+k)**2
                    if s>=L:continue
                    y[a,b,c]+=f[s];z[a,b,c]+=g[s]
        return y/y[0,0,0],z/(4*z[0,0,0])
else:
    def folded(n,kind,q,cutoff):
        width=int(cutoff/q)+1
        L=width*width+1
        t=q*np.sqrt(np.arange(L,dtype=np.float64))
        f=np.exp(-t)
        g=.25*(1.+t)*f
        idx=np.arange(-width,width+1,dtype=np.int64)
        c_ok=(idx%n)<=(n//2)
        ks=idx[c_ok]
        ck=(ks%n)
        y=np.zeros((n,n,n//2+1),dtype=np.float64)
        z=np.zeros_like(y)
        for i in idx:
            ai=int(i%n)
            rem=width*width-int(i*i)
            if rem<0:continue
            js=idx[idx*idx<=rem]
            bj=js%n
            s=int(i*i)+js[:,None]**2+ks[None,:]**2
            if kind==2:
                s=4*s-(int(i)+js[:,None]+ks[None,:])**2
            mask=s<L
            if not np.any(mask):continue
            jj,kk=np.nonzero(mask)
            ss=s[jj,kk]
            np.add.at(y,(ai,bj[jj],ck[kk]),f[ss])
            np.add.at(z,(ai,bj[jj],ck[kk]),g[ss])
        return y/y[0,0,0],z/(4*z[0,0,0])

def periodic(cell,step=.125):
    shape=tuple(cell.mesh)
    axis=tuple(range(3))
    a=cell.lattice_vectors()
    if np.allclose(a,np.eye(3)*a[0,0]):kind=1;length=a[0,0]
    elif np.allclose(a,(np.ones((3,3))-np.eye(3))*a[0,1]):kind=2;length=2*a[0,1]
    else:raise ValueError('use a cubic or FCC primitive lattice')
    assert len(set(shape))==1
    table={}
    def symbol(i):
        if i not in table:
            q=2*pi/(length*np.exp(i*step))
            table[i]=folded(int(shape[0]),kind,q,36.)
        return table[i]
    class Periodic:
        def __init__(self,coords,w,k2):
            assert len(w)==np.prod(shape) and np.ptp(w)==0
            s=.5*np.log(k2)/step
            j=np.floor(s).astype(int);t=s-j
            self.pref=pi**2/(k2*np.sqrt(k2))
            self.plan=[]
            # Four point Lagrange interpolation on each interval with nodes i-1,...,i+2.
            # Hermite (Catmull-Rom) slopes give a C1 instead of a C0 interpolant.
            for i in range(j.min()-1,j.max()+3):
                ids=np.nonzero((j>=i-2)&(j<=i+1))[0]
                if not len(ids):continue
                x=s[ids]-i;l=np.abs(x)
                a=np.where(l<=1.,1-2.5*l*l+1.5*l**3,2.-4*l+2.5*l**2-.5*l**3)
                b=np.where(l<=1.,-5*l+4.5*l**2,-4+5*l-1.5*l**2)*np.sign(x)
                self.plan.append((ids,self.pref[ids]*a,self.pref[ids]*(b/(3*step)-a),*symbol(i)))
        def apply(self,f,order):
            F=fft.rfftn(f.reshape(shape))
            y=np.zeros((4,len(f)))
            for ids,a,b,K,L in self.plan:
                z=fft.irfftn(K*F,s=shape,axes=axis).ravel()[ids]
                y[0,ids]+=a*z;y[2,ids]+=b*z
                if order>2:
                    z=fft.irfftn(L*F,s=shape,axes=axis).ravel()[ids]
                    y[1,ids]+=a*z;y[3,ids]+=b*z
            return y
        def adjoint(self,x,y):
            v=np.zeros_like(x);out=0.
            nonzero=np.any(y)
            for ids,a,b,K,L in self.plan:
                v[ids]=a*x[ids]
                out=out+K*fft.rfftn(v.reshape(shape))
                if nonzero:
                    v[ids]=a*y[ids]
                    out+=L*fft.rfftn(v.reshape(shape))
                v[ids]=0.
            return fft.irfftn(out,s=shape,axes=axis).ravel()
    return Periodic

class SimpleCubicCell:
    def __init__(self,length=5.0,mesh_n=11,fcc=False):
        self.mesh=[mesh_n,mesh_n,mesh_n]
        self._a=((np.ones((3,3))-np.eye(3))*(length/2.0)) if fcc else (np.eye(3)*float(length))
        self.vol=abs(float(np.linalg.det(self._a)))
    def lattice_vectors(self):
        return self._a
    def get_uniform_grids(self):
        m=self.mesh[0]
        g=np.arange(m,dtype=np.float64)/m
        u=np.stack(np.meshgrid(g,g,g,indexing='ij'),axis=-1).reshape(-1,3)
        return u@self._a

if __name__=='__main__':
    cell=SimpleCubicCell(5.0,11)
    x=cell.get_uniform_grids()
    w=np.full(len(x),cell.vol/len(x))
    op=periodic(cell,step=.06)
    finite_difference(x,w,op)
    r=np.zeros((4,len(x)));r[0]=.5
    m=Moments(r,x,w,op)
    print('constant density',abs(m.M-1).max(),abs(m.a-.25).max())
    assert np.max(abs(m.M-1))<1.e-10
