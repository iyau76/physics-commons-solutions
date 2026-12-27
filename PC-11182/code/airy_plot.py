"""Direct exchange quadrature and asymptotic checks for the Airy gas (unit force)."""
from airy_rows import *
from figures import panel,navy,teal,gold,grey,ice,ticks,plt,done,res
def numerical(phase):
    r=row((3*phase/(4*np.sqrt(2)))**(2/3),18,6)
    assert abs(phase-r['phase'])<1.e-9
    return r
def run():
    raw=[numerical(t*2*pi) for t in np.linspace(4.0,8.0,145)]
    scales=[numerical(t*pi) for t in sorted({2*j+q for j in [3,4,5,6,8,10,13,17,22,29,38,50,65,85,110,142] for q in (0,1)})]
    for name,rows in [('airy_wave',raw),('airy_peaks',scales)]:
        with open(res/(name+'.csv'),'w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    fig,(a,b)=plt.subplots(1,2,figsize=(7.25,2.65),gridspec_kw={'wspace':.38})
    p=np.array([r['phase'] for r in raw])
    panel(a,'a','Pair assignment')
    for key,col,label in [('midpoint_scaled',navy,'Midpoint'),('slater_scaled',teal,'Endpoint')]:
        a.plot(p/(2*pi),[r[key] for r in raw],color=col,lw=1.3,label=label)
    a.plot(p/(2*pi),-7/96-np.sin(p)/8,color=gold,ls=(0,(3,2)),lw=.92,label='Leading terms')
    a.axhline(-1/96,color=gold,lw=.92,ls=(0,(3,2)))
    a.set_xlabel(r'Phase $\phi/(2\pi)$')
    a.set_ylabel(r'$\pi^3 E\,(X-J)$')
    a.set_xlim(4,8);a.set_ylim(-.223,.140);ticks(a,[4,5,6,7,8])
    a.legend(ncol=2,loc='upper center',columnspacing=.9,handletextpad=.45,handlelength=1.5,fontsize=7.6,borderpad=.1)
    panel(b,'b','First surviving oscillation')
    T=12*np.array([r['phase'] for r in scales]);l=np.log(T/2)
    y=T*np.array([r['slater_scaled']+1/96 for r in scales])*np.cos(T/12)
    b.plot(l,l+np.euler_gamma-2.5,lw=1.15,color=gold,label=r'$\log(T/2)+\gamma_{\rm E}-5/2$')
    for i,col,mark,sign in [(0,navy,'o','+1'),(1,teal,'^','-1')]:
        b.plot(l[i::2],y[i::2],mark,mfc='white',mew=.94,ms=4.1,color=col,label=r'$\cos\phi='+sign+'$')
    b.set_xlabel(r'$\log(T/2)$')
    b.set_ylabel(r'$T\cos\phi\, [\pi^3 E\,(X_{\rm S}-J)+1/96]$')
    b.legend(loc='upper left',fontsize=7.4,handletextpad=.55,borderpad=.2)
    b.set_xlim(4.5,8.85)
    done(fig,'airy')
    print('range',min(T),max(T))
    print('last points deviation from formula',y[-4:]-(l[-4:]+np.euler_gamma-2.5))
if __name__=='__main__':run()
