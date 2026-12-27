"""Summarize self-consistent spin-paired rotational HF without extrapolation.
From the project directory: python code/fock_summary.py
"""
import csv
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]/'results'
def rows(tags):
    for s in tags:
        with (root/(s+'.csv')).open() as f:
            for z in csv.DictReader(f):
                yield {t:(v if t=='job' else float(v)) for t,v in z.items()}

def eligible(z):
    return z['dV']<3e-9 and z['dK']<5e-9 and z['gap']<2e-6 and z['dm']<1e-5

def write(tag,tab):
    with (root/(tag+'.csv')).open('w',newline='') as fp:
        f=csv.DictWriter(fp,fieldnames=list(tab[0]))
        f.writeheader()
        f.writerows(tab)
def fit(a,b):
    a,b=np.asarray(a),np.asarray(b)
    t=np.log(a);t-=t.mean()
    slope=(t@b)/(t@t)
    res=b-b.mean()-t*slope
    return slope, np.sqrt(res@res/len(b)), np.max(abs(res))

def analyze():
    allx=list(rows(('fock1','fock2a','fock2b','fock3')))
    alt=list(rows(('fockg','fqr','fshell')))
    assert all(eligible(z) for z in allx+alt)
    w=sorted([z for z in allx if z['k']>=10],key=lambda z:z['k'])
    assert [z['k'] for z in w]==list(range(10,113,2))
    for z in allx+alt:
        assert abs(z['gain']-z['dx']+z['kinetic']+z['direct'])<1.e-10
        assert abs((z['X']-z['Dirac'])*np.pi**2/z['Z']-z['D'])<1.e-9
        assert abs(z['check'])<5.e-6 and z['gain']>=0.
        assert abs(z['gain']-((z['rHFtot']-z['Etot'])/z['Z']))<5.e-6
    print('max residuals', [(t,max(abs(z[t]) for z in w)) for t in ('dV','dK','dm','gap','opHa','check')])
    print('sample',len(w), 'partial occupation',sum(z['partial']>0 for z in w))
    print('first and last gains',w[0]['gain'],w[-1]['gain'])
    print('mean gain and min/max', [f([z['gain'] for z in w]) for f in (np.mean,min,max)])
    print('max and mean of |D-rHFD|', [f([abs(z['D']-z['rHFD']) for z in w]) for f in (max,np.mean)])
    for k in (4,8,12,16,24,32,40):
        test=np.asarray([[z['D'],z['rHFD'],z['gain']] for z in w+alt if z['k']==k])
        print(k,len(test),np.ptp(test,axis=0))
    tab=[]
    for k in (10,16,20,28,32,40,50,60,70,80):
        sel=[z for z in w if z['k']>=k]
        x=[z['k'] for z in sel]
        vals=dict(low=k,high=int(max(x)),count=len(x))
        for t in ('rHFD','D','gain','dx','direct','kinetic'):
            a=[z[t] for z in sel]
            beta,rms,peak=fit(x,a)
            vals.update({t+'_slope':beta,t+'_rms':rms,t+'_peak':peak,t+'_mean':np.mean(a)})
        tab.append(vals)
        print(k,*(round(vals[t],6) for t in ('rHFD_slope','D_slope','D_rms','gain_mean','gain_slope','dx_mean','kinetic_mean','direct_mean')))
    write('fock_windows',tab)
    return w,tab
if __name__=='__main__':analyze()
