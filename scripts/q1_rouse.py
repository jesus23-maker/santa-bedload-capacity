"""Transport mode by grain size (Rouse number) per reach with satellite widths and GLO-30 slopes,
mean daily discharge of July (low flow) and March (high flow), 1998-2025."""
import os
QFILE = os.environ.get('QFILE', 'data/Q_daily_obsbased.csv')  # observed (Condorcerro-based); 'data/Q_bias_corrected_daily.csv' = reanalysis
import numpy as np, json, csv
from scipy.optimize import brentq
g=9.81; Rr=1.65; nu=1e-6; kap=0.41
R=json.load(open('results/res_q1_capacity.json'))
rows=list(csv.DictReader(open(QFILE)))
Q=np.array([float(r['Q_La Balsa']) for r in rows]); mon=np.array([int(r['date'][5:7]) for r in rows])
def ws(D, C1=18, C2=1.0): return Rr*g*D**2/(C1*nu+np.sqrt(0.75*C2*Rr*g*D**3))  # Ferguson & Church (2004)
def hyd(Qr,S,B,d84=0.061):
    def U(h):
        Rh=B*h/(B+2*h); r=Rh/d84; return np.sqrt(g*Rh*S)*6.5*2.5*r/np.sqrt(6.5**2+2.5**2*r**(5/3))
    h=brentq(lambda h:B*h*U(h)-Qr,1e-5,50); Rh=B*h/(B+2*h); return h,np.sqrt(g*Rh*S)
Ds=np.logspace(-5,-1.5,400); out=[]
for r in R['reaches']:
    for lab,m in (('July',7),('March',3)):
        Qr=Q[mon==m].mean()*r['fQ']; h,us=hyd(Qr,r['S30'],max(r['B_act_med'],20)); P=ws(Ds)/(kap*us)
        out.append(dict(reach=r['code'],cond=lab,Q=float(Qr),h=float(h),ustar=float(us),D_full_susp_mm=float(1000*Ds[P<0.8].max()),D_bedload_mm=float(1000*Ds[P>2.5].min()),P_silt=float(ws(6.3e-5)/(kap*us))))
for o in out: print({k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items()})
json.dump(out,open('results/res_q1_rouse.json','w'),indent=1)
