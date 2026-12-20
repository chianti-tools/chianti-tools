"""Private reference evaluation only; never constructs production RateLink objects."""
import csv
import numpy as np
from scipy.integrate import quad
from .hot_ionization_reference import weight, mj_window_probability
from .relativistic_continuum import REST_EV

BOHR_CM=5.29177210903e-9
MAX_EV=1e6
def read_carbon(path):
    with open(path,newline='') as f:
        rows=list(csv.DictReader(f))
    result={}
    for row in rows:
        q=int(row['q']);shell=row['shell'];B=float(row['threshold_eV'])
        a=np.array([float(row[f'a{i}']) for i in range(1,6)])
        b=np.array([float(row[f'b{i}']) for i in range(1,6)])
        key=(q,shell)
        if key in result or not 0<=q<=5 or shell not in ('1s','2s','2p1/2') or B<=0 or not np.isfinite(np.r_[B,a,b]).all():
            raise ValueError('invalid shell')
        result[key]=(B,a,b)
    return result

def carbon_sigma(E,row,branch=None):
    B,a,b=row; E=float(E)
    if not np.isfinite(E) or E<0 or E>MAX_EV:raise ValueError('energy outside capture')
    if E<=B:return 0.
    u=E/B
    if branch is None:branch='low' if u<=16 else 'high'
    if branch=='low':
        fac=a[0]+a[1]*u+a[2]/(1+u)+a[3]/(1+u)**3+a[4]/(1+u)**5
        s=(u-1)/u**2*fac**2
    elif branch=='high':
        eta=E/REST_EV;p=np.sqrt(eta*(eta+2));beta2=(p/(1+eta))**2
        chi=2*np.log(p)-beta2
        s=u/(u+1.513)/beta2*(b[0]*chi+b[1]*chi/p+b[2]+b[3]/np.sqrt(1+eta)+b[4]/p)
    else:raise ValueError('branch')
    s=float(4*np.pi*BOHR_CM**2*s)
    if not np.isfinite(s) or s<0:raise ValueError('invalid cross section')
    return s

def partial_rate(T,row):
    if not np.isfinite(T) or not 1e9<=T<=3e10:raise ValueError('temperature outside diagnostic window')
    B=row[0]
    def integrand(x):
        E=np.exp(x)
        return carbon_sigma(min(E,MAX_EV),row)*weight(E,T)*E
    v=sum(quad(integrand,np.log(a),np.log(b),epsabs=1e-30,epsrel=1e-9)[0] for a,b in [(B,16*B),(16*B,MAX_EV)])
    return v,mj_window_probability(T,B,MAX_EV)

def read_iron(path):
    with open(path,newline='') as f: rows=list(csv.DictReader(f))
    result={}
    for row in rows:
        t=float(row['log10T'])
        if t in result:raise ValueError('duplicate temperature')
        v=np.array([float(row[f'Fe_{ion}_product']) for ion in ('XXIV','XXV','XXVI')])
        if not np.isfinite(np.r_[t,v]).all() or np.any(v<=0):raise ValueError('invalid rate')
        result[t]=v
    return result

def iron_node(table,logT,parent_charge):
    if parent_charge not in (24,25,26) or logT not in table:raise ValueError('unavailable exact node')
    return float(table[logT][parent_charge-24])
