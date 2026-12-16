"""Transparent first-pass petrophysics. All internal units: m, API, g/cm3, ohm m, fractions."""
from dataclasses import dataclass
import numpy as np
import pandas as pd

@dataclass(frozen=True)
class Settings:
    gr_clean: float = 25
    gr_shale: float = 125
    rho_ma: float = 2.65
    rho_fl: float = 1.0
    phi_sh: float = .10
    rw: float = .08
    a: float = 1.
    m: float = 2.
    n: float = 2.
    vsh_max: float = .35
    phi_min: float = .10
    sw_max: float = .60
    porosity_source: str = 'density'


def prepare(raw, mapping, depth_unit='m', porosity_unit='fraction', density_unit='g/cm3', null=-999.25):
    if len(set(mapping.values())) != len(mapping):
        raise ValueError('Each mapped curve must be a different input column.')
    d = pd.DataFrame({k: pd.to_numeric(raw[v], errors='coerce') for k,v in mapping.items()})
    d = d.replace([null,-999,-999.25,-9999,np.inf,-np.inf], np.nan)
    d = d.dropna(subset=['DEPTH']).sort_values('DEPTH')
    duplicates = int(d.DEPTH.duplicated().sum())
    d = d.groupby('DEPTH',as_index=False).mean(numeric_only=True)
    if depth_unit=='ft': d['DEPTH'] *= .3048
    if 'NPHI' in d and porosity_unit=='percent': d['NPHI'] /= 100
    if 'RHOB' in d and density_unit=='kg/m3': d['RHOB'] /= 1000
    if len(d)<2: raise ValueError('At least two distinct valid depth samples are required.')
    return d, duplicates


def sample_bounds(depth):
    z=np.asarray(depth,float); delta=np.diff(z)
    if len(z)<2 or not np.all(delta>0): raise ValueError('Depth must be strictly increasing.')
    step=float(np.median(delta)); half=step*.5
    # No extrapolation beyond logged endpoints; do not bridge gaps > 1.5 nominal spacing.
    mid=(z[:-1]+z[1:])*.5
    left=np.r_[z[0],np.where(delta>1.5*step,z[1:]-half,mid)]
    right=np.r_[np.where(delta>1.5*step,z[:-1]+half,mid),z[-1]]
    return left,right,step


def interpret(d, p=Settings()):
    if not (p.gr_shale>p.gr_clean and p.rho_ma>p.rho_fl and min(p.rw,p.a,p.m,p.n)>0):
        raise ValueError('Check GR endpoints, density endpoints and positive Archie parameters.')
    t=d.copy(); gr=t.GR.where(t.GR>=0); rt=t.RT.where(t.RT>0)
    t['VSH_RAW']=(gr-p.gr_clean)/(p.gr_shale-p.gr_clean)
    t['VSH']=t.VSH_RAW.clip(0,1)
    t['PHID_RAW']=(p.rho_ma-t.RHOB.where(t.RHOB.between(1,3.5)))/(p.rho_ma-p.rho_fl)
    t['PHID']=t.PHID_RAW.where(t.PHID_RAW.between(0,.65))
    if p.porosity_source=='neutron-density mean':
        if 'NPHI' not in t: raise ValueError('Neutron-density mean requires NPHI.')
        t['PHIT']=(t.PHID+t.NPHI.where(t.NPHI.between(0,.65)))/2
    else: t['PHIT']=t.PHID
    t['PHIE']=(t.PHIT-p.phi_sh*t.VSH).clip(0,.65)
    with np.errstate(divide='ignore',invalid='ignore',over='ignore'):
        t['SW_RAW']=(p.a*p.rw/(t.PHIE.where(t.PHIE>0)**p.m*rt))**(1/p.n)
    t['SW']=t.SW_RAW.clip(0,1)
    t['VALID']=t[['VSH','PHIE','SW']].notna().all(axis=1) & np.isfinite(t.SW_RAW)
    t['RESERVOIR']=t.VALID & (t.VSH<=p.vsh_max)&(t.PHIE>=p.phi_min)
    t['PAY']=t.RESERVOIR & (t.SW<=p.sw_max)
    t['HCPHI']=t.PHIE*(1-t.SW)
    t['QC']=np.select([~t.VALID,(t.VSH_RAW<0)|(t.VSH_RAW>1)|(t.SW_RAW>1),t.VSH>.35],['Missing / invalid','Clipped endpoint / Sw','Shaly: Archie uncertain'],default='OK')
    t['LEFT'],t['RIGHT'],_=sample_bounds(t.DEPTH)
    return t


def weights(t,top,base):
    if not top<base: raise ValueError('Top must be shallower than base.')
    return np.maximum(0,np.minimum(t.RIGHT,base)-np.maximum(t.LEFT,top))


def summarize(t,top,base):
    w=weights(t,top,base); gross=base-top; valid=t.VALID.to_numpy(); pay=t.PAY.to_numpy(); res=t.RESERVOIR.to_numpy()
    net=float(w[pay].sum()); observed=float(w[valid].sum())
    def avg(x): return float(np.sum(w[pay]*t.loc[pay,x])/net) if net>0 else np.nan
    return dict(gross=gross,valid=observed,unknown=max(0,gross-observed),net_res=float(w[res].sum()),net_pay=net,ntg=net/gross,phi=avg('PHIE'),sw=avg('SW'),vsh=avg('VSH'),hcpv=float(np.sum(w[pay]*t.loc[pay,'HCPHI'])))


def intervals(t,top,base):
    rows=[]
    for r in t.loc[t.PAY].itertuples():
        a,b=max(r.LEFT,top),min(r.RIGHT,base)
        if b<=a: continue
        if rows and abs(rows[-1][1]-a)<1e-8: rows[-1][1]=b
        else: rows.append([a,b])
    return pd.DataFrame([(a,b,b-a) for a,b in rows],columns=['Top (m MD)','Base (m MD)','Thickness (m MD)'])


def sensitivity(t,top,base,vsh_max,phis,sws):
    w=weights(t,top,base); mask=t.VALID & (t.VSH<=vsh_max)
    return np.array([[float(w[mask & (t.PHIE>=ph) & (t.SW<=sw)].sum()) for ph in phis] for sw in sws])


def demo():
    rng=np.random.default_rng(47); z=np.arange(2400,2520.01,.25)
    v=np.full(len(z),.78); phi=np.full(len(z),.12); sw=np.full(len(z),.9)
    for a,b,s,p,w in [(2410,2430,.12,.23,.25),(2438,2455,.25,.19,.42),(2464,2480,.10,.25,.18),(2480,2492,.12,.23,.96),(2500,2512,.32,.15,.48)]:
        q=(z>=a)&(z<b); v[q]=s; phi[q]=p; sw[q]=w
    v=np.clip(v+.055*rng.normal(size=len(z)),.02,.97); phi=np.clip(phi+.012*rng.normal(size=len(z)),.04,.32)
    phie=np.maximum(.02,phi-.10*v); rt=.08/(phie**2*sw**2)*np.exp(.09*rng.normal(size=len(z)))
    return pd.DataFrame({'DEPTH':z,'GR':25+100*v,'RHOB':2.65-1.65*phi,'RT':rt,'NPHI':np.clip(phi+.06*v+.008*rng.normal(size=len(z)),0,.65)})
