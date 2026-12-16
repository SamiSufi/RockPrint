import numpy as np
import pandas as pd
from engine import *
from charts import tracks,pickett,sensitivity_plot

def sample(z=(0,1,2)):
    return pd.DataFrame({'DEPTH':z,'GR':25.,'RHOB':2.32,'RT':8.})

def test_archie():
    t=interpret(sample()); assert np.allclose(t.PHIE,.2); assert np.allclose(t.SW,.5); assert t.PAY.all()

def test_thickness():
    t=interpret(sample()); s=summarize(t,.2,1.7); assert np.isclose(s['net_pay'],1.5); assert np.isclose(s['ntg'],1); assert np.isclose(intervals(t,.2,1.7).iloc[0,2],1.5)

def test_gaps():
    t=interpret(sample((0,1,2,10,11,12))); s=summarize(t,0,12); assert np.isclose(s['unknown'],7); assert len(intervals(t,0,12))==2

def test_invalid():
    d=sample(); d.loc[1,'RT']=0; t=interpret(d); assert not t.PAY.iloc[1]; assert np.isclose(summarize(t,0,2)['unknown'],1)

def test_units_duplicates():
    d=sample((0,1,1,2)); d.RHOB*=1000; d['NPHI']=20; m={x:x for x in d}; t,n=prepare(d,m,'ft','percent','kg/m3'); assert n==1; assert np.isclose(t.DEPTH.max(),.6096); assert np.allclose(t.NPHI,.2); assert np.allclose(t.RHOB,2.32)

def test_sensitivity():
    t=interpret(demo()); h=sensitivity(t,2400,2520,.35,[.1,.2],[.3,.6]); assert np.all(h[:,0]>=h[:,1]); assert np.all(h[1]>=h[0]); assert np.isclose(h[1,0],summarize(t,2400,2520)['net_pay'])

def test_charts():
    t=interpret(demo()); p=Settings(); assert len(tracks(t,2400,2520,p).data)>=9; assert len(pickett(t,p).data)==5; assert len(sensitivity_plot(t,2400,2520,p).data)==2

def test_no_pay():
    t=interpret(sample(),Settings(phi_min=.4)); s=summarize(t,0,2); assert s['net_pay']==0; assert np.isnan(s['phi'])
