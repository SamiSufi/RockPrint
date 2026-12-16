import io
from dataclasses import asdict
import json
import numpy as np
import pandas as pd
import streamlit as st
from engine import Settings, prepare, interpret, summarize, intervals, demo
from charts import tracks, pickett, sensitivity_plot

st.set_page_config(page_title='RockPrint | Petrophysics Studio',page_icon='◈',layout='wide')
st.markdown('''<style>
.block-container{max-width:1500px;padding-top:2rem;padding-bottom:3rem} [data-testid="stSidebar"]{border-right:1px solid #dddcd0} [data-testid="stMetric"]{background:#fffefa;border:1px solid #dedfd4;border-radius:9px;padding:14px 17px} [data-testid="stMetricValue"]{font-size:2rem;color:#245b4e} .brand{font-size:13px;font-weight:700;letter-spacing:.19em;color:#197b68} .hero{font-size:clamp(35px,5vw,64px);font-weight:750;letter-spacing:-.065em;line-height:1.08;margin:8px 0;color:#23352e} .sub{font-size:16px;color:#59655d;margin-bottom:20px} div[data-testid="stTabs"] button{font-weight:650} </style>''',unsafe_allow_html=True)
st.markdown('<div class="brand">◈ ROCKPRINT / PETROPHYSICS STUDIO &nbsp;·&nbsp; V1.0</div><div class="hero">Read the rock.</div><div class="sub">From raw well logs to an auditable reservoir interpretation.</div>',unsafe_allow_html=True)

ALIASES={'DEPTH':['DEPTH','DEPT','MD','DEPTH_M','DEPTH_FT','DEPTH (M)','DEPTH (FT)'],'GR':['GR','GAMMA','GAMMA_RAY','CGR','SGR'],'RHOB':['RHOB','DEN','RHOZ','DENS','BD'],'RT':['RT','ILD','LLD','RDEP','RESD','AT90','HDRS'],'NPHI':['NPHI','TNPH','NEU','PHIN','CNPOR']}

def guess(cols,key):
    for a in ALIASES[key]:
        for c in cols:
            if c.strip().upper()==a: return c
    return None

def load_data(content,name):
    if name.lower().endswith('.las'):
        import lasio
        las=lasio.read(io.StringIO(content.decode('utf-8-sig',errors='replace')))
        raw=las.df().reset_index(); units={str(c.mnemonic):str(c.unit).strip() for c in las.curves}
        return raw,units
    raw=pd.read_csv(io.BytesIO(content),sep=None,engine='python'); return raw,{}

with st.sidebar:
    st.markdown('### 01 / Data source')
    file=st.file_uploader('Upload LAS or CSV',type=['las','csv'],help='LAS 1.2/2.0 or tabular CSV. No external AI or data API is used. Avoid uploading confidential data to a public deployment.')
    st.download_button('Get sample CSV',demo().to_csv(index=False).encode(),'rockprint_demo.csv','text/csv',use_container_width=True)
    if file:
        try: raw,units=load_data(file.getvalue(),file.name)
        except Exception as e: st.error(f'Could not read file: {e}'); st.stop()
    else: raw,units=demo(),{'DEPTH':'m','GR':'API','RHOB':'g/cm3','RT':'ohm.m','NPHI':'fraction'}
    raw.columns=raw.columns.map(str)
    if len(raw)>150000: st.error('Please limit uploads to 150,000 samples or split your well into zones.'); st.stop()
    with st.expander('Curve mapping & units',expanded=bool(file)):
        mapping={}; cols=list(raw.columns)
        for k in ALIASES:
            found=guess(cols,k); opts=[None]+cols
            choice=st.selectbox(k,opts,index=opts.index(found),format_func=lambda x: '— not mapped —' if x is None else f'{x} [{units[x]}]' if units.get(x) else x)
            if choice is not None: mapping[k]=choice
        if not all(k in mapping for k in ('DEPTH','GR','RHOB','RT')):
            st.error('Map DEPTH, GR, RHOB and RT to proceed.'); st.stop()
        du=units.get(mapping['DEPTH'],'').upper()
        depth_unit=st.selectbox('Depth unit',['m','ft'],index=int(du in ['FT','F','FEET']))
        pu=units.get(mapping.get('NPHI',''),'').upper()
        porosity_unit=st.selectbox('Neutron porosity unit',['fraction','percent'],index=int(pu in ['%','PCT','PU','PERCENT']))
        ru=units.get(mapping['RHOB'],'').upper().replace(' ','')
        density_unit=st.selectbox('Density unit',['g/cm3','kg/m3'],index=int(ru in ['KG/M3','KG/M^3','K/M3']))
        null=st.number_input('Additional missing-value code',value=-999.25)
        st.caption('GR must be in API; RT must be in Ω·m. Verify units and curve choices before interpretation.')
    try: d,dupes=prepare(raw,mapping,depth_unit,porosity_unit,density_unit,null)
    except Exception as e: st.error(str(e)); st.stop()
    st.markdown('### 02 / Interpretation')
    with st.expander('Rock & fluid properties',expanded=True):
        gc=st.number_input('Clean GR (API)',value=25.,min_value=0.)
        gs=st.number_input('Shale GR (API)',value=125.,min_value=0.)
        lith=st.selectbox('Matrix',['Sandstone','Limestone','Dolomite','Custom'])
        rho=st.number_input('Matrix density (g/cm³)',min_value=1.,max_value=3.5,value={'Sandstone':2.65,'Limestone':2.71,'Dolomite':2.87,'Custom':2.65}[lith],key='rho_'+lith)
        rf=st.number_input('Fluid density (g/cm³)',min_value=.1,max_value=2.,value=1.,step=.05)
        ps=st.number_input('Shale porosity correction (fraction)',min_value=0.,max_value=.65,value=.10,step=.01)
        source=st.selectbox('Total porosity method',['density']+(['neutron-density mean'] if 'NPHI' in d else []))
        if source!='density': st.caption('Use only compatible, matrix-corrected neutron and density logs; arithmetic mean is an approximation.')
    with st.expander('Archie saturation parameters',expanded=False):
        rw=st.number_input('Rw at formation temperature (Ω·m)',min_value=.0001,value=.08,format='%.4f',step=.01)
        a=st.number_input('a · tortuosity',min_value=.01,value=1.)
        m=st.number_input('m · cementation',min_value=.1,value=2.)
        n=st.number_input('n · saturation exponent',min_value=.1,value=2.)
    st.markdown('### 03 / Pay criteria')
    vcut=st.slider('Maximum Vsh (%)',0,100,35)/100
    pcut=st.slider('Minimum effective porosity (%)',0,40,10)/100
    scut=st.slider('Maximum Sw (%)',0,100,60)/100
    st.markdown('### 04 / Analysis interval')
    zmin,zmax=float(d.DEPTH.min()),float(d.DEPTH.max())
    c1,c2=st.columns(2)
    with c1: top=st.number_input('Top · m MD',min_value=zmin,max_value=zmax,value=zmin,format='%.3f',key=f'top_{zmin}_{zmax}')
    with c2: base=st.number_input('Base · m MD',min_value=zmin,max_value=zmax,value=zmax,format='%.3f',key=f'base_{zmin}_{zmax}')
    p=Settings(gc,gs,rho,rf,ps,rw,a,m,n,vcut,pcut,scut,source)
try:
    t=interpret(d,p); s=summarize(t,top,base)
except Exception as e: st.error(str(e)); st.stop()
q=t[(t.DEPTH>=top)&(t.DEPTH<=base)]
source_name=file.name if file else 'RP-01 / synthetic sandstone demo'
st.caption(f'{source_name}  ·  {len(t):,} unique depth samples  ·  {top:,.2f}–{base:,.2f} m MD')
if not file: st.info('Synthetic demo well · Upload your own LAS or CSV to start a new interpretation.',icon='ℹ️')
if s['unknown']>1e-6: st.warning(f'{s["unknown"]:.2f} m of selected measured-depth interval is unclassified due to invalid samples or gaps. Unknown thickness is excluded from pay and retained in gross.')
if dupes: st.warning(f'{dupes} duplicate depth rows merged by arithmetic mean. Review repeated measurements before use.')
fmt=lambda v: f'{v:.1%}' if np.isfinite(v) else '—'
for col,(label,value) in zip(st.columns(5),[('Net pay · m MD',f'{s["net_pay"]:.2f}'),('Pay / gross',fmt(s['ntg'])),('Pay avg. φe',fmt(s['phi'])),('Pay avg. Sw',fmt(s['sw'])),('Gross · m MD',f'{s["gross"]:.2f}')]): col.metric(label,value)

logtab,cross,sens,report,method=st.tabs(['01  Log interpretation','02  Pickett crossplot','03  Cutoff sensitivity','04  Results & export','05  Methods & QC'])
with logtab:
    st.subheader('Formation fingerprint')
    st.caption('Measured depth increases downward. Dotted red lines indicate current cutoffs. Porosity: green density, blue neutron (if present), dark effective. Pay track: green pay, pale non-pay, gray invalid, blank gaps.')
    st.plotly_chart(tracks(t,top,base,p),use_container_width=True,config={'displaylogo':False,'toImageButtonOptions':{'format':'png','filename':'rockprint_tracks','scale':2}})
with cross:
    st.subheader('Resistivity × porosity'); st.caption('Archie reference lines are calculated using the selected Rw, a, m and n. Colors indicate Vsh; reference lines are not an automatic Rw fit.')
    st.plotly_chart(pickett(q,p),use_container_width=True,config={'displaylogo':False})
with sens:
    st.subheader('How robust is your net pay?'); st.caption('Net pay across alternative porosity and water saturation cutoffs, at the current shale cutoff. Cross marks current settings; may be outside plotted grid for extreme settings.')
    st.plotly_chart(sensitivity_plot(t,top,base,p),use_container_width=True,config={'displaylogo':False})
with report:
    st.subheader('Interval results'); st.dataframe(intervals(t,top,base),hide_index=True,use_container_width=True)
    st.write(f'Net reservoir: **{s["net_res"]:.2f} m MD** · Valid coverage: **{s["valid"]:.2f} m MD** · Hydrocarbon pore-thickness proxy in pay: **{s["hcpv"]:.3f} m MD**')
    # Include boundary sample supports even when centers fall outside interval.
    mask=(t.RIGHT>top)&(t.LEFT<base); export=t.loc[mask].drop(columns=['LEFT','RIGHT']).copy(); export['SAMPLE_THICKNESS_M_IN_ZONE']=np.maximum(0,np.minimum(t.loc[mask,'RIGHT'],base)-np.maximum(t.loc[mask,'LEFT'],top))
    c1,c2,c3=st.columns(3)
    with c1: st.download_button('Download interpreted CSV',export.to_csv(index=False).encode(),'rockprint_interpretation.csv','text/csv',use_container_width=True)
    with c2: st.download_button('Download pay intervals',intervals(t,top,base).to_csv(index=False).encode(),'rockprint_pay.csv','text/csv',use_container_width=True)
    with c3: st.download_button('Download settings & summary',json.dumps({'source':source_name,'settings':asdict(p),'top_m_md':top,'base_m_md':base,'summary':{k:float(v) if np.isfinite(v) else None for k,v in s.items()}},indent=2),'rockprint_summary.json','application/json',use_container_width=True)
    st.dataframe(export.head(500),hide_index=True,use_container_width=True)
with method:
    st.subheader('Transparent calculations')
    st.latex(r'V_{sh}=\mathrm{clip}\left(\frac{GR-GR_{clean}}{GR_{shale}-GR_{clean}},0,1\right)')
    st.latex(r'\phi_D=\frac{\rho_{ma}-\rho_b}{\rho_{ma}-\rho_f},\qquad \phi_e=\max(0,\phi_t-V_{sh}\phi_{sh})')
    st.latex(r'S_w=\mathrm{clip}\left[\left(\frac{aR_w}{\phi_e^mR_t}\right)^{1/n},0,1\right]')
    st.write('Net reservoir requires valid data and passing Vsh and porosity cutoffs. Net pay additionally requires passing the Sw cutoff. Thickness weights are clipped midpoint sample supports; gaps greater than 1.5× median spacing are not bridged. Reported averages are thickness-weighted across pay.')
    st.warning('Screening only, not a reserves or completion decision tool. Archie assumes clean formations; conductive clay, gas effects, invasion and environmental corrections can invalidate estimates. No shale conductivity, permeability, TVD correction or true stratigraphic thickness is modeled. Calibrate with core, local petrophysical interpretation and fluid data. All thicknesses are measured-depth intervals, not necessarily vertical thickness.')
    st.dataframe(q.QC.value_counts().rename_axis('QC category').reset_index(name='Samples'),hide_index=True,use_container_width=True)
    st.markdown('Reference: [AAPG Standard Interpretation](https://wiki.aapg.org/Standard_interpretation). See project README for assumptions and validation.')
st.caption('ROCKPRINT  /  transparent equations · explicit assumptions · engineering screening, not a certified interpretation')
