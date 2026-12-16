"""Interactive, data-driven views. No interpolation into an unknown 3D reservoir."""
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from charts import finish, GREEN, AMBER, BLUE, RED, INK

PROPERTIES = {'PHIE':'Effective porosity', 'VSH':'Shale volume', 'SW':'Water saturation', 'HCPHI':'Hydrocarbon pore fraction'}
SCALE = [[0,'#e7d8b9'],[.35,'#b6c5af'],[.7,'#428b82'],[1,'#143f48']]
PAY='#197b68'; NONPAY='#c9c4b4'; INVALID='#8c9294'; CURSOR='#c65d32'

def section(t, top, base):
    q=t.loc[(t.RIGHT>top)&(t.LEFT<base)].copy()
    q['LO']=q.LEFT.clip(lower=top)
    q['HI']=q.RIGHT.clip(upper=base)
    q=q[q.HI>q.LO]
    if q.empty: raise ValueError('No logged sample coverage in this interval.')
    if len(q)>800: raise ValueError('Select a shorter interval (800 samples or fewer) for animation. Static interpretation uses all samples.')
    return q

def controls(fig, frames, labels, duration=180):
    fig.frames=frames
    fig.update_layout(
        margin=dict(l=46,r=30,t=118,b=82),
        updatemenus=[dict(type='buttons',direction='left',x=0,y=1.12,xanchor='left',yanchor='bottom',showactive=False,
            buttons=[dict(label='Play ▶',method='animate',args=[None,dict(mode='immediate',fromcurrent=False,frame=dict(duration=duration,redraw=True),transition=dict(duration=0))]),
                     dict(label='Pause',method='animate',args=[[None],dict(mode='immediate',frame=dict(duration=0,redraw=False),transition=dict(duration=0))])])],
        sliders=[dict(active=0,x=0,y=-.10,len=1,currentvalue=dict(prefix=''),pad=dict(t=10),
            steps=[dict(label=lab,method='animate',args=[[fr.name],dict(mode='immediate',frame=dict(duration=0,redraw=True),transition=dict(duration=0))]) for fr,lab in zip(frames,labels)])])
    return fig

def pay_colors(q, pay=None):
    if pay is None: pay=q.PAY.to_numpy()
    return np.where(~q.VALID.to_numpy(),INVALID,np.where(pay,PAY,NONPAY)).tolist()

def broken_line(q, col):
    z=q.DEPTH.to_numpy(float); v=q[col].to_numpy(float)
    gaps=np.flatnonzero(q.LO.to_numpy()[1:]>q.HI.to_numpy()[:-1]+1e-8)+1
    return np.insert(v,gaps,np.nan),np.insert(z,gaps,np.nan)

def scanner(t,top,base,prop='PHIE'):
    q=section(t,top,base)
    f=make_subplots(rows=1,cols=3,shared_yaxes=True,column_widths=[.38,.38,.24],horizontal_spacing=.055,subplot_titles=['Gamma ray · API',PROPERTIES[prop],'Pay classification'])
    for col,key,color in [(1,'GR',AMBER),(2,prop,GREEN)]:
        x,z=broken_line(q,key)
        f.add_trace(go.Scatter(x=x,y=z,mode='lines',line=dict(color=color,width=1.6),connectgaps=False,showlegend=False),row=1,col=col)
    mids=(q.LO+q.HI)/2
    f.add_trace(go.Bar(x=np.ones(len(q)),y=mids,width=q.HI-q.LO,orientation='h',marker=dict(color=pay_colors(q),line_width=0),showlegend=False,hovertemplate='MD %{y:.2f} m<extra></extra>'),row=1,col=3)
    maxgr=max(150.,float(q.GR.max())) if np.isfinite(q.GR.max()) else 150.
    limits=[maxgr,1,1]
    def cursor(depth,lim):
        return go.Scatter(x=[0,lim],y=[depth,depth],mode='lines',line=dict(color=CURSOR,width=2.5,dash='dash'),hoverinfo='skip',showlegend=False)
    for col,lim in enumerate(limits,1): f.add_trace(cursor(top,lim),row=1,col=col)
    depths=np.linspace(top,base,25)
    frames=[go.Frame(name=str(i),data=[cursor(z,lim) for lim in limits],traces=[3,4,5]) for i,z in enumerate(depths)]
    for col,lim in enumerate(limits,1): f.update_xaxes(range=[0,lim],row=1,col=col)
    f.update_xaxes(showticklabels=False,row=1,col=3)
    f.update_yaxes(range=[base,top],row=1,col=1,title_text='Measured depth (m)')
    f.update_layout(barmode='overlay',uirevision='scanner')
    return controls(finish(f,740),frames,[f'{z:.1f} m MD' for z in depths])

def column(t,top,base,prop='PHIE'):
    q=section(t,top,base)
    # One cylindrical sleeve per valid sample support, separated by NaN rows.
    # Radial extent is arbitrary; there is no lateral geology information.
    theta=np.linspace(0,2*np.pi,25)
    zz=[]; cc=[]
    for r in q.itertuples():
        v=getattr(r,prop)
        if not r.VALID or not np.isfinite(v): continue
        zz.extend([r.LO,r.HI,np.nan]); cc.extend([v,v,np.nan])
    if not zz: raise ValueError('No valid interpreted samples for this property.')
    zz=np.asarray(zz); cc=np.asarray(cc)
    x=np.tile(np.cos(theta),(len(zz),1)); y=np.tile(np.sin(theta),(len(zz),1))
    z=np.repeat(zz[:,None],len(theta),axis=1); c=np.repeat(cc[:,None],len(theta),axis=1)
    vmax=.5 if prop in ('PHIE','HCPHI') else 1.
    def surface(depth):
        mask=zz<=depth
        # Clip the bottom of a partially revealed sample, preserving gaps.
        zd=z.copy()
        for i in range(0,len(zz),3):
            if zz[i]<depth<zz[i+1]: zd[i+1,:]=depth; mask[i+1]=True
        zd[~mask,:]=np.nan
        return go.Surface(x=x,y=y,z=zd,surfacecolor=c,cmin=0,cmax=vmax,colorscale=SCALE,connectgaps=False,showscale=True,colorbar=dict(title=PROPERTIES[prop],len=.65),lighting=dict(ambient=.78,diffuse=.65,specular=.18),hovertemplate='MD %{z:.2f} m<br>Value %{surfacecolor:.3f}<extra></extra>')
    depths=np.linspace(top,base,20)
    # Initial frame is the full column; Play restarts the reveal.
    f=go.Figure(surface(base))
    frames=[go.Frame(name=str(i),data=[surface(d)],traces=[0]) for i,d in enumerate(depths)]
    f.update_layout(scene=dict(xaxis=dict(visible=False,range=[-1.3,1.3]),yaxis=dict(visible=False,range=[-1.3,1.3]),zaxis=dict(title='Measured depth (m)',range=[base,top],backgroundcolor='#f1f3ee',gridcolor='#cdd5cb'),aspectmode='manual',aspectratio=dict(x=1,y=1,z=3.4),camera=dict(eye=dict(x=1.5,y=1.6,z=.5)),uirevision='rock-column'))
    out=controls(finish(f,740),frames,[f'{d:.1f} m MD' for d in depths],230)
    out.layout.sliders[0].active=len(depths)-1
    return out

def cutoff(t,top,base,p):
    q=section(t,top,base)
    # Compute exactly on all selected sample supports; no decimation.
    phis=np.unique(np.r_[np.linspace(0,.4,21),p.phi_min])
    w=(q.HI-q.LO).to_numpy(); valid=q.VALID.to_numpy()
    common=valid & (q.VSH.to_numpy()<=p.vsh_max)&(q.SW.to_numpy()<=p.sw_max)
    masks=[common & (q.PHIE.to_numpy()>=ph) for ph in phis]
    net=[float(w[m].sum()) for m in masks]
    active=int(np.argmin(np.abs(phis-p.phi_min)))
    f=make_subplots(rows=1,cols=2,column_widths=[.32,.68],horizontal_spacing=.12,subplot_titles=['Pay response','Net pay vs porosity cutoff'])
    def bars(m):
        return go.Bar(x=np.ones(len(q)),y=(q.LO+q.HI)/2,width=w,orientation='h',marker=dict(color=pay_colors(q,m),line_width=0),showlegend=False,hovertemplate='MD %{y:.2f} m<extra></extra>')
    def dot(i):
        return go.Scatter(x=[phis[i]*100],y=[net[i]],mode='markers+text',text=[f'{net[i]:.2f} m'],textposition='top center',marker=dict(color=CURSOR,size=12),showlegend=False)
    f.add_trace(bars(masks[active]),row=1,col=1)
    f.add_trace(go.Scatter(x=phis*100,y=net,mode='lines',line=dict(color=GREEN,width=3),showlegend=False),row=1,col=2)
    f.add_trace(dot(active),row=1,col=2)
    frames=[go.Frame(name=str(i),data=[bars(m),dot(i)],traces=[0,2]) for i,m in enumerate(masks)]
    f.update_xaxes(range=[0,1],showticklabels=False,row=1,col=1)
    f.update_yaxes(range=[base,top],title='Measured depth (m)',row=1,col=1)
    f.update_xaxes(range=[-1,41],title='Minimum effective porosity (%)',row=1,col=2)
    f.update_yaxes(range=[0,max(1,max(net)*1.15)],title='Net pay (m MD)',row=1,col=2)
    out=controls(finish(f,670),frames,[f'{ph:.0%}' for ph in phis],210)
    out.layout.sliders[0].active=active
    return out
