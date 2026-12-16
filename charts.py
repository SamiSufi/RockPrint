import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from engine import sensitivity
INK='#23352e'; PAPER='#fffefa'; GRID='#e5e6dc'; GREEN='#197b68'; AMBER='#bc7939'; BLUE='#327aab'; RED='#a74b3e'

def finish(fig,height=450):
    fig.update_layout(template='plotly_white',paper_bgcolor=PAPER,plot_bgcolor=PAPER,height=height,margin=dict(l=48,r=24,t=60,b=40),font=dict(family='Arial',color=INK,size=12),hoverlabel=dict(bgcolor=PAPER),legend=dict(orientation='h',y=-.15))
    fig.update_xaxes(gridcolor=GRID,zeroline=False); fig.update_yaxes(gridcolor=GRID,zeroline=False)
    return fig

def tracks(t,top,base,p):
    f=make_subplots(rows=1,cols=6,shared_yaxes=True,horizontal_spacing=.028,column_widths=[.17,.19,.18,.18,.18,.10],subplot_titles=['01 / GR · API','02 / RT · Ωm','03 / Porosity','04 / Vsh','05 / Sw','06 / Pay'])
    z=t.DEPTH.to_numpy()
    gaps=np.flatnonzero(np.diff(z)>1.5*np.median(np.diff(z)))+1
    def line(x,c,name,col,fill=None):
        f.add_trace(go.Scatter(x=np.insert(np.asarray(x,dtype=float),gaps,np.nan),y=np.insert(z,gaps,np.nan),mode='lines',name=name,line=dict(color=c,width=1.7),fill=fill,connectgaps=False,showlegend=False,hovertemplate='%{x:.3g}<br>MD %{y:.2f} m<extra>'+name+'</extra>'),row=1,col=col)
    line(t.GR,AMBER,'Gamma ray',1); line(t.RT.where(t.RT>0),RED,'Deep resistivity',2)
    line(t.PHID,GREEN,'Density porosity',3)
    if 'NPHI' in t: line(t.NPHI,BLUE,'Neutron porosity',3)
    line(t.PHIE,INK,'Effective porosity',3); line(t.VSH,AMBER,'Shale volume',4,'tozerox'); line(t.SW,BLUE,'Water saturation',5,'tozerox')
    for col,x in [(3,p.phi_min),(4,p.vsh_max),(5,p.sw_max)]: f.add_vline(x=x,line_dash='dot',line_color=RED,line_width=1,row=1,col=col)
    # Separate sample rectangles preserve actual gaps and invalid coverage.
    for mask,color,label in [(t.VALID & ~t.PAY,'#e6e5d9','Non-pay'),(t.PAY,GREEN,'Pay'),(~t.VALID,'#bfc4c2','Invalid')]:
        q=t.loc[mask & (t.RIGHT>top)&(t.LEFT<base)]; lo=q.LEFT.clip(lower=top); hi=q.RIGHT.clip(upper=base)
        f.add_trace(go.Bar(x=np.ones(len(q)),y=(lo+hi)/2,width=hi-lo,orientation='h',marker=dict(color=color,line_width=0),name=label,showlegend=False,hovertemplate=label+'<br>MD %{y:.2f} m<extra></extra>'),row=1,col=6)
    f.update_xaxes(type='log',row=1,col=2); f.update_xaxes(range=[0,.5],row=1,col=3)
    for col in (4,5,6): f.update_xaxes(range=[0,1],row=1,col=col)
    f.update_xaxes(showticklabels=False,row=1,col=6); f.update_yaxes(range=[base,top],row=1,col=1,title_text='Measured depth (m)')
    f.update_layout(barmode='overlay'); return finish(f,780)

def pickett(t,p):
    q=t[t.VALID & (t.PHIE>0) & (t.RT>0)]; f=go.Figure()
    f.add_trace(go.Scattergl(x=q.PHIE,y=q.RT,mode='markers',name='Samples',marker=dict(size=6,color=q.VSH,colorscale=[[0,GREEN],[1,AMBER]],cmin=0,cmax=1,colorbar=dict(title='Vsh')),customdata=q.DEPTH,hovertemplate='φe %{x:.3f}<br>Rt %{y:.2f}<br>MD %{customdata:.2f} m<extra></extra>'))
    x=np.geomspace(.02,.5,100)
    for sw,c in [(1,INK),(.6,BLUE),(.3,AMBER),(.1,RED)]: f.add_trace(go.Scatter(x=x,y=p.a*p.rw/(x**p.m*sw**p.n),name=f'Sw {sw:.0%}',line=dict(color=c,dash='dash'),mode='lines'))
    f.update_xaxes(type='log',title='Effective porosity (fraction)'); f.update_yaxes(type='log',title='Deep resistivity (Ωm)'); return finish(f,490)

def sensitivity_plot(t,top,base,p):
    ph=np.linspace(.04,.30,27); sw=np.linspace(.2,.9,29); h=sensitivity(t,top,base,p.vsh_max,ph,sw)
    f=go.Figure(go.Heatmap(x=ph*100,y=sw*100,z=h,colorscale=[[0,'#f1e6d1'],[.5,'#86b1a0'],[1,GREEN]],colorbar=dict(title='Pay m MD'),hovertemplate='φe min %{x:.0f}%<br>Sw max %{y:.0f}%<br>Net pay %{z:.2f} m<extra></extra>'))
    f.add_trace(go.Scatter(x=[p.phi_min*100],y=[p.sw_max*100],mode='markers',marker=dict(color=RED,size=12,symbol='x'),name='Current cutoffs'))
    f.update_xaxes(title='Minimum effective porosity (%)'); f.update_yaxes(title='Maximum water saturation (%)'); return finish(f,460)
