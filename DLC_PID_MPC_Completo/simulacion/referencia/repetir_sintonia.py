import numpy as np,itertools
from pathlib import Path
root=Path(__file__).resolve().parent
w=30+350/(.012*4178); y=w+31.5
def simulate(g,case,h=.05,aw=.1):
 kp,ki,kd=np.array(g).T*.001
 n=len(g); x=np.tile([y,w+14,w,.012],(n,1)).T
 I=.012; last=.012; yp=y; d=0; data=[]
 def f(x,t):
  a,b,c,m=x;qj=(a-b)/.05;qc=25*(m/.012)**.6*(b-c)
  return np.array([(Q-qj)/15,(qj-qc)/135,(qc-m*4178*(c-(30+3*((case==3)&(t-994*6.03e-5/m>=50)))))/103.8,(u-m)/1.5])
 for k in range(round((140 if case==3 else 80)/h)+1):
  t=round(k*h,9); r=y-5*(case==1 and t>=10); Q=350+80*(case==2 and t>=10)+150*(case==3 and 10<=t<90)
  if k%round(.5/h)==0:
   e=x[0]-r;d=.5*d+kd*(x[0]-yp);yp=x[0].copy()
   v=kp*e+I+d; u=np.clip(last+np.clip(v-last,-.0025,.0025),.004,.025)
   I=I+ki*.5*e+aw*(u-v); last=u
  data.append(np.array([np.full(n,t),np.full(n,r),np.full(n,Q),*x,u,4*(x[3]/.012)**3,30+3*((case==3)&(t-994*6.03e-5/x[3]>=50))]))
  a=f(x,t); b=f(x+h*a/2,t+h/2);c=f(x+h*b/2,t+h/2);z=f(x+h*c,t+h)
  x=x+h*(a+2*b+2*c+z)/6
 return np.array(data).transpose(1,0,2)
def metrics(data,start=10):
 t,r,Q,T,Tp,Tw,m,u,P,Tin=data[:,data[0,:,0]>=start]; t=t-start
 e=T-r; ae=abs(e); ts=np.max(np.where(ae>.1,t+.05,0),axis=0);ts[ts>t[-1]]=np.nan
 integ=lambda v:np.trapz(v,t,axis=0) if not hasattr(np,'trapezoid') else np.trapezoid(v,t,axis=0)
 return np.array([ts,e.max(0),e.min(0),ae[-1],integ(ae),integ(e*e),integ(t*ae),integ(P),T.max(0),m[-1]*1000,abs(np.diff(u,axis=0)).sum(0)*1000]).T
grid=np.array(list(itertools.product([1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7,7.5,8],[.12,.18,.24,.30,.36,.42,.48,.54,.6,.66,.72,.78,.84,.9],[.5,1,2,3,4,5,6,7,8,9,10])))
a,b=[metrics(simulate(grid,i)) for i in (1,2)]
cost=a[:,4]+b[:,4]+.4*(a[:,0]+b[:,0])+25*np.maximum(-a[:,2],0)+5*np.maximum(-b[:,2],0)+.6*(a[:,10]+b[:,10])
best=grid[np.nanargmin(cost)];print(y,best,np.nanmin(cost))
np.savetxt(root/'sintonia.csv',np.c_[grid,cost],delimiter=',',header='Kp_g,Ki_g,Kd_g,J',comments='',fmt='%.9g')
for i in (1,2,3):
 d=simulate([best],i); print(i,metrics(d),metrics(d,90) if i==3 else '')
 print('max diff',np.max(abs(d[3]-simulate([best],i,.01)[3,::5])))
 np.savetxt(root/f'E{i}.csv',d[:,:,0].T,delimiter=',',header='t_s,ref_C,Q_W,Tj_C,Tcp_C,Tw_C,m_kg_s,u_kg_s,P_W,Tin_C',comments='',fmt='%.11g')

# Ensayo de control sin realimentacion anti-windup. Todo lo demas se mantiene.
d=simulate([best],3,aw=0)
np.savetxt(root/'E3_sin_AW.csv',d[:,:,0].T,delimiter=',',header='t_s,ref_C,Q_W,Tj_C,Tcp_C,Tw_C,m_kg_s,u_kg_s,P_W,Tin_C',comments='',fmt='%.11g')
print('E3 sin anti-windup, desde t=90', metrics(d,90))
