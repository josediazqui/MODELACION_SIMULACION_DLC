# Ejecutar con Python, Matplotlib y NumPy. Solo redibuja las curvas PID.
import numpy as np, matplotlib.pyplot as plt
from pathlib import Path
base=Path(__file__).resolve().parents[2]
(base/'figuras').mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Liberation Sans','mathtext.fontset':'dejavusans','font.size':10.2,'axes.linewidth':.68,'axes.edgecolor':'#383838','xtick.direction':'in','ytick.direction':'in','grid.color':'#dedede','grid.linewidth':.48,'axes.axisbelow':True,'legend.fontsize':9.5,'legend.fancybox':False,'legend.framealpha':1.,'legend.edgecolor':'#333333','xtick.top':True,'ytick.right':True})
for i in [1,2,3]:
 t,r,Q,T,a,b,m,u,P,ti=np.loadtxt(base/('simulacion/referencia/E%d.csv'%i),delimiter=',',skiprows=1).T
 n=2 if i==2 else 3
 f,az=plt.subplots(n,1,figsize=(7.8,4.95 if i==2 else 5.04))
 f.subplots_adjust(top=.937,bottom=.094,left=.082,right=.917 if i==3 else .975,hspace=.44 if n==3 else .36)
 ax,bx=az[:2]
 for g in az:g.grid();g.set_xlim(0,t[-1]);g.tick_params(labelsize=9.5,pad=3,length=5,width=.6)
 ax.set_title(['Escenario 1: Seguimiento de referencia (-5 °C)','Escenario 2: Rechazo de escalón de carga térmica (350 → 430 W)','Escenario 3: Saturación (500 W), perturbación de CDU (+3 °C) y desaturación'][i-1],fontsize=11.3,fontweight='bold',pad=5)
 ax.plot(t,T,'b',lw=1.6,label=r'$\mathrm{T}_\mathrm{j}$ (PID)')
 ax.step(t,r,['r--','k--','k:'][i-1],where='post',lw=1.3,label='Referencia')
 ax.set_ylabel(r'$\mathrm{T}_\mathrm{j}$ [°C]')
 if i!=3:ax.legend(loc='upper right',borderpad=.35,handlelength=3.5)
 else:ax.axhline(85,color='red',ls='--',lw=1.3)
 ax.set_ylim(*[(63.2,68.8),(68,73),(64.5,85.6)][i-1])
 bx.plot(t,4000*m,'b' if i==2 else 'k',lw=1.6);bx.set_ylabel('Bomba [% máx.]');bx.set_ylim(0 if i==3 else 40,110 if i==3 else 100)
 if i==1:
  az[2].plot(t,P,'m',lw=1.6);az[2].set_ylabel(r'$\mathrm{P}_{\mathrm{bomba}}$ [W]');az[2].set_ylim(0,35)
 if i==3:
  g=az[2];h=g.twinx();blue='#0072bd';orange='#d95319'
  g.step(t,Q,where='post',color=blue,lw=1.5);h.step(t,ti,where='post',color=orange,lw=1.5)
  g.set_ylim(345,505);h.set_ylim(29.9,33.1)
  for v,col,side,lab in [(g,blue,'left',r'$\mathrm{Q}_{\mathrm{CPU}}$ [W]'),(h,orange,'right',r'$\mathrm{T}_{\mathrm{w,in}}^{\mathrm{eff}}$ [°C]')]:
   v.tick_params(axis='y',colors=col,labelsize=9.5);v.set_ylabel(lab,color=col); v.spines[side].set_color(col)
 az[-1].set_xlabel('Tiempo [s]',labelpad=1)
 for ext in ['png','pdf']:f.savefig(base/f'figuras/PID_E{i}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.035)
