function mdl = paralelo_DLC(base)
% Dos lazos completos e independientes en una misma simulacion.
% El MPC usa la configuracion original del grupo sin ejecutar clear ni close all.
load_system('mpclib');
obj=mpc_del_grupo();
mdl='DLC_Comparacion'; k=0;
while bdIsLoaded(mdl) || exist([mdl '.slx'],'file') || evalin('base',['exist(''' mdl '_obj'',''var'')'])
    k=k+1; mdl=sprintf('DLC_Comparacion_%d',k);
end
var=[mdl '_obj']; assignin('base',var,obj);
new_system(mdl);
set_param(mdl,'Solver','ode45','MaxStep','0.05','StopTime','80','ReturnWorkspaceOutputs','on');
for j=1:2
    nombres={'PID','MPC'}; s=[mdl '/' nombres{j}]; y=80+(j-1)*200;
    add_block('built-in/SubSystem',s,'Position',[90 y 325 y+135]);
    Simulink.BlockDiagram.copyContentsToSubsystem(base,s);
    add_block('built-in/Outport',[s '/Chip'],'Position',[1240 112 1270 128]);
    add_block('built-in/Outport',[s '/Caudal real'],'Port','2','Position',[1240 427 1270 443]);
    link(s,'Planta DLC no lineal/1','Chip/1');
    link(s,'Planta DLC no lineal/4','Caudal real/1');
end
% En la segunda copia, sustituir solo el controlador. Conservar los cables
% de los demas destinos que se ramifican desde Tj y referencia.
s=[mdl '/MPC']; c='PID discreto y anti-windup';
delete_line(s,'Planta DLC no lineal/1',[c '/1']);
delete_line(s,'Referencia C/1',[c '/2']);
delete_line(s,[c '/1'],'Planta DLC no lineal/1');
delete_line(s,[c '/1'],'Registro/7');
delete_block([s '/' c]);
set_param([s '/Datos'],'VariableName','mpc_log');
add_block('mpclib/MPC Controller',[s '/Predictivo'],'mpcobj',var,'md_inport','on','Position',[330 65 460 185]);
% El MPC original ya impone limites de mando y de incremento en el QP.
add_block('built-in/Saturate',[s '/Limites'],'LowerLimit','0.004','UpperLimit','0.025','Position',[500 100 555 140]);
add_block('built-in/Mux',[s '/MD'],'Inputs','2','Position',[170 445 175 485]);
add_block('built-in/Constant',[s '/Nominal'],'Value','[350;30]','Position',[35 705 115 735]);
add_block('built-in/Constant',[s '/FF'],'Value','1','Position',[65 655 115 685]);
add_block('built-in/Switch',[s '/Informacion'],'Criteria','u2 >= Threshold','Threshold','0.5','Position',[235 615 285 725]);
link(s,'CPU/1','MD/1'); link(s,'Cambio CDU a 50 s/1','MD/2');
link(s,'MD/1','Informacion/1'); link(s,'FF/1','Informacion/2'); link(s,'Nominal/1','Informacion/3');
src={'Planta DLC no lineal/1','Referencia C/1','Informacion/1'};
for j=1:3
    b=sprintf('Muestreo%d',j); y=25+60*(j-1);
    add_block('built-in/ZeroOrderHold',[s '/' b],'SampleTime','0.5','Position',[215 y 265 y+30]);
    link(s,src{j},[b '/1']); link(s,[b '/1'],sprintf('Predictivo/%d',j));
end
link(s,'Predictivo/1','Limites/1'); link(s,'Limites/1','Planta DLC no lineal/1'); link(s,'Limites/1','Registro/7');
for j=1:2
    tag={'Temperatura','Caudal'}; b=tag{j}; y=140+(j-1)*200;
    add_block('built-in/Mux',[mdl '/Par ' b],'Inputs','2','Position',[490 y-40 495 y+40]);
    add_block('built-in/Scope',[mdl '/' b],'Position',[630 y-25 700 y+25]);
    link(mdl,sprintf('PID/%d',j),['Par ' b '/1']);
    link(mdl,sprintf('MPC/%d',j),['Par ' b '/2']);
    link(mdl,['Par ' b '/1'],[b '/1']);
end
set_param(mdl,'SimulationCommand','update');
save_system(mdl,[mdl '.slx']); open_system(mdl);
fprintf('Para abrir este comparador en otra sesion, ejecutar primero %s = mpc_del_grupo();\n',var);
end
function link(s,a,b)
add_line(s,a,b,'autorouting','on');
end
