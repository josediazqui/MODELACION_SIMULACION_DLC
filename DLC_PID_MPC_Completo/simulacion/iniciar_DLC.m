function tabla=iniciar_DLC(modo)
% Desde la carpeta descomprimida: iniciar_DLC o iniciar_DLC('paralelo')
% 'recrear' construye el PID con la API local en un archivo nuevo sin reemplazar modelos.
if nargin==0, modo='pid'; end
assert(any(strcmpi(modo,{'pid','paralelo','recrear'})),'Use pid, paralelo o recrear.');
assert(~isempty(ver('simulink')),'Se necesita MATLAB con Simulink.');
ruta=fileparts(mfilename('fullpath'));
old=pwd; limpiar=onCleanup(@()cd(old)); cd(ruta);
paralelo=strcmpi(modo,'paralelo');
if paralelo
    assert(~isempty(which('mpc')) && ~isempty(which('ss')), ...
        'El comparador necesita Control System Toolbox y Model Predictive Control Toolbox. Use iniciar_DLC para el PID solo.');
end
% R2025b: generar directamente en el formato nativo de la instalacion.
mdl='DLC_PID_R2025b';
archivo=fullfile(ruta,[mdl '.slx']);
if strcmpi(modo,'recrear') || ~isfile(archivo)
    mdl=reconstruir_PID();
elseif bdIsLoaded(mdl)
    assert(strcmpi(get_param(mdl,'FileName'),archivo), ...
        'Existe otro modelo con el mismo nombre. Use iniciar_DLC(''recrear'').');
else
    load_system(archivo);
end
fprintf('Modelo utilizado: %s\n',get_param(mdl,'FileName'));
open_system(mdl);
set_param(mdl,'ZoomFactor','FitSystem');
if paralelo
    mdl=paralelo_DLC(mdl); paths={[mdl '/PID'],[mdl '/MPC']};
else
    paths={mdl};
end
dirout=tempname(ruta); [~,id]=fileparts(dirout);
dirout=fullfile(ruta,['resultados_' id]); mkdir(dirout);
fprintf('Resultados en %s\n',dirout);
T0=30+350/(0.012*4178)+350/25+350*.05;
% Escenario, referencia final, carga, cambio a 90s, entrada CDU final, fin, FF
tests=[1 T0-5 350 0 30 80 1;2 T0 430 0 30 80 0;3 T0 500 -150 33 140 1];
if paralelo, tests=[tests;2 T0 430 0 30 80 1]; end
tabla=table();
for k=1:size(tests,1)
    v=tests(k,:); E=v(1);
    in=Simulink.SimulationInput(mdl);
    in=in.setModelParameter('StopTime',num2str(v(6)),'MaxStep','0.05','RelTol','1e-7','AbsTol','1e-9','ReturnWorkspaceOutputs','on');
    for j=1:numel(paths)
        s=paths{j}; names={'Referencia C','Carga W','Descarga W'};
        for l=1:3
            b=[s '/' names{l}]; par='After';
            % R2025b usa After para el valor final del bloque Step.
            in=in.setBlockParameter(b,par,sprintf('%.16g',v(l+1)));
        end
        in=in.setBlockParameter([s '/Entrada final C'],'Value',num2str(v(5)));
    end
    if paralelo, in=in.setBlockParameter([mdl '/MPC/FF'],'Value',num2str(v(7))); end
    res=sim(in);
    labels={'PID','MPC con MD'}; if ~v(7), labels{2}='MPC sin MD'; end
    logs={'dlc_log','mpc_log'}; tag=sprintf('E%d',E);
    if k==4, tag='E2_MD'; end
    datos=cell(1,numel(paths));
    for j=1:numel(paths)
        a=res.get(logs{j}); t=a.Time(:); d=squeeze(a.Data);
        if size(d,1)~=numel(t),d=d.';end
        assert(size(d,2)==9 && all(isfinite(d(:))),'Registro de nueve senales no valido.');
        x=array2table([t d],'VariableNames',{'t_s','ref_C','Q_W','Tj_C','Tcp_C','Tw_C','m_kg_s','u_kg_s','P_W','Tin_C'});
        assert(abs(t(end)-v(6))<1e-6 && abs(x.Tj_C(1)-T0)<1e-6,'Tiempo o estado inicial incorrecto.');
        assert(max(x.u_kg_s)<=.0250001 && min(x.u_kg_s)>=.0039999,'Orden fuera de rango.');
        if j==1
            assert(max(abs(diff(x.u_kg_s)))<=.0025001,'Se excede la rampa.');
            ref=readmatrix(fullfile(ruta,'referencia',sprintf('E%d.csv',E)));
            dif=max(abs(x.Tj_C-interp1(ref(:,1),ref(:,4),t,'linear','extrap')));
            fprintf('%s | Diferencia maxima Tj frente a RK4 independiente: %.6g C\n',tag,dif);
            if dif>.03, warning('Desviacion mayor a 0.03 C. Revise ganancias y escenarios.'); end
        end
        writetable(x,fullfile(dirout,[tag '_' logs{j} '.csv']));
        if k~=4 || j~=1
            met=medir(x,E,labels{j},10);
            if E==3, met=[met;medir(x,E,labels{j},90)]; end
            if isempty(tabla),tabla=met;else,tabla=[tabla;met];end
        end
        datos{j}=x;
    end
    graficos_DLC(E,datos,labels,dirout,tag);
    writetable(tabla,fullfile(dirout,'metricas.csv'));
end
disp(tabla);
fprintf('Los cambios de escenario son temporales. El diagrama vuelve al caso E1.\n');
end

function m=medir(x,E,ctrl,t0)
i=x.t_s>=t0-1e-8; t=x.t_s(i)-t0; y=x.Tj_C(i); r=x.ref_C(i);
e=y-r; u=x.u_kg_s(i); p=x.P_W(i); q=x.m_kg_s(i);
ia=trapz(t,abs(e)); is=trapz(t,e.^2); it=trapz(t,t.*abs(e));
ts=NaN; tr=NaN; mp=NaN; last=find(abs(e)>.10,1,'last');
if isempty(last),ts=0;elseif last<numel(t),ts=t(last+1);end
if E==1
    z=(y-y(1))/(r(end)-y(1)); a=find(z>=.1,1); b=find(z>=.9,1);
    if ~isempty(a)&&~isempty(b),tr=t(b)-t(a);end
    mp=100*max(0,max(z)-1);
end
tail=t>=t(end)-5; [pk,ix]=max(abs(e));
m=table(E,{ctrl},t0,tr,ts,mp,pk,t(ix),max(y),min(y),abs(e(end)),is/t(end),sqrt(is/t(end)),...
    mean(e(tail).^2),ia,is,it,100*q(end)/.025,max(q),trapz(t,p),p(end),...
    sum(abs(diff(u)))+abs(u(1)-x.u_kg_s(find(i,1)-1)),...
    sum(diff(t).*(u(1:end-1)>=.025-1e-8)),max(y)>85,...
    'VariableNames',{'Ensayo','Control','Inicio_s','Tr_s','Ts_01C_s','Mp_pct','PicoAbs_C','TiempoPico_s','Tmax_C','Tmin_C','ErrorFinal_C','MSE_C2','RMSE_C','MSE_5s_C2','IAE','ISE','ITAE','CaudalFinal_pct','CaudalMax_kg_s','Energia_J','PotenciaFinal_W','VariacionOrden_kg_s','SaturacionAlta_s','Supera85'});
end
