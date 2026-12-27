function f = graficos_DLC(E,datos,labels,carpeta,tag)
% Misma paleta del script Diseno_control_MPC.m. En comparaciones, el MPC
% conserva el trazo azul y el PID se identifica con un trazo rojo de raya y punto.
f=figure('Name',tag,'Color','w','Position',[70 65 820 545]);
doble=numel(datos)>1;
if doble, orden=[2 1]; else, orden=1; end
t=datos{1}.t_s; n=3-(E==2);
titulos={'Escenario 1: Seguimiento de referencia (-5 °C)', ...
    'Escenario 2: Rechazo de escalón de carga térmica (350 \rightarrow 430 W)', ...
    'Escenario 3: Saturación (500 W), perturbación de CDU (+3 °C) y desaturación'};
for k=1:n
    subplot(n,1,k);hold on;box on;grid on;
    for j=orden
        d=datos{j};
        if k==1
            estilo='b-'; if doble && j==1,estilo='r-.';end
            plot(d.t_s,d.Tj_C,estilo,'LineWidth',1.6,'DisplayName',['T_j (' labels{j} ')']);
        elseif k==2
            estilo='k-'; if E==2 || doble,estilo='b-';end
            if doble && j==1,estilo='r-.';end
            plot(d.t_s,100*d.m_kg_s/0.025,estilo,'LineWidth',1.6,'DisplayName',labels{j});
        elseif E==1
            estilo='m-';if doble && j==1,estilo='k-.';end
            plot(d.t_s,d.P_W,estilo,'LineWidth',1.6,'DisplayName',labels{j});
        else
            if j==orden(1)
                yyaxis left;stairs(d.t_s,d.Q_W,'Color',[0 .447 .741],'LineWidth',1.5);
                ylabel('Q_{CPU} [W]');set(gca,'YColor',[0 .447 .741]);ylim([345 505]);
            end
            yyaxis right;estilo='-';if doble && j==1,estilo='-.';end
            stairs(d.t_s,d.Tin_C,estilo,'Color',[.85 .325 .098],'LineWidth',1.5);
            ylabel('T_{w,in}^{eff} [°C]');set(gca,'YColor',[.85 .325 .098]);ylim([29.9 33.1]);
        end
    end
    if k==1
        estilo='r--'; if E==2 || doble,estilo='k--';end
        if E==3
            yline(85,'r--','LineWidth',1.3,'DisplayName','Límite de 85 °C');estilo='k:';
        end
        stairs(t,datos{1}.ref_C,estilo,'LineWidth',1.3,'DisplayName','Referencia');
        ylabel('T_j [°C]');title(titulos{E});
        if E~=3 || doble, legend('show','Location','northeast');end
    elseif k==2
        ylabel('Bomba [% máx.]');if E==3,ylim([0 110]);end
    elseif E==1
        ylabel('P_{bomba} [W]');
    end
    xlim([0 t(end)]);if k==n,xlabel('Tiempo [s]');end
end
% Exportar sin la barra flotante de los ejes ni su aviso en consola.
ejes = findall(f,'Type','axes');
for i = 1:numel(ejes)
    if ~isempty(ejes(i).Toolbar)
        ejes(i).Toolbar.Visible = 'off';
    end
end
drawnow;
exportgraphics(f,fullfile(carpeta,[tag '.png']),'Resolution',300,'BackgroundColor','white');
end
