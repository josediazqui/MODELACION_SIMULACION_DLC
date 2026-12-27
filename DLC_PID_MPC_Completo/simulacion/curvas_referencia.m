% Redibuja exclusivamente los datos RK4. Para simular en Simulink, iniciar_DLC.
ruta=fileparts(mfilename('fullpath'));
salida=tempname(ruta);mkdir(salida);
for k=1:3
    x=readtable(fullfile(ruta,'referencia',sprintf('E%d.csv',k)));
    graficos_DLC(k,{x},{'PID'},salida,sprintf('PID_E%d',k));
end
fprintf('Figuras de referencia en %s\n',salida);
