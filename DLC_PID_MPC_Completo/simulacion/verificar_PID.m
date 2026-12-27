% Reproduce la orden del regulador con las temperaturas registradas en RK4.
% Ningun archivo original se reemplaza. No requiere MPC.
ruta=fileparts(mfilename('fullpath'));
for k=1:4
    archivos={'E1','E2','E3','E3_sin_AW'};
    x=readtable(fullfile(ruta,'referencia',[archivos{k} '.csv']));
    z=[]; err=0;
    for i=1:10:height(x)
        [u,z]=paso_PID(x.Tj_C(i),x.ref_C(i),z,k~=4);
        err=max(err,abs(u-x.u_kg_s(i)));
    end
    fprintf('%s | Diferencia de orden %.3g kg/s\n',archivos{k},err);
    assert(err<1e-7,'Revisar las ganancias y los estados iniciales.');
end
