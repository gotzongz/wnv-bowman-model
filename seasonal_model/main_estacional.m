%% MAIN_ESTACIONAL  Modelo WNV de Bowman (2005) con ESTACIONALIDAD
%  Extension del modelo: el reclutamiento de mosquitos oscila con el ano,
%      PiM(t) = PiM_mean * (1 + eps_seas*sin(2*pi*(t - t0)/365)),
%  de modo que hay muchos mosquitos en verano y pocos en invierno. Esto
%  genera BROTES EPIDEMICOS ANUALES RECURRENTES, como se observa en WNV.
%
%  OJO: ya NO es el modelo autonomo de Bowman; es una variante en carpeta
%  aparte. Archivos:
%    parametros_wnv_estacional.m -> parametros + forzamiento estacional
%    rhs_wnv_estacional.m        -> EDOs con PiM(t)
%    euler_wnv.m / calc_R0.m     -> identicos al modelo base
%    main_estacional.m           -> este script
%
%  Historia que se vera: invasion lenta -> primer gran brote -> el sistema
%  se asienta en un CICLO ANUAL ESTABLE (ondas que rebrotan cada verano).

clear; clc; close all;

%% 1) PARAMETROS y forzamiento estacional ---------------------------
par = parametros_wnv_estacional();

% R0 "instantaneo" (escala con sqrt(PiM(t))): cruza 1 a lo largo del ano
PiM_min = par.PiM_mean*(1 - par.eps_seas);
PiM_max = par.PiM_mean*(1 + par.eps_seas);
pmn = par; pmn.PiM = PiM_min;  R0min = calc_R0(pmn);
pmx = par; pmx.PiM = PiM_max;  R0max = calc_R0(pmx);
pmean = par; pmean.PiM = par.PiM_mean;  R0mean = calc_R0(pmean);

fprintf('==============================================\n');
fprintf(' WNV ESTACIONAL - brotes anuales recurrentes\n');
fprintf('==============================================\n');
fprintf(' PiM(t) = %.0f * (1 + %.2f*sin(2pi(t-%d)/365))\n', ...
        par.PiM_mean, par.eps_seas, par.t0);
fprintf(' PiM oscila en [%.0f, %.0f]\n', PiM_min, PiM_max);
fprintf(' R0 instantaneo:  invierno=%.2f  medio=%.2f  verano=%.2f\n', ...
        R0min, R0mean, R0max);
fprintf(' (R0<1 en invierno -> la onda recede; R0>1 en verano -> rebrota)\n');
fprintf('----------------------------------------------\n');

%% 2) CONDICIONES INICIALES: introduccion pequena -------------------
Mu0 = par.PiM_mean/par.muM;  Bu0 = par.PiB/par.muB;  S0 = par.PiH/par.muH;
Bi0 = 5;                                  % se introducen 5 aves infectadas
y0 = [Mu0; 0; Bu0-Bi0; Bi0; S0; 0; 0; 0; 0];

%% 3) INTEGRACION (Euler explicito) sobre 20 anos -------------------
%  h=0.02 es de sobra estable/preciso (la tasa mas rapida es delta=1/dia);
%  se valida con ode45 mas abajo.
h     = 0.02;
nAnos = 20;
[t, Y] = euler_wnv(@rhs_wnv_estacional, [0 nAnos*365], y0, h, par);
anos = t/365;

Mu=Y(:,1); Mi=Y(:,2); Bu=Y(:,3); Bi=Y(:,4);
E=Y(:,6); I=Y(:,7); H=Y(:,8);

%% 4) FIGURA 1: forzamiento estacional y R0(t) ----------------------
PiM_t = par.PiM_mean*(1 + par.eps_seas*sin(2*pi*(t - par.t0)/365));
R0_t  = R0mean * sqrt(max(PiM_t,0)/par.PiM_mean);   % R0(t) ~ sqrt(PiM(t))

figure('Name','Estacionalidad: PiM(t) y R0(t)','Color','w');
sel = anos<=3;                                      % primeros 3 anos
yyaxis left;  plot(anos(sel), PiM_t(sel), 'LineWidth',1.6);
ylabel('\Pi_M(t)  (reclutamiento mosquitos)');
yyaxis right; plot(anos(sel), R0_t(sel), 'LineWidth',1.6); hold on;
yline(1,'k--','R_0 = 1'); ylabel('R_0(t) instantaneo');
xlabel('anos'); title('Forzamiento estacional del modelo'); grid on;

%% 5) FIGURA 2: 20 anos -> invasion + asentamiento en ciclo anual ---
figure('Name','20 anos: brotes anuales recurrentes','Color','w');
subplot(2,1,1);
plot(anos, Bi, 'b', 'LineWidth',1.1);
ylabel('B_i (aves infectadas)'); grid on;
title('Brotes anuales: invasion, primer gran brote y ciclo estable');
subplot(2,1,2);
plot(anos, H, 'g', anos, I, 'r', 'LineWidth',1.1);
ylabel('humanos'); xlabel('anos'); legend('H','I','Location','northwest'); grid on;

%% 6) FIGURA 3: zoom a los ultimos 5 anos (ciclo anual estable) -----
figure('Name','Ciclo anual estable (ultimos 5 anos)','Color','w');
sel2 = anos>=nAnos-5;
subplot(2,1,1);
plot(anos(sel2), Mi(sel2), 'r', anos(sel2), Bi(sel2)/100, 'b', 'LineWidth',1.4);
ylabel('infectados'); legend('M_i','B_i /100','Location','northeast'); grid on;
title('Reservorio: un brote cada verano (estado estacionario periodico)');
subplot(2,1,2);
plot(anos(sel2), H(sel2), 'g', 'LineWidth',1.5);
ylabel('H (hospitalizados)'); xlabel('anos'); grid on;
title('Casos humanos: pico anual recurrente');

%% 7) RESUMEN de los brotes anuales ---------------------------------
fprintf(' Pico de aves infectadas (B_i) por ano:\n');
for k = 1:nAnos
    m = (anos>=k-1) & (anos<k);
    [pk, ip] = max(Bi(m)); tt = t(m);
    diaPico = mod(tt(ip), 365);
    fprintf('   ano %2d: pico B_i = %9.0f  (dia del ano ~%3.0f)\n', k, pk, diaPico);
end
% Pico humano en el regimen estacionario (ultimos 5 anos):
fprintf(' Pico humano anual (H) ya estabilizado: %.1f\n', max(H(sel2)));
fprintf('----------------------------------------------\n');

%% 8) VALIDACION vs ode45 (primeros 8 anos, solo comprobacion) ------
Tval = 8*365;
sv = t<=Tval;
opts = odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',5);
[t45,Y45] = ode45(@(tt,yy) rhs_wnv_estacional(tt,yy,par), [0 Tval], y0, opts);
Yi = interp1(t(sv), Y(sv,:), t45);
idx=[2 4 6 7 8];
err = norm(Yi(:,idx)-Y45(:,idx))/norm(Y45(:,idx));
fprintf(' VALIDACION vs ode45 (0-8 anos): error relativo = %.3e\n', err);
fprintf(' VALIDACION no-negatividad: min(Y) = %.3g\n', min(Y(:)));
fprintf('==============================================\n');
fprintf('\nListo (modelo estacional). 3 figuras generadas.\n');
