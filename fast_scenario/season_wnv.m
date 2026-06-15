%% SEASON_WNV  Modelo WNV de Bowman et al. (2005) - una SOLA temporada
%  Vista a CORTO PLAZO de la expansion de la epidemia: en lugar de integrar
%  hasta el equilibrio (anos/decadas), se simula solo ~una temporada de WNV
%  (~200 dias). En el escenario 'rapido' (R0~3.26) eso basta para ver el
%  DESPEGUE EXPONENCIAL de la infeccion desde una pequena introduccion.
%
%  Importante: el modelo de Bowman es AUTONOMO (tasas constantes, sin
%  forzamiento estacional). "Una temporada" aqui significa simplemente un
%  horizonte corto que captura la FASE DE INVASION, cuando las poblaciones
%  susceptibles apenas se han tocado y los infectados crecen como exp(r t).
%
%  Mismo modelo y mismos archivos que main_wnv.m; solo cambia el horizonte
%  y el enfoque (infectados a corto plazo en vez de equilibrio).

clear; clc; close all;

%% ------------------------------------------------------------------
%  1) PARAMETROS y tasa de crecimiento teorica r
%  ------------------------------------------------------------------
par = parametros_wnv('rapido');     % R0 ~ 3.26 (en 'base' no se ve nada en 1 temporada)
R0  = calc_R0(par);

% Tasa de crecimiento de la invasion: autovalor dominante del subsistema
% infeccioso (Mi,Bi) linealizado en el DFE. r > 0 <=> R0 > 1.
NM = par.PiM/par.muM;
a  = par.b1*par.beta1*NM/(par.PiB/par.muB);   % d(dMi)/dBi en el DFE
cc = par.b1*par.beta2;                        % d(dBi)/dMi en el DFE
Jdfe = [ -par.muM, a ; cc, -(par.muB+par.dB) ];
r = max(real(eig(Jdfe)));                     % tasa de crecimiento (1/dia)

fprintf('==============================================\n');
fprintf(' WNV - UNA TEMPORADA (corto plazo, escenario rapido)\n');
fprintf('==============================================\n');
fprintf(' R0 = %.3f   r = %.5f /dia   t_duplicacion = %.0f dias\n', ...
        R0, r, log(2)/r);
fprintf('----------------------------------------------\n');

%% ------------------------------------------------------------------
%  2) CONDICIONES INICIALES: introduccion pequena en el DFE
%  ------------------------------------------------------------------
Mu0 = par.PiM/par.muM;  Bu0 = par.PiB/par.muB;  S0 = par.PiH/par.muH;

n_sem  = 10;                % introduccion inicial (p.ej. aves migratorias)
siembra = 'ave';           % 'ave' (introduccion realista) | 'mosquito' | 'ambos'
switch siembra
    case 'mosquito', Mi0 = n_sem; Bi0 = 0;
    case 'ave',      Mi0 = 0;     Bi0 = n_sem;
    case 'ambos',    Mi0 = n_sem; Bi0 = n_sem;
end
y0 = [ Mu0; Mi0; Bu0-Bi0; Bi0; S0; 0; 0; 0; 0 ];

%% ------------------------------------------------------------------
%  3) INTEGRACION de UNA TEMPORADA con Euler explicito
%  ------------------------------------------------------------------
h        = 0.01;
T_season = 200;             % duracion de una temporada de WNV (dias)
[t, Y] = euler_wnv(@rhs_wnv, [0 T_season], y0, h, par);

Mi = Y(:,2); Bi = Y(:,4);
S  = Y(:,5); E = Y(:,6); I = Y(:,7); H = Y(:,8);

%% ------------------------------------------------------------------
%  4) FIGURA 1: expansion de la epidemia durante la temporada
%  ------------------------------------------------------------------
figure('Name','Una temporada de WNV (corto plazo)','Color','w');

subplot(2,2,1);
plot(t, Mi, 'r', t, Bi, 'b', 'LineWidth', 1.6);
xlabel('dias'); ylabel('infectados');
legend('M_i (mosquitos)','B_i (aves)','Location','northwest');
title('Reservorio: mosquitos y aves infectados'); grid on;

subplot(2,2,2);
plot(t, E, 'm', t, I, 'r', t, H, 'g', 'LineWidth', 1.6);
xlabel('dias'); ylabel('humanos');
legend('E','I','H','Location','northwest');
title('Casos humanos durante la temporada'); grid on;

% Panel log: muestra que el crecimiento es EXPONENCIAL (recta) con pendiente r
subplot(2,2,[3 4]);
semilogy(t, Bi, 'b', 'LineWidth', 1.8); hold on;
semilogy(t, Mi, 'r', 'LineWidth', 1.4);
% Recta teorica exp(r t), anclada tras el transitorio inicial (t=100 d)
k0 = find(t>=100,1);
ref = Bi(k0)*exp(r*(t - t(k0)));
semilogy(t, ref, 'k--', 'LineWidth', 1.4);
xlabel('dias'); ylabel('infectados (escala log)');
legend('B_i','M_i', sprintf('exp(r t), r=%.4f/d', r),'Location','southeast');
title('Crecimiento exponencial de la invasion (recta en escala log)');
grid on; hold off;

%% ------------------------------------------------------------------
%  5) RESUMEN NUMERICO de la temporada
%  ------------------------------------------------------------------
fprintf(' Tras %d dias (1 temporada):\n', T_season);
fprintf('   B_i: %.1f -> %.1f   (x%.1f)\n', Bi(1), Bi(end), Bi(end)/max(Bi(1),eps));
fprintf('   M_i: %.1f -> %.1f\n', Mi(1), Mi(end));
fprintf('   Casos humanos al final: E=%.2f  I=%.3f  H=%.2f\n', E(end), I(end), H(end));
fprintf('   Casos sintomaticos acumulados aprox (flujo a I): %.2f\n', ...
        par.alpha*trapz(t, E));
% La fase de invasion apenas toca a los susceptibles:
fprintf('   Susceptibles practicamente intactos: Bu cae %.4f%%, S cae %.5f%%\n', ...
        100*(Bu0-Y(end,3))/Bu0, 100*(S0-S(end))/S0);
fprintf('==============================================\n');
