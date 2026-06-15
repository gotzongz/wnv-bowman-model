%% MAIN_WNV  Script principal: modelo WNV de Bowman et al. (2005)
%  Resuelve el sistema de 9 EDOs con EULER EXPLICITO programado a mano y
%  reproduce el comportamiento cualitativo del modelo y las estrategias de
%  control (reduccion de mosquitos y proteccion personal).
%
%  Archivos del proyecto:
%    parametros_wnv.m     -> estructura de parametros (Tabla 1)
%    rhs_wnv.m            -> lado derecho de las 9 EDOs
%    euler_wnv.m          -> integrador de Euler explicito generico
%    calc_R0.m            -> numero reproductivo basico
%    equilibrio_endemico.m-> equilibrio endemico exacto (sin integrar)
%    main_wnv.m           -> este script
%
%  -------------------------------------------------------------------
%  NOTA SOBRE LA ESCALA TEMPORAL (importante para "ver" los cambios):
%    Con estos parametros la epidemia tarda DECADAS en desarrollarse,
%    porque las aves infectadas viven ~1000 dias y los humanos ~70 anos.
%    Por eso el horizonte se mide en ANOS y se siembra una infeccion algo
%    mayor (n_sem) para que el despegue no se retrase tanto. El MODELO y
%    sus parametros NO se tocan: solo cambian la ventana de observacion y
%    la condicion inicial (la siembra no altera el equilibrio, solo el
%    tiempo que tarda en alcanzarse).
%  -------------------------------------------------------------------
%
%  COMO CAMBIAR DE ESCENARIO:
%    - Endemico (la enfermedad persiste):   par = parametros_wnv('base');
%    - Erradicacion (R0 < 1):               par = parametros_wnv('control');
%      (equivale a bajar PiM por debajo de ~4.7e3, o bajar 1/muM = adulticidado)
%    - Proteccion personal:  fija par.c y par.q (b2 = b1*(1-c*q)).

clear; clc; close all;

%% ------------------------------------------------------------------
%  1) PARAMETROS y NUMERO REPRODUCTIVO BASICO
%  ------------------------------------------------------------------
par = parametros_wnv('base');     % <-- cambia a 'control' para erradicacion

R0 = calc_R0(par);
fprintf('==============================================\n');
fprintf(' Modelo WNV - Bowman et al. (2005)\n');
fprintf('==============================================\n');
fprintf(' PiM = %.4g , 1/muM = %.4g dias\n', par.PiM, 1/par.muM);
fprintf(' R0  = %.4f\n', R0);
if R0 < 1
    fprintf(' R0 < 1  -> se espera EQUILIBRIO LIBRE DE ENFERMEDAD\n');
else
    fprintf(' R0 > 1  -> se espera EQUILIBRIO ENDEMICO (infectados positivos)\n');
end
fprintf('----------------------------------------------\n');

%% ------------------------------------------------------------------
%  2) CONDICIONES INICIALES
%     Se parte del DFE y se introduce una infeccion (configurable).
%  ------------------------------------------------------------------
Mu0 = par.PiM / par.muM;     % equilibrio de mosquitos sin infeccion
Bu0 = par.PiB / par.muB;     % equilibrio de aves sin infeccion
S0  = par.PiH / par.muH;     % equilibrio de humanos sin infeccion

n_sem  = 100;                % tamano de la siembra inicial de infectados
siembra = 'ambos';           % 'mosquito', 'ave' o 'ambos'
switch siembra
    case 'mosquito', Mi0 = n_sem; Bi0 = 0;
    case 'ave',      Mi0 = 0;     Bi0 = n_sem;
    case 'ambos',    Mi0 = n_sem; Bi0 = n_sem;
end

%        [ Mu   Mi   Bu   Bi   S    E  I  H  R ]
y0 = [ Mu0; Mi0; Bu0-Bi0; Bi0; S0; 0; 0; 0; 0 ];

%% ------------------------------------------------------------------
%  3) INTEGRACION CON EULER EXPLICITO sobre la escala REAL del modelo
%  ------------------------------------------------------------------
h     = 0.01;                % paso (dias). delta=1/dia es la tasa mas rapida.
T_sim = 18000;               % ~49 anos: tiempo para ver la epidemia completa
tspan = [0 T_sim];

[t, Y] = euler_wnv(@rhs_wnv, tspan, y0, h, par);
anos = t/365;                % eje temporal en anos (mas legible)

% Desempaquetar columnas
Mu = Y(:,1); Mi = Y(:,2);
Bu = Y(:,3); Bi = Y(:,4);
S  = Y(:,5); E  = Y(:,6); I = Y(:,7); H = Y(:,8); R = Y(:,9);

%% ------------------------------------------------------------------
%  4) FIGURA 1: series temporales de los 9 compartimentos
%     Ahora SI se aprecian los cambios: las susceptibles caen y las
%     infectadas crecen hasta el equilibrio endemico.
%  ------------------------------------------------------------------
figure('Name','Series temporales (9 compartimentos)','Color','w');

subplot(3,1,1);
plot(anos, Mu, 'b', anos, Mi, 'r', 'LineWidth', 1.4);
ylabel('Mosquitos'); legend('M_u','M_i','Location','east');
title('Mosquitos hembra'); grid on;

subplot(3,1,2);
plot(anos, Bu, 'b', anos, Bi, 'r', 'LineWidth', 1.4);
ylabel('Aves'); legend('B_u','B_i','Location','east');
title('Aves (reservorio)'); grid on;

subplot(3,1,3);
plot(anos, S, 'k', anos, E, 'm', anos, I, 'r', anos, H, 'g', anos, R, 'b', ...
     'LineWidth', 1.2);
ylabel('Humanos'); xlabel('tiempo (anos)');
legend('S','E','I','H','R','Location','east');
title('Humanos'); grid on;

%% ------------------------------------------------------------------
%  5) FIGURA 2: infectados humanos (E, I, H) hasta el equilibrio
%  ------------------------------------------------------------------
figure('Name','Infectados humanos hasta el equilibrio','Color','w');
plot(anos, E, 'm', anos, I, 'r', anos, H, 'g', 'LineWidth', 1.5);
xlabel('tiempo (anos)'); ylabel('numero de humanos');
legend('E (asintomaticos)','I (sintomaticos)','H (hospitalizados)','Location','east');
title('Evolucion de infectados humanos hasta el equilibrio endemico'); grid on;

%% ------------------------------------------------------------------
%  6) VALIDACION 1: equilibrio numerico (Euler) vs equilibrio EXACTO
%  ------------------------------------------------------------------
[yeq, info] = equilibrio_endemico(par);
err_eq = norm(Y(end,:)' - yeq) / norm(yeq);
fprintf(' VALIDACION equilibrio: Euler(t=%d d) vs exacto\n', T_sim);
fprintf('   E**  exacto = %8.3f , Euler = %8.3f\n', yeq(6), E(end));
fprintf('   Bi** exacto = %8.0f , Euler = %8.0f\n', yeq(4), Bi(end));
fprintf('   error relativo del vector completo = %.3e\n', err_eq);
fprintf('----------------------------------------------\n');

%% ------------------------------------------------------------------
%  7) VALIDACION 2: comparacion con ode45 (solo comprobacion)
%  ------------------------------------------------------------------
opts = odeset('RelTol',1e-7,'AbsTol',1e-9);
[t45, Y45] = ode45(@(tt,yy) rhs_wnv(tt,yy,par), tspan, y0, opts);
Y_interp = interp1(t, Y, t45);
idx = [2 4 6 7 8];          % compartimentos infectados (Mi,Bi,E,I,H)
err_rel = norm(Y_interp(:,idx) - Y45(:,idx)) / max(norm(Y45(:,idx)), eps);
fprintf(' VALIDACION vs ode45: error relativo (infectados) = %.3e\n', err_rel);

%% ------------------------------------------------------------------
%  8) VALIDACION 3: conservacion de NM y permanencia en el DFE
%  ------------------------------------------------------------------
fprintf(' VALIDACION NM: NM(fin) = %.2f , PiM/muM = %.2f\n', ...
        Mu(end)+Mi(end), par.PiM/par.muM);
y0_dfe = [Mu0; 0; Bu0; 0; S0; 0; 0; 0; 0];
[~, Ydfe] = euler_wnv(@rhs_wnv, [0 2000], y0_dfe, h, par);
desv_dfe = max(abs(Ydfe(end,[2 4 6 7 8])));
fprintf(' VALIDACION DFE: max infectados sin siembra = %.3e (debe ~0)\n', desv_dfe);
fprintf('==============================================\n');

%% ==================================================================
%  FIGURAS DEL ARTICULO (Fig. 2, 3 y 4)
%  Las de equilibrio usan equilibrio_endemico.m (exacto e inmediato),
%  NO integracion corta (que daria valores sin converger).
%  ==================================================================

%% --- Fig. 2 del articulo: mapa de R0 en (1/muM , PiM) -------------
invmu_vec = linspace(4, 14, 60);
PiM_vec   = linspace(0, 2.2e4, 60);
[IM, PM]  = meshgrid(invmu_vec, PiM_vec);
R0grid = zeros(size(IM));
parR = parametros_wnv('base');
for ii = 1:numel(IM)
    parR.muM = 1/IM(ii);
    parR.PiM = PM(ii);
    R0grid(ii) = calc_R0(parR);
end

figure('Name','Fig.2 articulo: contorno de R0','Color','w');
contourf(IM, PM, R0grid, 0:0.2:2.2); hold on;
[Cc,hc] = contour(IM, PM, R0grid, [1 1], 'r', 'LineWidth', 2);
clabel(Cc, hc, 'Color','r','FontWeight','bold');
colorbar; xlabel('1/\mu_M  (dias)'); ylabel('\Pi_M');
title('R_0(\Pi_M, 1/\mu_M)   (curva roja: R_0 = 1)');

%% --- Fig. 3 del articulo: superficie E** en (1/muM , PiM) ---------
invmu3 = linspace(4, 14, 40);
PiM3   = linspace(2e3, 2.2e4, 40);
[IM3, PM3] = meshgrid(invmu3, PiM3);
Estar = zeros(size(IM3));
for ii = 1:numel(IM3)
    p = parametros_wnv('base');
    p.muM = 1/IM3(ii);
    p.PiM = PM3(ii);
    yeq3 = equilibrio_endemico(p);     % E** exacto (0 si R0<=1)
    Estar(ii) = yeq3(6);
end

figure('Name','Fig.3 articulo: superficie E**','Color','w');
surf(IM3, PM3, Estar); shading interp; colorbar;
xlabel('1/\mu_M  (dias)'); ylabel('\Pi_M'); zlabel('E^{**}');
title('Humanos asintomaticos en equilibrio E^{**}');
view(135,30);

%% --- Fig. 4 del articulo: E**+I**+H** vs 1/muM (adulticidado) -----
%  Comparacion con proteccion personal q = 0.7 y q = 1 (con c = 1).
invmu4 = linspace(4, 14, 60);
casos  = struct('q',{0, 0.7, 1.0}, 'col',{'k','b','r'}, ...
                'nom',{'sin proteccion','q = 0.7','q = 1'});

figure('Name','Fig.4 articulo: infectados vs adulticidado','Color','w'); hold on;
for jc = 1:numel(casos)
    tot = zeros(size(invmu4));
    for ii = 1:numel(invmu4)
        p = parametros_wnv('base');
        p.muM = 1/invmu4(ii);
        p.c = 1; p.q = casos(jc).q;
        p.b2 = p.b1 * (1 - p.c*p.q);          % reescalado por proteccion
        yeq4 = equilibrio_endemico(p);
        tot(ii) = yeq4(6) + yeq4(7) + yeq4(8); % E**+I**+H**
    end
    plot(invmu4, tot, casos(jc).col, 'LineWidth', 1.7, ...
         'DisplayName', casos(jc).nom);
end
xlabel('1/\mu_M  (dias)  [bajar = adulticidado]');
ylabel('E^{**} + I^{**} + H^{**}');
title('Efecto del adulticidado y la proteccion personal');
legend('Location','northwest'); grid on; hold off;

fprintf('\nListo. Figuras 1-2 (series temporales) y 2-3-4 del articulo generadas.\n');
