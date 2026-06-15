function dydt = rhs_wnv(t, y, par)
% RHS_WNV  Lado derecho del sistema de 9 EDOs del modelo WNV de Bowman (2005).
%
%   dydt = rhs_wnv(t, y, par)
%
% Entrada:
%   t   : tiempo (no se usa; el sistema es autonomo, pero se mantiene en la
%         firma por compatibilidad con los integradores tipo (t,y)).
%   y   : vector columna de estado [Mu; Mi; Bu; Bi; S; E; I; H; R]
%   par : estructura de parametros (ver parametros_wnv.m)
%
% Salida:
%   dydt: vector columna con las 9 derivadas.
%
% Compartimentos:
%   Mu, Mi : mosquitos hembra no infectados / infectados
%   Bu, Bi : aves no infectadas / infectadas (hospedador reservorio)
%   S,E,I,H,R : humanos susceptibles, expuestos/asintomaticos, sintomaticos,
%               hospitalizados, recuperados (hospedador "sin salida").

    % --- Desempaquetar estado -------------------------------------------
    Mu = y(1);  Mi = y(2);
    Bu = y(3);  Bi = y(4);
    S  = y(5);  E  = y(6);  I = y(7);  H = y(8);  R = y(9);

    % --- Poblaciones totales --------------------------------------------
    NB = Bu + Bi;                 % aves totales
    NH = S + E + I + H + R;       % humanos totales

    % Proteccion frente a division por cero si una poblacion se anula.
    if NB <= 0, NB = eps; end
    if NH <= 0, NH = eps; end

    % --- Fuerzas de infeccion (terminos de transmision) -----------------
    % Mosquitos se infectan al picar aves infectadas:
    inf_M = par.b1 * par.beta1 * Mu * Bi / NB;
    % Aves se infectan al ser picadas por mosquitos infectados:
    inf_B = par.b1 * par.beta2 * Mi * Bu / NB;
    % Humanos se infectan al ser picados por mosquitos infectados:
    inf_H = par.b2 * par.beta3 * Mi * S  / NH;

    % --- Sistema de EDOs -------------------------------------------------
    dMu = par.PiM - inf_M - par.muM*Mu;
    dMi =           inf_M - par.muM*Mi;

    dBu = par.PiB - inf_B - par.muB*Bu;
    dBi =           inf_B - par.muB*Bi - par.dB*Bi;

    dS  = par.PiH - inf_H - par.muH*S;
    dE  =           inf_H - par.muH*E - par.alpha*E;
    dI  = par.alpha*E - par.muH*I - par.delta*I;
    dH  = par.delta*I - par.muH*H - par.dH_hosp*H - par.tau*H;
    dR  = par.tau*H   - par.muH*R;

    dydt = [dMu; dMi; dBu; dBi; dS; dE; dI; dH; dR];
end
