function [yeq, info] = equilibrio_endemico(par)
% EQUILIBRIO_ENDEMICO  Calcula el equilibrio endemico (EE) del modelo WNV
% resolviendo el estado estacionario de forma algebraica (sin integrar).
%
%   [yeq, info] = equilibrio_endemico(par)
%
% Por que NO se integra para obtener el equilibrio:
%   La convergencia al EE ocurre en la escala de las DECADAS (aves
%   infectadas ~1000 dias, humanos ~70 anos). Integrar hasta el equilibrio
%   en cada punto de una malla seria carisimo y, si el horizonte se queda
%   corto, da valores FALSOS (sin converger). Resolver las ecuaciones de
%   equilibrio es exacto e inmediato.
%
% Salida:
%   yeq  : vector [Mu Mi Bu Bi S E I H R] en equilibrio.
%   info : struct con R0 y bandera de convergencia.
%
% El subsistema mosquito-ave esta DESACOPLADO de los humanos (dead-end),
% asi que se resuelve primero (Newton 2x2 a mano) y luego los humanos.

    R0 = calc_R0(par);
    info.R0 = R0;

    % --- Caso R0 <= 1: el unico equilibrio (estable) es el DFE ----------
    if R0 <= 1
        yeq = [par.PiM/par.muM; 0; par.PiB/par.muB; 0; par.PiH/par.muH; 0;0;0;0];
        info.convergio = true;
        info.tipo = 'DFE';
        return;
    end

    % ====================================================================
    %  1) Equilibrio mosquito-ave: resolver F(Mi,Bi)=0 con Newton 2x2
    % ====================================================================
    NM = par.PiM / par.muM;          % poblacion total de mosquitos (constante)

    % Residuos del estado estacionario (ver deduccion en los comentarios):
    %   Mu = NM - Mi
    %   Bu = (PiB - (muB+dB)*Bi)/muB
    %   NB = Bu + Bi
    %   F1 =  b1*beta1*Mu*Bi/NB - muM*Mi          (= dMi/dt)
    %   F2 =  b1*beta2*Mi*Bu/NB - (muB+dB)*Bi     (= dBi/dt)
    F = @(z) residuos_MB(z, par, NM);

    % Estimacion inicial alejada del DFE (para no caer en la raiz trivial):
    z = [0.1*NM; 0.4*par.PiB/par.muB];

    convergio = false;
    for it = 1:100
        Fz = F(z);
        % Jacobiano numerico (diferencias finitas centradas)
        J = zeros(2);
        for j = 1:2
            dz = zeros(2,1);
            paso = max(1e-6, 1e-6*abs(z(j)));
            dz(j) = paso;
            J(:,j) = (F(z+dz) - F(z-dz)) / (2*paso);
        end
        delta = J \ (-Fz);            % paso de Newton
        z = z + delta;
        z = max(z, 0);                % las poblaciones no pueden ser negativas
        if norm(delta) < 1e-9*(1+norm(z))
            convergio = true; break;
        end
    end

    Mi = z(1);  Bi = z(2);
    Mu = NM - Mi;
    Bu = (par.PiB - (par.muB+par.dB)*Bi) / par.muB;

    % ====================================================================
    %  2) Equilibrio de humanos dado Mi (punto fijo escalar en NH)
    % ====================================================================
    NH = par.PiH / par.muH;          % arranque: poblacion humana sin enfermedad
    for it = 1:200
        lamH = par.b2 * par.beta3 * Mi / NH;        % fuerza de infeccion humana
        S = par.PiH / (par.muH + lamH);
        E = lamH * S / (par.muH + par.alpha);
        I = par.alpha * E / (par.muH + par.delta);
        H = par.delta * I / (par.muH + par.dH_hosp + par.tau);
        R = par.tau * H / par.muH;
        NH_new = S + E + I + H + R;
        if abs(NH_new - NH) < 1e-9*(1+NH), NH = NH_new; break; end
        NH = NH_new;
    end

    yeq = [Mu; Mi; Bu; Bi; S; E; I; H; R];
    info.convergio = convergio;
    info.tipo = 'endemico';
end

% ------------------------------------------------------------------------
function Fz = residuos_MB(z, par, NM)
    Mi = z(1);  Bi = z(2);
    Mu = NM - Mi;
    Bu = (par.PiB - (par.muB+par.dB)*Bi) / par.muB;
    NB = Bu + Bi;
    if NB <= 0, NB = eps; end
    F1 = par.b1*par.beta1*Mu*Bi/NB - par.muM*Mi;
    F2 = par.b1*par.beta2*Mi*Bu/NB - (par.muB+par.dB)*Bi;
    Fz = [F1; F2];
end
