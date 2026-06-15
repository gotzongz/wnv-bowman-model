function dydt = rhs_wnv_estacional(t, y, par)
% RHS_WNV_ESTACIONAL  Lado derecho del modelo WNV con reclutamiento de
% mosquitos ESTACIONAL, PiM(t). Identico al rhs_wnv original salvo que el
% termino de nacimientos de mosquitos depende del tiempo.
%
%   dydt = rhs_wnv_estacional(t, y, par)
%
% y = [Mu; Mi; Bu; Bi; S; E; I; H; R]

    % --- Reclutamiento de mosquitos dependiente del tiempo (estacional) ---
    PiM_t = par.PiM_mean * (1 + par.eps_seas * sin(2*pi*(t - par.t0)/365));
    PiM_t = max(PiM_t, 0);        % salvaguarda: nunca negativo

    % --- Desempaquetar estado -------------------------------------------
    Mu = y(1);  Mi = y(2);
    Bu = y(3);  Bi = y(4);
    S  = y(5);  E  = y(6);  I = y(7);  H = y(8);  R = y(9);

    NB = Bu + Bi;   if NB <= 0, NB = eps; end
    NH = S + E + I + H + R;   if NH <= 0, NH = eps; end

    % --- Fuerzas de infeccion -------------------------------------------
    inf_M = par.b1 * par.beta1 * Mu * Bi / NB;
    inf_B = par.b1 * par.beta2 * Mi * Bu / NB;
    inf_H = par.b2 * par.beta3 * Mi * S  / NH;

    % --- Sistema de EDOs (solo cambia PiM -> PiM_t) ----------------------
    dMu = PiM_t   - inf_M - par.muM*Mu;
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
