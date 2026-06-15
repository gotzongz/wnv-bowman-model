function par = parametros_wnv_estacional()
% PARAMETROS_WNV_ESTACIONAL  Parametros del modelo WNV de Bowman (2005) con
% una EXTENSION: reclutamiento de mosquitos dependiente del tiempo, PiM(t),
% para introducir estacionalidad (veranos con muchos mosquitos, inviernos
% con pocos). El resto de constantes biologicas son las de la Tabla 1.
%
% IMPORTANTE: esto YA NO es el modelo autonomo original de Bowman. Es una
% variante para estudiar brotes anuales recurrentes. Se mantiene en carpeta
% aparte para no alterar el modelo de referencia.
%
% La forma usada es:
%     PiM(t) = PiM_mean * ( 1 + eps_seas * sin( 2*pi*(t - t0)/365 ) )
% con eps_seas en [0,1] para que PiM(t) >= 0 siempre. El pico se situa en
% verano mediante el desfase t0.

    % --- Parametros biologicos FIJOS (Tabla 1, identicos al modelo base) ---
    par.PiB  = 1000;
    par.PiH  = 30;
    par.muB  = 1/1000;
    par.muH  = 1/(70*365);
    par.b1   = 0.09;
    par.beta1 = 0.16;
    par.beta2 = 0.88;
    par.beta3 = 0.88;
    par.dB   = 5e-5;
    par.dH   = 5e-7;
    par.alpha = 1/14;
    par.delta = 1;
    par.tau   = 1/14;
    par.dH_hosp = par.dH;

    par.muM = 1/14;         % mortalidad del mosquito (vida media 14 dias)

    par.c = 0;  par.q = 0;
    par.b2 = par.b1 * (1 - par.c*par.q);

    % --- Parametros de la ESTACIONALIDAD (la extension) ---------------
    par.PiM_mean = 2e4;     % reclutamiento medio anual de mosquitos
    par.eps_seas = 0.95;    % amplitud estacional (0 = sin estacion; <=1)
    par.t0       = 81;      % desfase (dias): pico de mosquitos hacia verano
    %  Con estos valores el R0 "instantaneo" (que escala como sqrt(PiM(t)))
    %  oscila por encima de 1 en verano y por debajo de 1 en invierno, lo
    %  que genera ondas epidemicas que rebrotan cada ano.
end
