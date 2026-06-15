function par = parametros_wnv(escenario)
% PARAMETROS_WNV  Devuelve la estructura de parametros del modelo de
% Bowman et al. (2005) para el virus del Nilo Occidental (WNV).
%
%   par = parametros_wnv()            -> escenario base (endemico, R0 ~ 1.46)
%   par = parametros_wnv('base')      -> idem
%   par = parametros_wnv('control')   -> escenario de erradicacion (R0 < 1)
%   par = parametros_wnv('rapido')    -> endemico de ALTA transmision (R0~3.26)
%
% Todos los valores proceden de la Tabla 1 del articulo. Las tasas se dan
% en 1/dia. Los parametros marcados como "mandos" (PiM, muM, c, q) son los
% que el gestor puede variar para aplicar estrategias de control.
%
% -------------------------------------------------------------------------
% NOTA SOBRE EL ESCENARIO 'rapido':
%   Es el MISMO modelo y las MISMAS ecuaciones que 'base'. Solo sube el
%   reclutamiento de mosquitos a PiM = 5e4 (mas mosquitos = mas picaduras),
%   lo que lleva R0 de 1.46 a ~3.26. Al estar mas lejos del umbral R0=1, la
%   tasa de crecimiento de la epidemia es mucho mayor (duplicacion ~78 dias
%   frente a ~600 dias en 'base'), asi que la dinamica se desarrolla en
%   ANOS en lugar de DECADAS. Sigue siendo fisicamente coherente: PiM=5e4
%   esta dentro del rango que el propio articulo explora (hasta ~2.2e4 en
%   sus figuras; aqui se sube algo mas para acelerar el transitorio, sin
%   alterar ninguna otra constante biologica).
% -------------------------------------------------------------------------

    if nargin < 1
        escenario = 'base';
    end

    % ---------------------------------------------------------------
    % Parametros FIJOS del modelo (Tabla 1)
    % ---------------------------------------------------------------
    par.PiB  = 1000;        % reclutamiento de aves susceptibles (1/dia)
    par.PiH  = 30;          % reclutamiento de humanos susceptibles (1/dia)

    par.muB  = 1/1000;      % mortalidad natural de aves (1/dia); vida ~1000 d
    par.muH  = 1/(70*365);  % mortalidad natural de humanos (1/dia); vida ~70 a

    par.b1   = 0.09;        % tasa de picadura sobre aves (1/dia)
    par.beta1 = 0.16;       % prob. transmision ave -> mosquito
    par.beta2 = 0.88;       % prob. transmision mosquito -> ave
    par.beta3 = 0.88;       % prob. transmision mosquito -> humano

    par.dB   = 5e-5;        % mortalidad inducida por WNV en aves (1/dia)
    par.dH   = 5e-7;        % mortalidad inducida por WNV en humanos (1/dia)

    par.alpha = 1/14;       % 1/periodo de incubacion en humanos (1/dia)
    par.delta = 1;          % tasa de hospitalizacion (1/dia)  <- tasa mas rapida
    par.tau   = 1/14;       % tasa de recuperacion (1/dia)
    par.dH_hosp = par.dH;   % mortalidad WNV de hospitalizados (igual que dH)

    % ---------------------------------------------------------------
    % Parametros de CONTROL (mandos del modelo)
    % ---------------------------------------------------------------
    %   PiM : reclutamiento de mosquitos no infectados -> LARVICIDADO
    %   muM : mortalidad de mosquitos (1/muM = vida media) -> ADULTICIDADO
    %   c, q: proteccion personal  (b2 = b1*(1 - c*q))
    switch lower(escenario)
        case 'base'         % endemico: R0 ~ 1.46  (lento, decadas)
            par.PiM = 1e4;
            par.muM = 1/14;     % vida media del mosquito = 14 dias
        case 'control'      % libre de enfermedad: R0 < 1
            par.PiM = 3e3;
            par.muM = 1/14;
        case 'rapido'       % endemico alta transmision: R0 ~ 3.26 (anos)
            par.PiM = 5e4;
            par.muM = 1/14;
        otherwise
            error('Escenario desconocido: usa ''base'', ''control'' o ''rapido''.');
    end

    par.c = 0;              % fraccion de poblacion que cumple la proteccion
    par.q = 0;              % eficacia de la proteccion personal

    % Tasa de picadura efectiva sobre humanos (reescalado por proteccion).
    % Sin proteccion (c=q=0) => b2 = b1.
    par.b2 = par.b1 * (1 - par.c * par.q);
end
