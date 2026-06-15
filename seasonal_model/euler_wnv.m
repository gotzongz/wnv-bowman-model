function [t, Y] = euler_wnv(rhs, tspan, y0, h, par)
% EULER_WNV  Integrador de Euler explicito (hacia adelante) programado a mano.
%
%   [t, Y] = euler_wnv(rhs, tspan, y0, h, par)
%
% Entrada:
%   rhs   : handle a la funcion del lado derecho, f(t, y, par)
%   tspan : [t0 tf] intervalo de integracion (dias)
%   y0    : vector columna de condiciones iniciales
%   h     : paso de integracion (dias)
%   par   : estructura de parametros que se pasa a rhs
%
% Salida:
%   t : vector columna de tiempos (n+1 x 1)
%   Y : matriz de estados (n+1 x numel(y0)); cada fila es y(t_k)
%
% --------------------------------------------------------------------------
% METODO: Euler hacia adelante  ->  y(k+1) = y(k) + h * f(t(k), y(k))
%
% Por que el paso debe ser pequeno aqui:
%   El sistema tiene rigidez MODERADA por la disparidad de escalas
%   temporales: los mosquitos viven ~dias (muM ~ 1/14) y los humanos
%   ~decadas (muH ~ 1/25550). Ademas la tasa mas rapida es delta = 1/dia
%   (compartimento I). La region de estabilidad de Euler explicito exige
%   h * |lambda_max| < 2; con la tasa mas rapida ~1/dia, un paso h <= 0.01
%   garantiza estabilidad y buena precision con amplio margen.
%
%   Un paso demasiado grande produciria oscilaciones espurias o incluso
%   POBLACIONES NEGATIVAS (no fisicas). Al final se comprueba este punto.
% --------------------------------------------------------------------------

    t0 = tspan(1);
    tf = tspan(2);

    % Numero de pasos (se ajusta tf para que sea multiplo exacto de h).
    n = ceil((tf - t0) / h);

    y0 = y0(:);                 % asegurar vector columna
    m  = numel(y0);

    t = (t0 + (0:n)' * h);      % vector de tiempos
    Y = zeros(n+1, m);          % preasignacion de la solucion
    Y(1, :) = y0';

    % --- Bucle de integracion -------------------------------------------
    yk = y0;
    for k = 1:n
        f      = rhs(t(k), yk, par);   % evaluar el campo vectorial
        yk     = yk + h * f;           % paso de Euler explicito
        Y(k+1, :) = yk';
    end

    % --- Comprobacion de poblaciones negativas --------------------------
    minimo = min(Y(:));
    if minimo < -1e-6
        warning(['euler_wnv: aparecen poblaciones negativas (min = %.3g). ' ...
                 'El paso h = %.4g es demasiado grande: reducelo.'], minimo, h);
    end
end
