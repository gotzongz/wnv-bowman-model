function R0 = calc_R0(par)
% CALC_R0  Numero reproductivo basico del modelo WNV de Bowman et al. (2005).
%
%   R0 = calc_R0(par)
%
% Formula (obtenida por el metodo de la matriz de proxima generacion en el
% articulo):
%
%            sqrt( b1^2 * beta1 * beta2 * muB * PiM
%   R0 =     ----------------------------------------------- )
%                 muM^2 * (muB + dB) * PiB
%
% Interpretacion del umbral:
%   R0 < 1  -> el equilibrio LIBRE DE ENFERMEDAD (DFE) es estable; los
%              infectados tienden a 0 (erradicacion).
%   R0 > 1  -> el DFE es inestable y aparece un equilibrio ENDEMICO con
%              infectados positivos.
%
% Solo intervienen parametros del ciclo mosquito-ave, porque los humanos
% son hospedadores "sin salida" y no realimentan la transmision.

    num = par.b1^2 * par.beta1 * par.beta2 * par.muB * par.PiM;
    den = par.muM^2 * (par.muB + par.dB) * par.PiB;

    R0 = sqrt(num / den);
end
