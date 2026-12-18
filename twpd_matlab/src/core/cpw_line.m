function [gamma, Zc, details] = cpw_line(f, W, S, Wg, plat)
% CPW_LINE Distributed propagation constant and characteristic impedance of CPW.
%
%   [gamma, Zc, details] = CPW_LINE(f, W, S, Wg, plat) combines the shunt
%   admittance Y(f) from cpw_shunt and the series impedance Z(f) from
%   cpw_series_heinrich to compute the complex propagation constant gamma
%   and characteristic impedance Zc via Telegrapher's equations.
%
%   Plain-language physics:
%     On a uniform transmission line, waves propagate as exp(-gamma * z)
%     with gamma = alpha + j*beta = sqrt(Z*Y), where alpha is attenuation
%     [Np/m] and beta = w * n_eff / c0 is the phase constant. The ratio of
%     traveling voltage to current is Zc = sqrt(Z/Y). The square-root branch
%     is enforced so Re(gamma) >= 0 (passive decay) and Re(Zc) > 0 (positive
%     real impedance).
%
%   Inputs (all SI):
%     f    - Frequency vector [Hz]
%     W    - Signal strip width [m]
%     S    - Signal-to-ground gap [m]
%     Wg   - Ground strip width [m]
%     plat - Platform struct in SI units
%
%   Outputs (Nf x 1 column vectors, SI):
%     gamma   - Complex propagation constant [1/m] (Re >= 0)
%     Zc      - Complex characteristic impedance [Ohm] (Re > 0)
%     details - Struct with Z, Y, R, L, alpha, beta, eps_eff, elems, series

    c0 = 299792458;
    w  = 2 * pi * f(:);

    [Y, elems] = cpw_shunt(f, W, S, Wg, plat);
    [Z, R, L, sdet] = cpw_series_heinrich(f, W, S, Wg, plat.t, plat.kappa);

    gamma = sqrt(Z .* Y);
    Zc    = sqrt(Z ./ Y);

    % Enforce passive wave branch: Re(gamma) >= 0, Re(Zc) > 0
    neg_g = real(gamma) < 0;
    gamma(neg_g) = -gamma(neg_g);

    neg_z = real(Zc) < 0;
    Zc(neg_z) = -Zc(neg_z);

    if nargout > 2
        alpha   = real(gamma);
        beta    = imag(gamma);
        eps_eff = (beta .* c0 ./ w).^2;
        eps_eff(w == 0) = NaN;

        details = struct( ...
            'Z',       Z, ...
            'Y',       Y, ...
            'R',       R, ...
            'L',       L, ...
            'alpha',   alpha, ...
            'beta',    beta, ...
            'eps_eff', eps_eff, ...
            'elems',   elems, ...
            'series',  sdet);
    end
end
