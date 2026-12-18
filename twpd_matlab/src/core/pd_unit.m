function [i_prime, Y_PD, i_PD] = pd_unit(f, pd)
% PD_UNIT Small-signal Norton equivalent model of a single Ge/Si waveguide PD.
%
%   [i_prime, Y_PD, i_PD] = PD_UNIT(f, pd) evaluates the frequency-dependent
%   Norton equivalent current source i_prime(w) and shunt admittance Y_PD(w)
%   of a Ge/Si PIN photodiode (Wu et al., JLT 2018, Eqs. 1-3; originally from
%   Lee, Cho, and Choi, IEEE PTL 2016).
%
%   Plain-language physics:
%     1. Total photocurrent i_PD(w) has two parts: a fast drift current
%        (A_fast, tau_fast) from carriers swept across the depleted Ge region,
%        and a slower diffusion current (A_slow, tau_slow) from carriers
%        created in low-field regions. Each acts as a single-pole low-pass
%        filter.
%     2. The internal junction impedance Zj = Rj || (1 / j*w*Cj) is loaded by
%        the P+-Si series resistance Rs, the contact-via capacitance Ccc, and
%        the metal interconnect impedance Zint = Rint + j*w*Lint.
%     3. Using Norton's theorem (current divider from Zj through Rs, then
%        splitting between Zint and Ccc), the PD reduces to a single current
%        source i_prime in parallel with an admittance Y_PD across the CPW.
%        Written in admittance form below so f = 0 Hz is nonsingular.
%
%   Inputs:
%     f  - Frequency vector [Hz] (column vector; scalar or row also accepted)
%     pd - Parameter struct in SI units (from param_wu_m1V, etc.)
%
%   Outputs (all Nf x 1 column vectors, SI):
%     i_prime - Norton equivalent photocurrent injected into CPW [A]
%     Y_PD    - Norton equivalent shunt admittance [S]
%     i_PD    - Internal junction photocurrent before parasitics [A]

    w = 2 * pi * f(:);

    % Wu Eq. (2): sum of slow diffusion and fast drift single-pole responses
    i_PD = pd.Pin_each * pd.r * ( ...
        pd.A_slow ./ (1 + 1j * w * pd.tau_slow) + ...
        pd.A_fast ./ (1 + 1j * w * pd.tau_fast) );

    % Junction impedance Zj = (1/Rj + j*w*Cj)^(-1), written safely for DC
    Zj = pd.Rj ./ (1 + 1j * w * pd.Cj * pd.Rj);

    % Electrode interconnect series impedance and contact-via admittance
    Zint = pd.Rint + 1j * w * pd.Lint;
    Ycc  = 1j * w * pd.Ccc;

    % Admittance-form denominator equivalent to Wu Eqs. (1) and (3):
    %   denom = (Zj + Rs) * (1 + Ycc * Zint) + Zint
    % Check: i_prime / i_PD = Zj / ((Zj + Rs) * (1 + Ycc * Zint) + Zint)
    %        Y_PD = (1 + Ycc * (Zj + Rs)) / denom
    denom = (Zj + pd.Rs) .* (1 + Ycc .* Zint) + Zint;

    i_prime = i_PD .* Zj ./ denom;
    Y_PD    = (1 + Ycc .* (Zj + pd.Rs)) ./ denom;
end
