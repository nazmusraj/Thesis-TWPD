function [M, details] = inductor_M(f, Lind, Qind, Cp)
% INDUCTOR_M Forward transfer matrix (inverse ABCD) of an output peaking inductor.
%
%   [M, details] = INDUCTOR_M(f, Lind, Qind, Cp) models an on-chip spiral
%   peaking inductor as a lumped symmetric pi-network: series Zs = R_L + j*w*L
%   with R_L = w*L/Qind, flanked by shunt parasitic capacitances Cp/2 on each
%   side, and returns M = inv(ABCD) as a 2 x 2 x Nf array.
%
%   Plain-language physics:
%     At high frequencies, the combined capacitance of the PD array and CPW
%     shorts the photocurrent before it reaches the 50 Ohm load. Adding a
%     small series inductor Lind before the load creates an LC resonance that
%     boosts high-frequency current transfer (inductive peaking, Wei 2022).
%     Real on-chip spirals also have finite quality factor Qind (metal loss)
%     and winding-to-substrate capacitance Cp. When Lind <= 0, M is identity.
%
%   Inputs (SI):
%     f    - Frequency vector [Hz]
%     Lind - Inductance [H] (0 disables inductor)
%     Qind - Quality factor at each frequency [-] (default 15; Inf lossless)
%     Cp   - Total shunt parasitic capacitance [F] (default 5e-15; split Cp/2)
%
%   Outputs:
%     M       - 2 x 2 x Nf inverse ABCD matrix
%     details - Struct with Zs, Yp, and spiral inductance helper check

    if nargin < 3 || isempty(Qind)
        Qind = 15;
    end
    if nargin < 4 || isempty(Cp)
        Cp = 5e-15;
    end

    w  = 2 * pi * f(:);
    Nf = numel(w);
    M  = zeros(2, 2, Nf);

    if Lind <= 0
        M(1, 1, :) = 1;
        M(2, 2, :) = 1;
        if nargout > 1
            details = struct('Zs', zeros(Nf, 1), 'Yp', zeros(Nf, 1));
        end
        return;
    end

    if isinf(Qind)
        RL = zeros(Nf, 1);
    else
        RL = (w * Lind) / Qind;
    end

    Zs = RL + 1j * w * Lind;
    Yp = 1j * w * (Cp / 2);

    % Symmetric pi-network ABCD:
    %   A = D = 1 + Yp*Zs,  B = Zs,  C = Yp*(2 + Yp*Zs),  det(ABCD) = 1.
    % Exact inverse M = [D, -B; -C, A]:
    A = 1 + Yp .* Zs;
    B = Zs;
    C = Yp .* (2 + Yp .* Zs);

    M(1, 1, :) = A;
    M(1, 2, :) = -B;
    M(2, 1, :) = -C;
    M(2, 2, :) = A;

    if nargout > 1
        details = struct('Zs', Zs, 'Yp', Yp, 'RL', RL);
    end
end
