function L = mohan_spiral_L(n, din, dout)
% MOHAN_SPIRAL_L Planar square spiral inductance via Mohan's current-sheet formula.
%
%   L = MOHAN_SPIRAL_L(n, din, dout) estimates the DC/low-frequency inductance
%   [H] of an n-turn square planar spiral inductor from its inner diameter
%   din [m] and outer diameter dout [m] (Mohan et al., IEEE JSSC 1999,
%   current-sheet approximation).
%
%   Plain-language physics:
%     A planar square spiral stores magnetic energy in the self- and mutual-
%     inductance of its concentric loops. Mohan's current-sheet formula
%     replaces the discrete turns by uniform current sheets of average
%     diameter d_avg = (dout + din)/2 and fill ratio rho = (dout - din)/(dout + din):
%       L = mu0 * n^2 * d_avg * c1/2 * [ ln(c2/rho) + c3*rho + c4*rho^2 ]
%     with square-spiral coefficients c = [1.27, 2.07, 0.18, 0.13].
%
%   Inputs:
%     n    - Number of turns [-]
%     din  - Inner loop width [m]
%     dout - Outer loop width [m]
%
%   Output:
%     L    - Inductance [H]

    assert(dout > din && din > 0 && n > 0, 'mohan_spiral_L:InvalidGeometry', ...
        'Require dout > din > 0 and n > 0.');

    mu0 = 4 * pi * 1e-7;
    c1 = 1.27;
    c2 = 2.07;
    c3 = 0.18;
    c4 = 0.13;

    d_avg = 0.5 * (dout + din);
    rho   = (dout - din) / (dout + din);

    L = mu0 * (n^2) * d_avg * (c1 / 2) * (log(c2 / rho) + c3 * rho + c4 * rho^2);
end
