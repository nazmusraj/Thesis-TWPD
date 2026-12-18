function [Y, elems] = cpw_shunt(f, W, S, Wg, plat)
% CPW_SHUNT Per-unit-length shunt admittance of a GSG CPW on an SOI substrate.
%
%   [Y, elems] = CPW_SHUNT(f, W, S, Wg, plat) calculates the distributed shunt
%   admittance Y(w) [S/m] of a coplanar waveguide on SiO2 / conductive Si
%   using conformal mapping and partial capacitance (Wu et al., JLT 2018,
%   Eqs. 4-11; Yu & Bogaerts, JLT 2012, Eqs. 1-8 and Fig. 1(b)).
%
%   Plain-language physics:
%     1. Electric field lines between the center signal strip (width W) and
%        the two ground strips (width Wg, gap S) pass through three regions:
%        air (above and below), buried SiO2 (thickness h2), and the lossy
%        silicon handle wafer (total stack thickness h1, resistivity rho_sub).
%     2. Conformal mapping maps each layered region onto a parallel-plate
%        capacitor whose capacitance is proportional to K(k') / K(k), where
%        K is the complete elliptic integral of the first kind.
%     3. Because the Si substrate conducts (Gsub = 1/rho_sub * geometry),
%        low-frequency displacement current flows across the oxide capacitance
%        Cssub into Gsub || Csub; at high frequencies it shorts through Csub1
%        so the total substrate branch converges to Csub.
%     4. Sidewall capacitance between finite-thickness metal edges adds Cmetal.
%     5. Closed-form k'^2 and log-sinh formulas prevent cancellation when k -> 1.
%
%   Inputs:
%     f    - Frequency vector [Hz]
%     W    - Signal electrode width [m]
%     S    - Signal-to-ground gap [m]
%     Wg   - Ground electrode width [m]
%     plat - Platform struct in SI units (from platform_wu, etc.)
%
%   Outputs:
%     Y     - Shunt admittance per unit length [S/m] (Nf x 1)
%     elems - Struct of partial capacitances [F/m], Gsub [S/m], and ratios

    eps0 = 8.8541878128e-12;
    w = 2 * pi * f(:);

    xa = W / 2;
    xb = xa + S;
    xc = xb + Wg;

    % Air modulus k0 (Wu Eq. 7) and closed-form complementary k0'^2 = 1 - k0^2
    k02  = (xc / xb)^2 * (xb^2 - xa^2) / (xc^2 - xa^2);
    k0p2 = (xa / xb)^2 * (xc^2 - xb^2) / (xc^2 - xa^2);
    r0   = Kprime_over_K(k02, k0p2, log(k0p2));

    % Substrate modulus k1 (h1) and oxide modulus k2 (h2) (Wu Eq. 8)
    [k12, k1p2, log_k1p2] = finite_layer_moduli(xa, xb, xc, plat.h1);
    [k22, k2p2, log_k2p2] = finite_layer_moduli(xa, xb, xc, plat.h2);

    r1 = Kprime_over_K(k12, k1p2, log_k1p2);
    r2 = Kprime_over_K(k22, k2p2, log_k2p2);

    % Partial capacitances and substrate conductance (Wu Eqs. 4-6, 9-11)
    Cair   = 4 * eps0 * r0 - 2 * eps0 * r1;
    CSiO2  = 2 * eps0 * plat.eps_SiO2 * r2;
    Csub   = 2 * eps0 * plat.eps_Si * (r1 - r2);
    Gsub   = (2 / plat.rho_sub) * (r1 - r2);
    Cssub  = eps0 * plat.eps_SiO2 * W / plat.h2;
    Csub1  = (Csub^2) / (Csub + Cssub); % Exact form of Csub - Csub*Cssub/(Csub+Cssub)
    Cmetal = 2 * eps0 * plat.eps_SiO2 * plat.t / S;

    % Total shunt admittance (Wu Fig. 3(b)), DC-safe series branch
    Ysub_par = Gsub + 1j * w * Csub;
    Yssub    = 1j * w * Cssub;
    Y_branch = (Yssub .* Ysub_par) ./ (Yssub + Ysub_par);

    Y = 1j * w * (Cair + CSiO2 + Cmetal + Csub1) + Y_branch;

    if nargout > 1
        elems = struct( ...
            'Cair',   Cair, ...
            'CSiO2',  CSiO2, ...
            'Csub',   Csub, ...
            'Gsub',   Gsub, ...
            'Cssub',  Cssub, ...
            'Csub1',  Csub1, ...
            'Cmetal', Cmetal, ...
            'r0',     r0, ...
            'r1',     r1, ...
            'r2',     r2);
    end
end

function [k2, kp2, log_kp2] = finite_layer_moduli(xa, xb, xc, hi)
% Compute k_i^2, k_i'^2, and log(k_i'^2) safely for arbitrarily small hi.
% Uses sinh^2(u) - sinh^2(v) = sinh(u-v)*sinh(u+v) and logsinh to avoid overflow.
    a = pi * xa / (2 * hi);
    b = pi * xb / (2 * hi);
    c = pi * xc / (2 * hi);

    ls_a   = logsinh(a);
    ls_b   = logsinh(b);
    ls_c   = logsinh(c);
    ls_ba  = logsinh(b - a);
    ls_bpa = logsinh(b + a);
    ls_ca  = logsinh(c - a);
    ls_cpa = logsinh(c + a);
    ls_cb  = logsinh(c - b);
    ls_cpb = logsinh(c + b);

    log_k2  = 2 * ls_c - 2 * ls_b + ls_ba + ls_bpa - ls_ca - ls_cpa;
    log_kp2 = 2 * ls_a - 2 * ls_b + ls_cb + ls_cpb - ls_ca - ls_cpa;

    k2  = min(1, exp(log_k2));
    kp2 = min(1, exp(log_kp2));
end

function y = logsinh(x)
% Overflow-free log(sinh(x)) for x > 0.
    if x <= 1.0
        y = log(sinh(x));
    else
        y = x - log(2) + log1p(-exp(-2 * x));
    end
end

function ratio = Kprime_over_K(k2, kp2, log_kp2)
% Evaluate K(k') / K(k) where MATLAB ellipke(m) expects m = k^2.
% Uses asymptotic expansion K(m -> 1) ~ 0.5*ln(16/(1-m)) + 0.25*(1-m)*(0.5*ln(16/(1-m)) - 1).
    if kp2 < 1e-10
        Kp = ellipke(kp2);
        L  = 0.5 * (log(16) - log_kp2);
        K  = L + 0.25 * kp2 * (L - 1);
        ratio = Kp / K;
    elseif k2 < 1e-10
        K  = ellipke(k2);
        L  = 0.5 * (log(16) - log(k2));
        Kp = L + 0.25 * k2 * (L - 1);
        ratio = Kp / K;
    else
        ratio = ellipke(kp2) / ellipke(k2);
    end
end
