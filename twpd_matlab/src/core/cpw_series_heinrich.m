function [Z, R, L, details] = cpw_series_heinrich(f, W, S, Wg, t, kappa)
% CPW_SERIES_HEINRICH Frequency-dependent series impedance Z = R(f) + jwL(f) of a CPW.
%
%   [Z, R, L, details] = CPW_SERIES_HEINRICH(f, W, S, Wg, t, kappa) computes
%   the per-unit-length series resistance R(f) [Ohm/m] and inductance L(f)
%   [H/m] from DC through millimeter-wave frequencies using Heinrich's
%   closed-form quasi-TEM model (W. Heinrich, IEEE Trans. MTT, Vol. 41,
%   No. 1, pp. 45-52, Jan. 1993, Eqs. 1, 3, 5-11, 13-22).
%
%   Plain-language physics:
%     1. At DC (f -> 0), current is uniform across the center strip (width W)
%        and ground strips (width Wg), giving R_DC = (1/(kappa*t))*(1/W + 1/(2*Wg))
%        and magnetostatic DC inductance L_DC0.
%     2. As frequency increases into the intermediate 2D current-crowding
%        regime, current migrates toward the strip edges, causing R and L to
%        follow smooth power laws between transition frequencies (w_c1/2, w_g1/2,
%        w_L0/1/2) with C1-continuous smoothing polynomials.
%     3. In the skin-effect regime (skin depth delta << t), current flows in
%        a shallow surface layer so R ~ sqrt(f) and L approaches the ideal-
%        conductor external inductance L_e_inf plus internal inductance L_i ~ 1/sqrt(f).
%
%   Inputs (all SI):
%     f     - Frequency vector [Hz]
%     W     - Signal strip width [m]
%     S     - Signal-to-ground gap [m]
%     Wg    - Ground strip width [m]
%     t     - Metal thickness [m]
%     kappa - Metal conductivity [S/m]
%
%   Outputs (Nf x 1 column vectors, SI):
%     Z, R, L - Series impedance [Ohm/m], resistance [Ohm/m], inductance [H/m]
%     details - Struct with transition frequencies, F0, Le_inf, LDC0, FLc, FLg

    % Heinrich Eq. (13) validity guards
    assert(Wg > W, 'cpw_series_heinrich:InvalidGeometry', ...
        'Heinrich validity requires Wg > W (got Wg=%.3e, W=%.3e).', Wg, W);
    assert(t < 4.5 * W, 'cpw_series_heinrich:InvalidGeometry', ...
        'Heinrich validity requires t < 4.5*W (got t=%.3e, W=%.3e).', t, W);

    mu0 = 4 * pi * 1e-7;
    w   = W;
    s   = S;
    wg  = Wg;
    a   = w / 2;
    b   = w / 2 + s;
    tH  = t / 2;
    w_rad = 2 * pi * f(:);

    % --- Appendix A.1: Moduli k0, k1, k2 (Eq. 14) ---
    k0 = w / (w + 2 * s);
    k1 = k0 * sqrt((1 - ((w + 2 * s) / (w + 2 * s + 2 * wg))^2) / ...
                   (1 - (w / (w + 2 * s + 2 * wg))^2));
    k2 = k0 * sqrt((1 - ((w + 2 * s) / (4 * w + 2 * s))^2) / ...
                   (1 - (w / (4 * w + 2 * s))^2));

    % Closed-form complementary squared moduli to avoid 1 - k^2 cancellation
    k0p2 = 4 * s * (w + s) / (w + 2 * s)^2;
    [K0p, E0p] = ellipke(k0p2);

    K1  = ellipke(k1^2);
    K1p = ellipke(1 - k1^2);
    K2  = ellipke(k2^2);
    K2p = ellipke(1 - k2^2);

    % --- Appendix A.2: Coefficients pc0 .. pc6 (Eq. 16) ---
    pc0 = (b / (2 * a)) / (K0p^2);
    pc1 = 1 + log(8 * pi * a / (a + b)) + (a / (a + b)) * log(b / a);
    pc2 = pc1 - 2 * (a / b) * (K0p^2);
    pc3 = (2 * b^2 / (a * (b + a))) * (E0p / K0p);
    pc4 = ((b - a) / (b + a)) * (log(8 * pi * a / (a + b)) + a / b);
    pc5 = ((b - a) / (b + a)) * log(3);
    pc6 = ((b - a) / (b + a)) * log(24 * pi * b * (a + b) / (b - a)^2) - ...
          (b / (b + a)) * log(b / a);

    % --- Section II & III: F(t') and external inductance Le_inf (Eqs. 1, 3) ---
    K1_over_K1p = K1 / K1p;
    K2_over_K2p = K2 / K2p;

    F0 = eval_F(tH, s, K1_over_K1p, pc0, pc1, pc2);
    Le_inf = mu0 / (4 * F0);

    % --- Appendix A.3: FL^(c) and FL^(g) (Eqs. 17, 18) ---
    if tH <= s / 2
        u = tH / s;
        ln2u = log(2 * u);
        FLc = (pc0 / s) * ( ...
            (1 / (a + b)) * (pi * b + b * log(8 * pi * a / (a + b)) - ...
                (b - a) * log((b - a) / (b + a)) - b * ln2u) + ...
            u * (pc1 * pc3 - pc2 - (b / a) * pc4 + pc5 + ...
                (pc2 - pc3 + b / a - 1 - pc5) * ln2u) + ...
            u^2 * (pc3 * (1 - 1.5 * pc1) + 1.5 * pc1 - 2 * pc2 + 1 + ...
                1.5 * (b / a) * pc4 - (b / a) * ((b - a) / (b + a)) + ...
                (2 * pc2 + pc1 * (pc3 - 1) - (b / a) * pc4) * ln2u) );

        FLg = (pc0 / s) * ( ...
            (1 / (a + b)) * (pi * a + a * log(8 * pi * b / (b - a)) + ...
                b * log((b - a) / (b + a)) - a * ln2u) + ...
            u * ((a / b) * pc1 * pc3 + (1 - a / b) * pc1 - pc2 - pc4 - pc5 + ...
                (-(a / b) * pc3 + pc2 + a / b - 1 + pc5) * ln2u) + ...
            u^2 * ((a / b) * pc3 * (1 - 1.5 * pc1) + 1.5 * (a / b) * pc1 - ...
                2 * pc2 + 2 - a / b + 1.5 * pc4 - (b - a) / (b + a) + ...
                (2 * pc2 + (a / b) * pc1 * (pc3 - 1) - pc4) * ln2u) );
    else
        FLc = 1 / (2 * s) + tH / s^2 + (pc0 / s) * ( ...
            pi * b / (a + b) + 0.5 * pc6 + ...
            (1 / 8) * (-pc1 + pc3 * (pc1 + 2) - (b / a) * pc4 - ...
                2 * (a^2 + b^2) / (a * (a + b))) );

        FLg = 1 / (2 * s) + tH / s^2 + (pc0 / s) * ( ...
            pi * a / (a + b) - 0.5 * pc6 + ...
            (1 / 8) * (-(a / b) * pc1 + (a / b) * pc3 * (pc1 + 2) - pc4 - ...
                2 * (a^2 + b^2) / (b * (a + b))) );
    end

    % --- Section IV & Appendix A.5: Line Resistance R = Rc + Rg (Eqs. 5-8, 21) ---
    wc1 = sqrt(2) * 4 / (mu0 * kappa * t * w);
    wc2 = (8 / (mu0 * kappa)) * ((w + t) / (w * t))^2;
    wg1 = 2 / (mu0 * kappa * t * wg);
    wg2 = (2 / (mu0 * kappa)) * ((2 * wg + t) / (wg * t))^2;

    Rc0 = 1 / (kappa * w * t);
    Rc1 = sqrt(wc2 * mu0 / (2 * kappa)) * (FLc / (4 * F0^2));
    Rg0 = 1 / (2 * kappa * wg * t);
    Rg1 = sqrt(wg2 * mu0 / (2 * kappa)) * (FLg / (4 * F0^2));

    nu_c = log(Rc0 / Rc1) / log(wc1 / wc2);
    nu_g = log(Rg0 / Rg1) / log(wg1 / wg2);

    gamma_c = (wc1 / wc2)^2;
    gamma_g = (wg1 / wg2)^2;

    [ac1, ac2, ac3, ac4] = resistance_smoothing(nu_c, gamma_c);
    [ag1, ag2, ag3, ag4] = resistance_smoothing(nu_g, gamma_g);

    Rc = eval_R_piecewise(w_rad, wc1, wc2, Rc0, Rc1, nu_c, ...
                          ac1, ac2, ac3, ac4, FLc, F0, mu0, kappa);
    Rg = eval_R_piecewise(w_rad, wg1, wg2, Rg0, Rg1, nu_g, ...
                          ag1, ag2, ag3, ag4, FLg, F0, mu0, kappa);
    R = Rc + Rg;

    % --- Section V & Appendix A.4, A.6: Line Inductance L (Eqs. 9-11, 19-20, 22) ---
    LDC0 = eval_LDC(w, wg, s, t, mu0);
    F1   = F0 + K2_over_K2p - K1_over_K1p;
    Lz1  = eval_LDC(w, 1.5 * w, s, t, mu0) - (mu0 / 4) / F1;

    wL0 = 4 / (mu0 * kappa * t * wg);
    wL1 = 4 / (mu0 * kappa * t * w);
    wL2 = 18 / (mu0 * kappa * t^2);

    Lz2 = sqrt(mu0 / (2 * wL2 * kappa)) * ((FLc + FLg) / (4 * F0^2));

    nu_z1 = log((LDC0 - Le_inf) / Lz1) / log(wL0 / wL1);
    nu_z2 = log(Lz1 / Lz2) / log(wL1 / wL2);

    eta1 = (w / wg)^4 * (nu_z1 / (4 - nu_z1));
    eta2 = (w / wg)^2 * (nu_z1 / (4 - nu_z1));
    eta3 = (2 * t / (9 * w))^3 * ((nu_z2 + 0.5) / (nu_z2 + 2.5));
    eta4 = (2 * t / (9 * w)) * ((nu_z2 + 0.5) / (nu_z2 + 2.5));

    a3L = ((nu_z2 - nu_z1) * (1 + eta1) * (1 - eta4) + 4 * eta2 + eta4 * (1 - 3 * eta1)) / ...
          ((nu_z1 - nu_z2) * (1 + eta1) * (1 - eta3) + 4 - eta3 * (1 - 3 * eta1));
    a2L = (1 / (1 + eta1)) * (a3L * (1 - eta3) - eta2 - eta4);
    a4L = -4.5 * (w / t) * (eta4 + a3L * eta3);
    a5L = (2 * t / (9 * w))^2 * a3L + a4L;
    a1L = (nu_z1 / (4 - nu_z1)) + eta2 * a2L;
    a0L = (1 - Le_inf / LDC0) * (a1L + (w / wg)^2 * a2L);

    L = zeros(size(w_rad));
    m1 = w_rad <= wL0;
    m2 = (w_rad > wL0) & (w_rad <= wL1);
    m3 = (w_rad > wL1) & (w_rad <= wL2);
    m4 = w_rad > wL2;

    if any(m1)
        L(m1) = LDC0 * (1 + a0L * (w_rad(m1) / wL0).^2);
    end
    if any(m2)
        L(m2) = Le_inf + Lz1 * (w_rad(m2) / wL1).^nu_z1 .* ...
            (1 + a1L * (wL0 ./ w_rad(m2)).^2 + a2L * (w_rad(m2) / wL1).^2);
    end
    if any(m3)
        % Note: (w / wL2) is first power in Heinrich Eq. (9)
        L(m3) = Le_inf + Lz2 * (w_rad(m3) / wL2).^nu_z2 .* ...
            (1 + a3L * (wL1 ./ w_rad(m3)).^2 + a4L * (w_rad(m3) / wL2));
    end
    if any(m4)
        % Note: (wL2 / w) is first power and uses a5L in Heinrich Eq. (9)
        L(m4) = Le_inf + sqrt(mu0 ./ (2 * w_rad(m4) * kappa)) * ...
            ((FLc + FLg) / (4 * F0^2)) .* (1 + a5L * (wL2 ./ w_rad(m4)));
    end

    Z = R + 1j * w_rad .* L;

    if nargout > 3
        details = struct( ...
            'Rc', Rc, 'Rg', Rg, 'F0', F0, 'Le_inf', Le_inf, ...
            'LDC0', LDC0, 'Lz1', Lz1, 'Lz2', Lz2, ...
            'FLc', FLc, 'FLg', FLg, ...
            'wc1', wc1, 'wc2', wc2, 'wg1', wg1, 'wg2', wg2, ...
            'wL0', wL0, 'wL1', wL1, 'wL2', wL2);
    end
end

function Fval = eval_F(tp, s, K1_over_K1p, pc0, pc1, pc2)
% Heinrich Eq. (1)
    if tp <= s / 2
        u = tp / s;
        ln2u = log(2 * u);
        Fval = K1_over_K1p + pc0 * (u * (pc1 - ln2u) + ...
               u^2 * (1 - 1.5 * pc2 + pc2 * ln2u));
    else
        Fval = K1_over_K1p + (pc0 / 8) * (pc2 + 2) + tp / s;
    end
end

function [a1, a2, a3, a4] = resistance_smoothing(nu, gam)
% Heinrich Eq. (21)
    t_term = 0.25 * (0.5 - nu) * (4 - nu * (1 - gam^2));
    a4 = (gam * nu + t_term) / (4 - nu - t_term);
    a3 = 0.25 * (0.5 - nu) * (1 + a4);
    a2 = (a4 - a3) / gam;
    a1 = a2 + gam * a3;
end

function Rcomp = eval_R_piecewise(w_rad, w1, w2, R0, R1, nu, a1, a2, a3, a4, FL, F0, mu0, kappa)
% Heinrich Eqs. (6) and (7)
    Rcomp = zeros(size(w_rad));
    m1 = w_rad <= w1;
    m2 = (w_rad > w1) & (w_rad <= w2);
    m3 = w_rad > w2;

    if any(m1)
        Rcomp(m1) = R0 * (1 + a1 * (w_rad(m1) / w1).^2);
    end
    if any(m2)
        Rcomp(m2) = R1 * (w_rad(m2) / w2).^nu .* ...
            (1 + a2 * (w1 ./ w_rad(m2)).^2 + a3 * (w_rad(m2) / w2).^2);
    end
    if any(m3)
        Rcomp(m3) = sqrt(w_rad(m3) * mu0 / (2 * kappa)) * (FL / (4 * F0^2)) .* ...
            (1 + a4 * (w2 ./ w_rad(m3)).^2);
    end
end

function LDC = eval_LDC(w1, w2, s, t, mu0)
% Heinrich Eqs. (19) and (20)
    term1 = (4 / w1^2) * gL(w1, t);
    term2 = (1 / w2^2) * (gL(w1 + 2 * w2 + 2 * s, t) + gL(w1 + 2 * s, t) + ...
                          2 * gL(w2, t) - 2 * gL(w1 + w2 + 2 * s, t));
    term3 = -(4 / (w1 * w2)) * (gL(w1 + w2 + s, t) - gL(w1 + s, t) + ...
                                gL(s, t) - gL(w2 + s, t));
    LDC = (mu0 / (8 * pi)) * (term1 + term2 + term3);
end

function val = gL(x, t)
% Heinrich Eq. (20)
    val = ((1 / 12) * t^2 - 0.5 * x^2) * log(1 + (x / t)^2) + ...
          (1 / 12) * (x^4 / t^2) * log(1 + (t / x)^2) - ...
          (2 / 3) * x * t * (atan(x / t) + (x / t)^2 * atan(t / x));
end
