function [results, extra] = gate0_single_pd(f)
% GATE0_SINGLE_PD Validate single-PD bandwidths (Gates 0A, 0B, 0C).
%
%   [results, extra] = GATE0_SINGLE_PD(f) evaluates single-PD 3-dB bandwidths
%   against Wu 2018 (Gate 0A: 32 / 40 GHz at -1V / -4V, including Lee 2016
%   C_pad = 4.35 fF from the stand-alone measurement), Fu 2023 (Gate 0B:
%   50 / 60 GHz into 50 / 25 Ohm), and Wei 2022 (Gate 0C: 50 GHz into 50 Ohm).
%   Also records bare (no-C_pad) Gate 0A bandwidths in extra.

    if nargin < 1 || isempty(f)
        f = linspace(0.1e9, 100e9, 1000).';
    end

    plat_wu  = platform_wu();
    plat_fu  = platform_fu();
    plat_wei = platform_wei();

    % Fields: gate, desc, pd, plat, Zload, Cpad_meas, target_GHz, tol_pct
    cases = {
        '0A_1',  'Wu -1V single PD (50 Ohm+Cpad)', param_wu_m1V(),  plat_wu,  50, 4.35e-15, 32.0, 5.0;
        '0A_4',  'Wu -4V single PD (50 Ohm+Cpad)', param_wu_m4V(),  plat_wu,  50, 4.35e-15, 40.0, 5.0;
        '0B_50', 'Fu -3V single PD (50 Ohm)',      param_fu_m3V(),  plat_fu,  50, 0.0,      50.0, 5.0;
        '0B_25', 'Fu -3V single PD (25 Ohm)',      param_fu_m3V(),  plat_fu,  25, 0.0,      60.0, 5.0;
        '0C',    'Wei -3V single PD (50 Ohm)',     param_wei_m3V(), plat_wei, 50, 0.0,      50.0, 5.0;
    };

    results = repmat(struct('gate', '', 'desc', '', 'target_GHz', 0, ...
        'f3dB_GHz', 0, 'f3dB_1GHz_GHz', 0, 'err_pct', 0, 'tol_pct', 0, ...
        'pass', false, 'out', []), size(cases, 1), 1);

    for k = 1:size(cases, 1)
        pd   = cases{k, 3};
        plat = cases{k, 4};
        zld  = cases{k, 5};
        cpad = cases{k, 6};
        tgt  = cases{k, 7};
        tol  = cases{k, 8};

        if cpad > 0
            % Stand-alone measurement in Lee 2016 (Fig. 5a, p. 3) has Cpad = 4.35 fF
            % across the 50 Ohm load port.
            [ip, Ypd] = pd_unit(f, pd);
            Y_ext = (1 / zld) + 1j * 2 * pi * f(:) * cpad;
            Iload = ip .* (1 / zld) ./ (Ypd + Y_ext);
            m = twpd_metrics(f, Iload, ip, 1, zld);
            out = struct('f', f(:), 'Iload', Iload, 'H', m.H, 'H_dB', m.H_dB, ...
                'H_1GHz_dB', m.H_1GHz_dB, 'f3dB', m.f3dB, 'f3dB_1GHz', m.f3dB_1GHz, ...
                'peak', m.peak, 'gd', m.gd, 'gdvar', m.gdvar, 'eta0', m.eta0, ...
                'PRF', m.PRF, 'PRF_dBm', m.PRF_dBm);
        else
            dsn = struct('N', 1, 'delta0', 0, 'delta', [], 'deltaOut', 0, ...
                'W', 2e-6, 'S', 40e-6, 'Wg', 50e-6, 'Zin', Inf, 'Zload', zld);
            out = twpd_solve(f, pd, plat, dsn);
        end

        f3_GHz   = out.f3dB / 1e9;
        f3_1_GHz = out.f3dB_1GHz / 1e9;
        err_pct  = 100 * (f3_GHz - tgt) / tgt;

        results(k).gate          = cases{k, 1};
        results(k).desc          = cases{k, 2};
        results(k).target_GHz    = tgt;
        results(k).f3dB_GHz      = f3_GHz;
        results(k).f3dB_1GHz_GHz = f3_1_GHz;
        results(k).err_pct       = err_pct;
        results(k).tol_pct       = tol;
        results(k).pass          = abs(err_pct) <= tol;
        results(k).out           = out;
    end

    % Bare (no-Cpad) Gate 0A values for reference
    dsn_bare = struct('N', 1, 'delta0', 0, 'delta', [], 'deltaOut', 0, ...
        'W', 2e-6, 'S', 40e-6, 'Wg', 50e-6, 'Zin', Inf, 'Zload', 50);
    o1_bare = twpd_solve(f, param_wu_m1V(), plat_wu, dsn_bare);
    o4_bare = twpd_solve(f, param_wu_m4V(), plat_wu, dsn_bare);
    extra = struct('wu1_bare_GHz', o1_bare.f3dB / 1e9, ...
                   'wu4_bare_GHz', o4_bare.f3dB / 1e9, ...
                   'wei_H50_dB',   interp1(f, results(5).out.H_dB, 50e9));
end
