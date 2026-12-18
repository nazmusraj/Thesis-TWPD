function [results, extra] = gate2_fu(f)
% GATE2_FU Validate Fu et al. (JLT 2023) Gates 2A and 2B (50 Ohm terminated).
%
%   [results, extra] = GATE2_FU(f) checks N=4 and N=8 periodic (25 um) and
%   GA-optimized aperiodic TWPDs on imec iSiPP50G against Fu 2023 Fig. 3(c,d).
%   Note: Fu uses W=2, Wg=40, S=50 um, Zin=50 Ohm, and Delta_1 is the lead
%   from the 50 Ohm termination to PD1 (delta0 in our convention). Fu 2023
%   did not state delta0 for the periodic reference arrays; delta0=25 um is
%   evaluated here alongside delta0=0 and delta0=75 um in extra.

    if nargin < 1 || isempty(f)
        f = linspace(0.1e9, 100e9, 1000).';
    end

    pd   = param_fu_m3V();
    plat = platform_fu();

    cases = {
        '2A_per', 'Fu N=4 per 25um (delta0=25)',  4, 25e-6,  25e-6*ones(1,3),                41.0, 5.0;
        '2A_ga',  'Fu N=4 GA aper (delta0=390)', 4, 390e-6, [156 27 37]*1e-6,               56.0, 5.0;
        '2B_per', 'Fu N=8 per 25um (delta0=25)',  8, 25e-6,  25e-6*ones(1,7),                31.0, 5.0;
        '2B_ga',  'Fu N=8 GA aper (delta0=389)', 8, 389e-6, [234 61 32 26 25 33 25]*1e-6,   39.0, 5.0;
    };

    results = repmat(struct('gate', '', 'desc', '', 'target_GHz', 0, ...
        'f3dB_GHz', 0, 'f3dB_1GHz_GHz', 0, 'err_pct', 0, 'tol_pct', 0, ...
        'pass', false, 'out', []), size(cases, 1), 1);

    for k = 1:size(cases, 1)
        dsn = struct( ...
            'N',        cases{k, 3}, ...
            'delta0',   cases{k, 4}, ...
            'delta',    cases{k, 5}, ...
            'deltaOut', 0, ...
            'W',        2e-6, ...
            'S',        50e-6, ...
            'Wg',       40e-6, ...
            'Zin',      50, ...
            'Zload',    50);

        out = twpd_solve(f, pd, plat, dsn);
        tgt = cases{k, 6};
        tol = cases{k, 7};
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

    % Evaluate periodic baselines with delta0 = 0 and delta0 = 75 um
    dsn4_0  = struct('N', 4, 'delta0', 0,     'delta', 25e-6*ones(1,3), ...
        'W', 2e-6, 'S', 50e-6, 'Wg', 40e-6, 'Zin', 50, 'Zload', 50);
    dsn8_0  = struct('N', 8, 'delta0', 0,     'delta', 25e-6*ones(1,7), ...
        'W', 2e-6, 'S', 50e-6, 'Wg', 40e-6, 'Zin', 50, 'Zload', 50);
    dsn8_75 = struct('N', 8, 'delta0', 75e-6, 'delta', 25e-6*ones(1,7), ...
        'W', 2e-6, 'S', 50e-6, 'Wg', 40e-6, 'Zin', 50, 'Zload', 50);

    out4_0  = twpd_solve(f, pd, plat, dsn4_0);
    out8_0  = twpd_solve(f, pd, plat, dsn8_0);
    out8_75 = twpd_solve(f, pd, plat, dsn8_75);
    extra = struct('N4_per_d0_zero_GHz', out4_0.f3dB / 1e9, ...
                   'N8_per_d0_zero_GHz', out8_0.f3dB / 1e9, ...
                   'N8_per_d0_75_GHz',   out8_75.f3dB / 1e9);
end
