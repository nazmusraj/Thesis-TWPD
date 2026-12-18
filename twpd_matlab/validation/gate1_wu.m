function [results, gateX] = gate1_wu(f)
% GATE1_WU Validate Wu et al. (JLT 2018) Gates 1A-1H and Gate X (+6 dB power).
%
%   [results, gateX] = GATE1_WU(f) checks N=4,5,6 periodic and aperiodic
%   silicon TWPDs on the IME platform against Wu 2018 Fig. 7 and Table I.
%   Tolerance: +/-5% on f3dB; Gate X: +6 dB +/- 0.5 dB low-frequency RF power.

    if nargin < 1 || isempty(f)
        f = linspace(0.1e9, 100e9, 1000).';
    end

    pd1  = param_wu_m1V();
    pd4  = param_wu_m4V();
    plat = platform_wu();

    base_dsn = struct('N', 4, 'delta0', 0, 'delta', [25 25 25]*1e-6, ...
        'deltaOut', 0, 'W', 2e-6, 'S', 40e-6, 'Wg', 50e-6, ...
        'Zin', Inf, 'Zload', 50, 'd_opt', zeros(1, 4));

    cases = {
        '1A',    'Wu N=4 per 25um, open, -1V',     pd1, 4, [25 25 25]*1e-6,      Inf, zeros(1,4),     19.4, 5.0;
        '1B',    'Wu N=4 per 25um, 50 Ohm, -1V',   pd1, 4, [25 25 25]*1e-6,      50,  zeros(1,4),     26.5, 5.0;
        '1C',    'Wu N=4 aper 25/50/400, open',    pd1, 4, [25 50 400]*1e-6,     Inf, zeros(1,4),     25.7, 5.0;
        '1D',    'Wu N=4 rev 400/50/25, open',     pd1, 4, [400 50 25]*1e-6,     Inf, zeros(1,4),     18.4, 5.0;
        '1E',    'Wu N=4 aper 25/50/400, -4V',     pd4, 4, [25 50 400]*1e-6,     Inf, zeros(1,4),     32.3, 5.0;
        '1F',    'Wu N=4 aper + opt delay',        pd1, 4, [25 50 400]*1e-6,     Inf, [0 25 50 400]*1e-6, 26.2, 5.0;
        '1G_5o', 'Wu N=5 per 25um, open',          pd1, 5, 25e-6*ones(1,4),      Inf, zeros(1,5),     17.0, 5.0;
        '1G_6o', 'Wu N=6 per 25um, open',          pd1, 6, 25e-6*ones(1,5),      Inf, zeros(1,6),     15.2, 5.0;
        '1G_5t', 'Wu N=5 per 25um, 50 Ohm',        pd1, 5, 25e-6*ones(1,4),      50,  zeros(1,5),     24.3, 5.0;
        '1G_6t', 'Wu N=6 per 25um, 50 Ohm',        pd1, 6, 25e-6*ones(1,5),      50,  zeros(1,6),     22.4, 5.0;
        '1H_5',  'Wu N=5 aper 25/35/50/375, open', pd1, 5, [25 35 50 375]*1e-6,  Inf, zeros(1,5),     22.3, 5.0;
        '1H_6',  'Wu N=6 aper 25/30/35/50/400',    pd1, 6, [25 30 35 50 400]*1e-6, Inf, zeros(1,6),   19.8, 5.0;
    };

    results = repmat(struct('gate', '', 'desc', '', 'target_GHz', 0, ...
        'f3dB_GHz', 0, 'f3dB_1GHz_GHz', 0, 'err_pct', 0, 'tol_pct', 0, ...
        'pass', false, 'out', []), size(cases, 1), 1);

    for k = 1:size(cases, 1)
        dsn       = base_dsn;
        pd        = cases{k, 3};
        dsn.N     = cases{k, 4};
        dsn.delta = cases{k, 5};
        dsn.Zin   = cases{k, 6};
        dsn.d_opt = cases{k, 7};
        tgt       = cases{k, 8};
        tol       = cases{k, 9};

        out = twpd_solve(f, pd, plat, dsn);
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

    % Gate X: low-frequency RF power advantage of open (1C or 1A) vs 50 Ohm (1B)
    out_open = results(3).out; % 1C
    out_50   = results(2).out; % 1B
    prf_open_1G = interp1(f, out_open.PRF_dBm, 1e9, 'linear');
    prf_50_1G   = interp1(f, out_50.PRF_dBm,   1e9, 'linear');
    delta_dB_1G = prf_open_1G - prf_50_1G;
    delta_dB_DC = out_open.PRF_dBm(1) - out_50.PRF_dBm(1);

    gateX = struct( ...
        'gate',         'X', ...
        'desc',         'Open vs 50 Ohm low-freq RF power', ...
        'target_dB',    6.0, ...
        'delta_dB_1GHz', delta_dB_1G, ...
        'delta_dB_fmin', delta_dB_DC, ...
        'tol_dB',       0.5, ...
        'pass',         abs(delta_dB_1G - 6.0) <= 0.5 && abs(delta_dB_DC - 6.0) <= 0.5);
end
