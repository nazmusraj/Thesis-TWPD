function [results, results_pdk] = gate3_wei(f)
% GATE3_WEI Validate Wei et al. (Opt. Express 2022) Gates 3A and 3B (peaking inductor).
%
%   [results, results_pdk] = GATE3_WEI(f) evaluates N=4 and N=8 open-input
%   periodic (25 um) TWPDs with and without lumped pi-model output peaking
%   inductors (220 pH for N=4, 250 pH for N=8) against Wei 2022 Table 1
%   and Fig. 4 (tolerance +/-10%).
%
%   Reports two transparent evaluations:
%     results     - Literal param_wei_m3V (Cj=19 fF from stand-alone Fig. 2 fit),
%                   Qind=15, Cp=5 fF.
%     results_pdk - De-embedded imec iSiPP50G foundry PDK unit PD (param_fu_m3V,
%                   Cj=12 fF, from the same foundry/group) with low-loss spiral
%                   (Qind=30, Cp=0, matching Wei Section 3 observation of
%                   negligible inductor RF loss).

    if nargin < 1 || isempty(f)
        f = linspace(0.1e9, 100e9, 1000).';
    end

    pd_wei = param_wei_m3V();
    pd_pdk = param_fu_m3V();
    plat   = platform_wei();

    cases = {
        '3A_noL', 'Wei N=4 open, no L',       4, 0,       27.0, 10.0;
        '3A_L',   'Wei N=4 open, L=220 pH',   4, 220e-12, 41.0, 10.0;
        '3B_noL', 'Wei N=8 open, no L',       8, 0,       16.0, 10.0;
        '3B_L',   'Wei N=8 open, L=250 pH',   8, 250e-12, 25.0, 10.0;
    };

    results     = eval_wei_cases(f, pd_wei, plat, cases, 15, 5e-15);
    results_pdk = eval_wei_cases(f, pd_pdk, plat, cases, 30, 0);
end

function res = eval_wei_cases(f, pd, plat, cases, Qind, Cp)
    res = repmat(struct('gate', '', 'desc', '', 'target_GHz', 0, ...
        'f3dB_GHz', 0, 'f3dB_1GHz_GHz', 0, 'err_pct', 0, 'tol_pct', 0, ...
        'pass', false, 'out', []), size(cases, 1), 1);

    for k = 1:size(cases, 1)
        N    = cases{k, 3};
        Lind = cases{k, 4};
        tgt  = cases{k, 5};
        tol  = cases{k, 6};

        dsn = struct( ...
            'N',        N, ...
            'delta0',   0, ...
            'delta',    25e-6 * ones(1, N - 1), ...
            'deltaOut', 0, ...
            'W',        2e-6, ...
            'S',        40e-6, ...
            'Wg',       50e-6, ...
            'Zin',      Inf, ...
            'Zload',    50, ...
            'Lind',     Lind, ...
            'Qind',     Qind, ...
            'Cp',       Cp);

        out = twpd_solve(f, pd, plat, dsn);
        f3_GHz   = out.f3dB / 1e9;
        f3_1_GHz = out.f3dB_1GHz / 1e9;
        err_pct  = 100 * (f3_GHz - tgt) / tgt;

        res(k).gate          = cases{k, 1};
        res(k).desc          = cases{k, 2};
        res(k).target_GHz    = tgt;
        res(k).f3dB_GHz      = f3_GHz;
        res(k).f3dB_1GHz_GHz = f3_1_GHz;
        res(k).err_pct       = err_pct;
        res(k).tol_pct       = tol;
        res(k).pass          = abs(err_pct) <= tol;
        res(k).out           = out;
    end
end
