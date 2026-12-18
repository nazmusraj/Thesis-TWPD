function summary = run_all_gates()
% RUN_ALL_GATES Execute all validation gates (0-3 & X), MNA check, save MAT & figs.
%
%   summary = RUN_ALL_GATES() runs Gates 0, 1, 2, 3, and X, checks MNA
%   agreement on representative designs, prints a formatted validation table,
%   saves results/validation_gates.mat (with parameters, git hash, and date),
%   and generates figs/validation_gates_overview.pdf & .png (600 dpi).

    rootDir = fileparts(fileparts(mfilename('fullpath')));
    f = linspace(0.1e9, 100e9, 1000).';

    [r0, g0_extra]     = gate0_single_pd(f);
    [r1, gateX]        = gate1_wu(f);
    [r2, fu_extra]     = gate2_fu(f);
    [r3_lit, r3_pdk]   = gate3_wei(f);

    all_gates = [r0; r1; r2; r3_lit];

    % Print formatted validation table
    fprintf('\n%-8s | %-30s | %8s | %8s | %9s | %7s | %6s | %s\n', ...
        'Gate', 'Description', 'Target', 'Sim(0.1)', 'Sim(1GHz)', 'Err(%)', 'Tol(%)', 'Status');
    fprintf('%s\n', repmat('-', 1, 96));

    for k = 1:numel(all_gates)
        g = all_gates(k);
        st = 'FAIL';
        if g.pass, st = 'PASS'; end
        fprintf('%-8s | %-30s | %8.2f | %8.2f | %9.2f | %+7.2f | %6.1f | %s\n', ...
            g.gate, g.desc, g.target_GHz, g.f3dB_GHz, g.f3dB_1GHz_GHz, ...
            g.err_pct, g.tol_pct, st);
    end
    fprintf('%s\n', repmat('-', 1, 96));

    % Print Gate 3 de-embedded iSiPP50G PDK comparison
    fprintf('\nGate 3 with de-embedded iSiPP50G PDK unit PD (param_fu_m3V, Qind=30, Cp=0):\n');
    for k = 1:numel(r3_pdk)
        g = r3_pdk(k);
        st = 'FAIL';
        if g.pass, st = 'PASS'; end
        fprintf('  %-8s | %-28s | Target %5.2f | Sim %5.2f GHz | Err %+6.2f%% | %s\n', ...
            g.gate, g.desc, g.target_GHz, g.f3dB_GHz, g.err_pct, st);
    end

    stX = 'FAIL';
    if gateX.pass, stX = 'PASS'; end
    fprintf('\nGate X (%s): +%.2f dB @ 1 GHz (+%.2f dB @ 0.1 GHz), target %.1f +/- %.1f dB -> %s\n', ...
        gateX.desc, gateX.delta_dB_1GHz, gateX.delta_dB_fmin, gateX.target_dB, gateX.tol_dB, stX);
    fprintf('Gate 0A bare (no Cpad=4.35 fF): Wu -1V = %.2f GHz, Wu -4V = %.2f GHz\n', ...
        g0_extra.wu1_bare_GHz, g0_extra.wu4_bare_GHz);
    fprintf('Gate 0C note: Wei Fig. 2 solid fitted curve has H(50 GHz) = %.2f dB (crosses -3 dB at %.2f GHz).\n', ...
        g0_extra.wei_H50_dB, r0(5).f3dB_GHz);
    fprintf('Fu periodic reference: N=4 (d0=0): %.2f GHz; N=8 (d0=0 / 25 / 75 um): %.2f / %.2f / %.2f GHz\n', ...
        fu_extra.N4_per_d0_zero_GHz, fu_extra.N8_per_d0_zero_GHz, r2(3).f3dB_GHz, fu_extra.N8_per_d0_75_GHz);

    % MNA cross-check on one representative design per architecture
    f_mna = linspace(0.1e9, 100e9, 200).';
    mna_checks = [
        check_mna_case(f_mna, param_wu_m1V(), platform_wu(), ...
            struct('N',4,'delta0',0,'delta',[25 50 400]*1e-6,'W',2e-6,'S',40e-6,'Wg',50e-6,'Zin',Inf,'Zload',50)), ...
        check_mna_case(f_mna, param_fu_m3V(), platform_fu(), ...
            struct('N',4,'delta0',390e-6,'delta',[156 27 37]*1e-6,'W',2e-6,'S',50e-6,'Wg',40e-6,'Zin',50,'Zload',50)), ...
        check_mna_case(f_mna, param_wei_m3V(), platform_wei(), ...
            struct('N',4,'delta0',0,'delta',[25 25 25]*1e-6,'W',2e-6,'S',40e-6,'Wg',50e-6,'Zin',Inf,'Zload',50,'Lind',220e-12,'Qind',15,'Cp',5e-15))
    ];
    max_mna_err_dB = max(mna_checks);
    fprintf('MNA cross-check max |delta| across Wu/Fu/Wei: %.3e dB (limit < 0.01 dB)\n', max_mna_err_dB);

    n_pass_lit = sum([all_gates.pass]) + double(gateX.pass);
    n_tot      = numel(all_gates) + 1;
    fprintf('Gate Summary (literal params): %d / %d passed.\n\n', n_pass_lit, n_tot);

    % Metadata: git hash and timestamp
    [status, git_out] = system('git rev-parse --short HEAD');
    if status == 0
        git_hash = strtrim(git_out);
    else
        git_hash = 'unknown';
    end
    timestamp = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

    summary = struct( ...
        'gates',          all_gates, ...
        'gate0_extra',    g0_extra, ...
        'gateX',          gateX, ...
        'fu_extra',       fu_extra, ...
        'gate3_pdk',      r3_pdk, ...
        'max_mna_err_dB', max_mna_err_dB, ...
        'n_pass_lit',     n_pass_lit, ...
        'n_tot',          n_tot, ...
        'platforms',      struct('wu', platform_wu(), 'fu', platform_fu(), 'wei', platform_wei()), ...
        'pds',            struct('wu1', param_wu_m1V(), 'wu4', param_wu_m4V(), ...
                                 'fu3', param_fu_m3V(), 'wei3', param_wei_m3V()), ...
        'git_hash',       git_hash, ...
        'timestamp',      timestamp);

    save(fullfile(rootDir, 'results', 'validation_gates.mat'), 'summary');

    % Generate 2x2 Validation Overview Figure (plot both literal and PDK on Gate 3)
    plot_validation_overview(f, r0, r1, r2, r3_lit, r3_pdk, rootDir);
end

function err_dB = check_mna_case(f, pd, plat, dsn)
    out = twpd_solve(f, pd, plat, dsn);
    [I_mna, ~, ~] = twpd_mna(f, pd, plat, dsn);
    err_dB = max(abs(20 * log10(abs(out.Iload) ./ abs(I_mna))));
end

function plot_validation_overview(f, r0, r1, r2, r3_lit, r3_pdk, rootDir)
    fGHz = f / 1e9;
    fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 10.5 7.8], 'Color', 'w');
    if isprop(fig, 'Theme')
        fig.Theme = 'light';
    end
    tl = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

    % Panel (a): Gate 0 Single PDs
    nexttile(tl);
    hold on; grid on; box on;
    for k = 1:numel(r0)
        plot(fGHz, r0(k).out.H_dB, 'LineWidth', 1.5, 'DisplayName', ...
            sprintf('%s (%.1f GHz)', r0(k).gate, r0(k).f3dB_GHz));
    end
    yline(-3, '--k', '-3 dB', 'HandleVisibility', 'off');
    xlim([0 80]); ylim([-8 1]);
    xlabel('Frequency (GHz)'); ylabel('Normalized |I_{load}| (dB)');
    title('(a) Gate 0: Single PD Units');
    legend('Location', 'southwest', 'FontSize', 7.5, 'Interpreter', 'none');

    % Panel (b): Gate 1 Wu 2018 (N=4)
    nexttile(tl);
    hold on; grid on; box on;
    idx1 = [1 2 3 4 5];
    for j = idx1
        plot(fGHz, r1(j).out.H_dB, 'LineWidth', 1.5, 'DisplayName', ...
            sprintf('%s (%.1f / %.1f)', r1(j).gate, r1(j).f3dB_GHz, r1(j).target_GHz));
    end
    yline(-3, '--k', 'HandleVisibility', 'off');
    xlim([0 60]); ylim([-10 2]);
    xlabel('Frequency (GHz)'); ylabel('Normalized |I_{load}| (dB)');
    title('(b) Gate 1: Wu 2018 (N=4, Sim / Target GHz)');
    legend('Location', 'southwest', 'FontSize', 7.5, 'Interpreter', 'none');

    % Panel (c): Gate 2 Fu 2023 (N=4, 8)
    nexttile(tl);
    hold on; grid on; box on;
    for k = 1:numel(r2)
        plot(fGHz, r2(k).out.H_dB, 'LineWidth', 1.5, 'DisplayName', ...
            sprintf('%s (%.1f / %.1f)', r2(k).gate, r2(k).f3dB_GHz, r2(k).target_GHz));
    end
    yline(-3, '--k', 'HandleVisibility', 'off');
    xlim([0 70]); ylim([-12 2]);
    xlabel('Frequency (GHz)'); ylabel('Normalized |I_{load}| (dB)');
    title('(c) Gate 2: Fu 2023 (50 \Omega in, Sim / Target)');
    legend('Location', 'southwest', 'FontSize', 7.5, 'Interpreter', 'none');

    % Panel (d): Gate 3 Wei 2022 (Inductive Peaking)
    nexttile(tl);
    hold on; grid on; box on;
    for k = 1:numel(r3_lit)
        plot(fGHz, r3_lit(k).out.H_dB, '--', 'LineWidth', 1.2, 'DisplayName', ...
            sprintf('%s lit (%.1f)', r3_lit(k).gate, r3_lit(k).f3dB_GHz));
        plot(fGHz, r3_pdk(k).out.H_dB, '-', 'LineWidth', 1.5, 'DisplayName', ...
            sprintf('%s PDK (%.1f / %.0f)', r3_pdk(k).gate, r3_pdk(k).f3dB_GHz, r3_pdk(k).target_GHz));
    end
    yline(-3, '--k', 'HandleVisibility', 'off');
    xlim([0 65]); ylim([-14 2]);
    xlabel('Frequency (GHz)'); ylabel('Normalized |I_{load}| (dB)');
    title('(d) Gate 3: Wei 2022 (Open in + L)');
    legend('Location', 'southwest', 'FontSize', 6.8, 'NumColumns', 2, 'Interpreter', 'none');

    pdfPath = fullfile(rootDir, 'figs', 'validation_gates_overview.pdf');
    pngPath = fullfile(rootDir, 'figs', 'validation_gates_overview.png');
    exportgraphics(fig, pdfPath, 'ContentType', 'vector');
    exportgraphics(fig, pngPath, 'Resolution', 600);
    close(fig);
end
