classdef test_twpd_solve_vs_mna < matlab.unittest.TestCase
% TEST_TWPD_SOLVE_VS_MNA Cross-checks twpd_solve.m against twpd_mna.m (< 0.01 dB)
% and benchmarks vectorized runtime (< 5 ms per 1000-point solve).

    methods (Test)
        function testCrossCheckAllTopologies(testCase)
            f = linspace(0.1e9, 100e9, 250).';

            % (a) Wu periodic open
            pd_wu = param_wu_m1V(); plat_wu = platform_wu();
            dsn_a = struct('N', 4, 'delta0', 0, 'delta', [25 25 25]*1e-6, ...
                'W', 2e-6, 'S', 40e-6, 'Wg', 50e-6, 'Zin', Inf, 'Zload', 50);
            verify_tmm_vs_mna(testCase, f, pd_wu, plat_wu, dsn_a, 'Wu periodic open');

            % (b) Wu periodic 50 Ohm
            dsn_b = dsn_a; dsn_b.Zin = 50;
            verify_tmm_vs_mna(testCase, f, pd_wu, plat_wu, dsn_b, 'Wu periodic 50 Ohm');

            % (c) Wu aperiodic with optical delays
            dsn_c = dsn_a;
            dsn_c.delta = [25 50 400]*1e-6;
            dsn_c.d_opt = [0 25 50 400]*1e-6;
            verify_tmm_vs_mna(testCase, f, pd_wu, plat_wu, dsn_c, 'Wu aperiodic + optical delay');

            % (d) Fu GA 4-stage with delta0 = 390 um
            pd_fu = param_fu_m3V(); plat_fu = platform_fu();
            dsn_d = struct('N', 4, 'delta0', 390e-6, 'delta', [156 27 37]*1e-6, ...
                'W', 2e-6, 'S', 50e-6, 'Wg', 40e-6, 'Zin', 50, 'Zload', 50);
            verify_tmm_vs_mna(testCase, f, pd_fu, plat_fu, dsn_d, 'Fu GA 4-stage');

            % (e) Wei 4-stage with Lind = 220 pH, Cp = 5 fF, Q = 15
            pd_wei = param_wei_m3V(); plat_wei = platform_wei();
            dsn_e = struct('N', 4, 'delta0', 0, 'delta', [25 25 25]*1e-6, ...
                'W', 2e-6, 'S', 40e-6, 'Wg', 50e-6, 'Zin', Inf, 'Zload', 50, ...
                'Lind', 220e-12, 'Qind', 15, 'Cp', 5e-15);
            verify_tmm_vs_mna(testCase, f, pd_wei, plat_wei, dsn_e, 'Wei 4-stage + inductor');

            % (f) N=8 aperiodic with delta0 + deltaOut + inductor
            dsn_f = struct('N', 8, 'delta0', 389e-6, ...
                'delta', [234 61 32 26 25 33 25]*1e-6, 'deltaOut', 40e-6, ...
                'W', 2e-6, 'S', 50e-6, 'Wg', 40e-6, 'Zin', 200, 'Zload', 50, ...
                'Lind', 180e-12, 'Qind', 15, 'Cp', 5e-15);
            verify_tmm_vs_mna(testCase, f, pd_fu, plat_fu, dsn_f, 'N=8 hybrid');
        end

        function testRuntimeUnder5ms(testCase)
            f = linspace(0.1e9, 100e9, 1000).';
            pd = param_wu_m1V(); plat = platform_wu();
            dsn = struct('N', 4, 'delta0', 100e-6, 'delta', [25 50 400]*1e-6, ...
                'deltaOut', 20e-6, 'W', 2e-6, 'S', 40e-6, 'Wg', 50e-6, ...
                'Zin', Inf, 'Zload', 50, 'Lind', 220e-12, 'Qind', 15, 'Cp', 5e-15);

            % Warm up JIT
            twpd_solve(f, pd, plat, dsn);

            n_rep = 50;
            t0 = tic;
            for k = 1:n_rep
                twpd_solve(f, pd, plat, dsn);
            end
            avg_ms = toc(t0) * 1000 / n_rep;
            fprintf('Average twpd_solve runtime (1000 pts, N=4): %.3f ms\n', avg_ms);
            testCase.verifyLessThan(avg_ms, 5.0);
        end
    end
end

function verify_tmm_vs_mna(testCase, f, pd, plat, dsn, label)
    out_tmm = twpd_solve(f, pd, plat, dsn);
    [I_mna, ~, Zdev_mna] = twpd_mna(f, pd, plat, dsn);

    err_dB = max(abs(20 * log10(abs(out_tmm.Iload) ./ abs(I_mna))));
    testCase.verifyLessThan(err_dB, 0.01, sprintf('%s max |dB| mismatch: %.4e', label, err_dB));
    testCase.verifyEqual(out_tmm.Iload, I_mna, 'RelTol', 1e-6, label);
    testCase.verifyEqual(out_tmm.Zdev, Zdev_mna, 'RelTol', 1e-6, [label ' Zdev']);
end
