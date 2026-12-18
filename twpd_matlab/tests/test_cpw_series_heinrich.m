classdef test_cpw_series_heinrich < matlab.unittest.TestCase
% TEST_CPW_SERIES_HEINRICH Unit tests for Heinrich 1993 CPW series impedance.

    methods (Test)
        function testValidityGuards(testCase)
            f = 10e9;
            % Wg <= W must error
            testCase.verifyError( ...
                @() cpw_series_heinrich(f, 10e-6, 20e-6, 10e-6, 2e-6, 3.5e7), ...
                'cpw_series_heinrich:InvalidGeometry');
            % t >= 4.5*W must error
            testCase.verifyError( ...
                @() cpw_series_heinrich(f, 2e-6, 40e-6, 50e-6, 9e-6, 3.5e7), ...
                'cpw_series_heinrich:InvalidGeometry');
        end

        function testContinuityAtThicknessBoundary(testCase)
            % Test F0, FLc, FLg continuity at tH = s/2 (i.e. t = s)
            w = 20e-6; s = 10e-6; wg = 100e-6; kappa = 3e7;
            eps_t = 1e-11;
            [~, ~, ~, d_lo] = cpw_series_heinrich(1e9, w, s, wg, s - eps_t, kappa);
            [~, ~, ~, d_hi] = cpw_series_heinrich(1e9, w, s, wg, s + eps_t, kappa);

            testCase.verifyEqual(d_lo.F0,  d_hi.F0,  'RelTol', 1e-6);
            testCase.verifyEqual(d_lo.FLc, d_hi.FLc, 'RelTol', 1e-6);
            testCase.verifyEqual(d_lo.FLg, d_hi.FLg, 'RelTol', 1e-6);
        end

        function testC1ContinuityAcrossAllTransitions(testCase)
            % Verify R, dR/dw and L, dL/dw are continuous at all transition frequencies
            w = 40e-6; s = 5e-6; wg = 200e-6; t = 1.5e-6; kappa = 3e7;
            [~, ~, ~, det] = cpw_series_heinrich(1e9, w, s, wg, t, kappa);

            r_trans = [det.wc1, det.wc2, det.wg1, det.wg2];
            for k = 1:numel(r_trans)
                wt = r_trans(k);
                df = wt / (2 * pi) * 1e-5;
                f_pts = (wt / (2 * pi)) + [-2*df, -df, df, 2*df];
                [~, R] = cpw_series_heinrich(f_pts, w, s, wg, t, kappa);
                testCase.verifyEqual(R(2), R(3), 'RelTol', 1e-4);
                slope_L = (R(2) - R(1)) / df;
                slope_R = (R(4) - R(3)) / df;
                testCase.verifyEqual(slope_L, slope_R, 'RelTol', 5e-3);
            end

            l_trans = [det.wL0, det.wL1, det.wL2];
            for k = 1:numel(l_trans)
                wt = l_trans(k);
                df = wt / (2 * pi) * 1e-5;
                f_pts = (wt / (2 * pi)) + [-2*df, -df, df, 2*df];
                [~, ~, L] = cpw_series_heinrich(f_pts, w, s, wg, t, kappa);
                testCase.verifyEqual(L(2), L(3), 'RelTol', 1e-4);
                slope_L = (L(2) - L(1)) / df;
                slope_R = (L(4) - L(3)) / df;
                testCase.verifyEqual(slope_L, slope_R, 'RelTol', 5e-3);
            end
        end

        function testAsymptoticPhysicsAndHeinrichFigs4And5(testCase)
            % Heinrich 1993 Fig. 4 & 5 parameters:
            % w = 40 um, s = 5 um, t = 1.5 um, wg = 200 um, kappa = 3e7 S/m
            w = 40e-6; s = 5e-6; wg = 200e-6; t = 1.5e-6; kappa = 3e7;

            % DC resistance sanity check
            [~, R_dc, L_dc, det] = cpw_series_heinrich(1, w, s, wg, t, kappa);
            R_dc_expected = (1 / (kappa * t)) * (1 / w + 1 / (2 * wg));
            testCase.verifyEqual(R_dc, R_dc_expected, 'RelTol', 1e-4);
            testCase.verifyEqual(L_dc, det.LDC0, 'RelTol', 1e-4);

            % High-frequency R ~ sqrt(f) and monotonic decrease of L toward Le_inf
            f_hf = [30e9; 60e9; 120e9];
            [~, R_hf, L_hf] = cpw_series_heinrich(f_hf, w, s, wg, t, kappa);
            % R(120 GHz) / R(30 GHz) ~ sqrt(4) = 2
            testCase.verifyEqual(R_hf(3) / R_hf(1), 2.0, 'RelTol', 0.05);

            f_sweep = logspace(6, 11, 50).';
            [~, R_sw, L_sw] = cpw_series_heinrich(f_sweep, w, s, wg, t, kappa);
            testCase.verifyTrue(all(diff(R_sw) > 0));
            testCase.verifyTrue(all(diff(L_sw) < 0));
            testCase.verifyGreaterThan(L_sw(end), det.Le_inf);
            testCase.verifyEqual(L_sw(1), det.LDC0, 'RelTol', 1e-2);

            % Quantitative spot-check vs Heinrich Fig. 4 & 5:
            % At f = 100 GHz: R ~ 6.59e3 Ohm/m; L(DC) ~ 0.50 uH/m, L(100G) ~ 0.25 uH/m
            [~, R_100G, L_100G] = cpw_series_heinrich(100e9, w, s, wg, t, kappa);
            testCase.verifyGreaterThan(R_100G, 4e3);
            testCase.verifyLessThan(R_100G, 7.0e3);
            testCase.verifyGreaterThan(det.LDC0, 0.45e-6);
            testCase.verifyLessThan(det.LDC0, 0.60e-6);
            testCase.verifyLessThan(L_100G, 0.32e-6);
        end
    end
end
