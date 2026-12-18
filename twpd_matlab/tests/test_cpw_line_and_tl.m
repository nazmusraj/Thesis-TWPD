classdef test_cpw_line_and_tl < matlab.unittest.TestCase
% TEST_CPW_LINE_AND_TL Unit tests for cpw_line.m and tl_M.m.

    methods (Test)
        function testPassiveRootsAndImpedanceTrend(testCase)
            plat = platform_wu();
            f = linspace(1e9, 100e9, 100).';

            [gamma, Zc, det] = cpw_line(f, 2e-6, 40e-6, 50e-6, plat);
            testCase.verifyGreaterThanOrEqual(real(gamma), 0);
            testCase.verifyGreaterThan(imag(gamma), 0);
            testCase.verifyGreaterThan(real(Zc), 0);

            % Unloaded eps_eff on SOI should lie between 1 and eps_Si (11.9)
            testCase.verifyGreaterThan(det.eps_eff(end), 1.5);
            testCase.verifyLessThan(det.eps_eff(end), 11.9);

            % Narrower W and wider S should increase characteristic impedance Zc
            [~, Zc_narrow] = cpw_line(10e9, 2e-6, 40e-6, 50e-6, plat);
            [~, Zc_wide]   = cpw_line(10e9, 14e-6, 10e-6, 50e-6, plat);
            testCase.verifyGreaterThan(real(Zc_narrow), real(Zc_wide));
        end

        function testTransferMatrixProperties(testCase)
            plat = platform_wu();
            f = [1e9; 25e9; 60e9];
            [gamma, Zc] = cpw_line(f, 2e-6, 40e-6, 50e-6, plat);

            % Zero length -> identity
            M0 = tl_M(gamma, Zc, 0);
            for k = 1:numel(f)
                testCase.verifyEqual(M0(:, :, k), eye(2), 'AbsTol', 1e-14);
            end

            % Finite length -> det(M) == 1 and M * ABCD == I
            len = 400e-6;
            M = tl_M(gamma, Zc, len);
            for k = 1:numel(f)
                gL = gamma(k) * len;
                ABCD = [cosh(gL), Zc(k) * sinh(gL); sinh(gL) / Zc(k), cosh(gL)];
                testCase.verifyEqual(det(M(:, :, k)), 1.0, 'AbsTol', 1e-12);
                testCase.verifyEqual(M(:, :, k) * ABCD, eye(2), 'AbsTol', 1e-12);
            end
        end
    end
end
