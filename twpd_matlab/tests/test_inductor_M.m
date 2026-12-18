classdef test_inductor_M < matlab.unittest.TestCase
% TEST_INDUCTOR_M Unit tests for inductor_M.m and mohan_spiral_L.m.

    methods (Test)
        function testZeroInductanceIsIdentity(testCase)
            f = [1e9; 20e9; 50e9];
            M = inductor_M(f, 0, 15, 5e-15);
            for k = 1:numel(f)
                testCase.verifyEqual(M(:, :, k), eye(2), 'AbsTol', 1e-14);
            end
        end

        function testDeterminantAndInverseABCD(testCase)
            f = [1e9; 20e9; 60e9];
            Lind = 220e-12;
            Qind = 15;
            Cp   = 5e-15;
            [M, det_s] = inductor_M(f, Lind, Qind, Cp);

            for k = 1:numel(f)
                Zs = det_s.Zs(k);
                Yp = det_s.Yp(k);
                ABCD = [1, 0; Yp, 1] * [1, Zs; 0, 1] * [1, 0; Yp, 1];
                testCase.verifyEqual(det(M(:, :, k)), 1.0, 'AbsTol', 1e-12);
                testCase.verifyEqual(M(:, :, k) * ABCD, eye(2), 'AbsTol', 1e-12);
            end
        end

        function testMohanSpiralFormula(testCase)
            % Wei 2022 4-stage spiral: din = 20 um, dout = 40 um, 2 turns
            % Exact Mohan current-sheet formula gives 181.99 pH (within 20% of Wei's 220 pH HFSS value).
            L = mohan_spiral_L(2, 20e-6, 40e-6);
            testCase.verifyEqual(L * 1e12, 181.9939, 'RelTol', 1e-3);
            testCase.verifyEqual(L * 1e12, 220, 'RelTol', 0.20);
        end
    end
end
