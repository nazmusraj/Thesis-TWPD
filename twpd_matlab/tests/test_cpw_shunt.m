classdef test_cpw_shunt < matlab.unittest.TestCase
% TEST_CPW_SHUNT Unit tests for cpw_shunt.m (Wu Eqs. 4-11, Yu 2012).

    methods (Test)
        function testPhysicalPositivityAndDCLimit(testCase)
            plat = platform_wu();
            f = [0; 1e9; 10e9; 50e9; 100e9];
            [Y, elems] = cpw_shunt(f, 2e-6, 40e-6, 50e-6, plat);

            testCase.verifyGreaterThan(elems.Cair, 0);
            testCase.verifyGreaterThan(elems.CSiO2, 0);
            testCase.verifyGreaterThan(elems.Csub, 0);
            testCase.verifyGreaterThan(elems.Gsub, 0);
            testCase.verifyGreaterThan(elems.Cssub, 0);
            testCase.verifyGreaterThan(elems.Csub1, 0);
            testCase.verifyGreaterThan(elems.Cmetal, 0);

            % Y(0) must be 0 (Cssub blocks DC into substrate)
            testCase.verifyEqual(Y(1), 0, 'AbsTol', 1e-15);

            % Passive shunt admittance: Re(Y) > 0, Im(Y) > 0 for f > 0
            testCase.verifyGreaterThan(real(Y(2:end)), 0);
            testCase.verifyGreaterThan(imag(Y(2:end)), 0);
        end

        function testHighFrequencySubstrateBranchLimit(testCase)
            % Per Wu Eq. (11), effective capacitance of the substrate branch
            % Csub1 + series(Cssub, Gsub || Csub) converges to Csub as w -> inf.
            plat = platform_wu();
            f_hi = 1e13; % far above dielectric relaxation frequency
            [Y, elems] = cpw_shunt(f_hi, 2e-6, 40e-6, 50e-6, plat);
            Ceff_hi = imag(Y) / (2 * pi * f_hi);
            C_expected = elems.Cair + elems.CSiO2 + elems.Cmetal + elems.Csub;
            testCase.verifyEqual(Ceff_hi, C_expected, 'RelTol', 1e-5);
        end

        function testExtremeAspectRatioNumericalSafety(testCase)
            % Very wide S+Wg relative to thin h2=5 um drives k2 -> 1
            plat = platform_fu();
            f = linspace(0.1e9, 100e9, 50).';
            [Y, elems] = cpw_shunt(f, 2e-6, 100e-6, 100e-6, plat);

            testCase.verifyTrue(all(isfinite(Y)));
            testCase.verifyGreaterThan(elems.CSiO2, 0);
            testCase.verifyTrue(isfinite(elems.CSiO2));
            testCase.verifyGreaterThan(elems.Cair, 0);
            testCase.verifyGreaterThan(elems.Csub, 0);
        end
    end
end
