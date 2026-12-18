classdef test_pd_unit < matlab.unittest.TestCase
% TEST_PD_UNIT Unit tests for pd_unit.m (Wu 2018 Eqs. 1-3).

    methods (Test)
        function testDCLimit(testCase)
            pd = param_wu_m1V();
            [ip0, Y0, i0] = pd_unit(0, pd);
            expected_i0 = pd.Pin_each * pd.r * (pd.A_slow + pd.A_fast);
            testCase.verifyEqual(real(i0), expected_i0, 'RelTol', 1e-12);
            testCase.verifyEqual(imag(i0), 0, 'AbsTol', 1e-15);

            % At DC: Cj and Ccc are open, Lint = 0, so Y_PD = 1/(Rj + Rs + Rint)
            expected_Y0 = 1 / (pd.Rj + pd.Rs + pd.Rint);
            testCase.verifyEqual(real(Y0), expected_Y0, 'RelTol', 1e-12);
            testCase.verifyEqual(imag(Y0), 0, 'AbsTol', 1e-15);

            % Current divider at DC: i_prime = i_PD * Rj / (Rj + Rs + Rint)
            expected_ip0 = expected_i0 * pd.Rj / (pd.Rj + pd.Rs + pd.Rint);
            testCase.verifyEqual(real(ip0), expected_ip0, 'RelTol', 1e-12);
        end

        function testEquivalenceToWuEqs1To3(testCase)
            pd = param_wu_m1V();
            f = [1e9; 10e9; 40e9; 80e9];
            w = 2 * pi * f;

            [ip, Ypd, i0] = pd_unit(f, pd);

            Zj   = 1 ./ (1 / pd.Rj + 1j * w * pd.Cj);
            Zint = pd.Rint + 1j * w * pd.Lint;
            Zcc  = 1 ./ (1j * w * pd.Ccc);
            Zpar = (Zint .* Zcc) ./ (Zint + Zcc);

            ip_wu  = i0 .* (Zj ./ (Zj + pd.Rs + Zpar)) .* (Zcc ./ (Zint + Zcc));
            Ypd_wu = 1 ./ (1 ./ (1 ./ (Zj + pd.Rs) + 1j * w * pd.Ccc) + Zint);

            testCase.verifyEqual(ip, ip_wu, 'RelTol', 1e-12);
            testCase.verifyEqual(Ypd, Ypd_wu, 'RelTol', 1e-12);
        end

        function testSinglePDBandwidthsGate0(testCase)
            f = linspace(0.1e9, 100e9, 2000).';

            % Gate 0A: Wu -1V (~32 GHz) and -4V (~40 GHz) into 50 Ohm || Cpad (4.35 fF, Lee 2016)
            f3_wu1 = single_pd_f3dB(f, param_wu_m1V(), 50, 4.35e-15);
            f3_wu4 = single_pd_f3dB(f, param_wu_m4V(), 50, 4.35e-15);
            testCase.verifyEqual(f3_wu1 / 1e9, 32, 'RelTol', 0.05);
            testCase.verifyEqual(f3_wu4 / 1e9, 40, 'RelTol', 0.05);

            % Gate 0B: Fu -3V into 50 Ohm (50 GHz) and 25 Ohm (60 GHz)
            f3_fu50 = single_pd_f3dB(f, param_fu_m3V(), 50, 0);
            f3_fu25 = single_pd_f3dB(f, param_fu_m3V(), 25, 0);
            testCase.verifyEqual(f3_fu50 / 1e9, 50, 'RelTol', 0.05);
            testCase.verifyEqual(f3_fu25 / 1e9, 60, 'RelTol', 0.05);

            % Gate 0C: Wei -3V into 50 Ohm (matches Wei Fig. 2 fitted curve: -2.77 dB @ 50 GHz)
            [f3_wei, H_dB_wei] = single_pd_f3dB(f, param_wei_m3V(), 50, 0);
            H50_wei = interp1(f, H_dB_wei, 50e9);
            testCase.verifyEqual(H50_wei, -2.77, 'AbsTol', 0.3);
            testCase.verifyEqual(f3_wei / 1e9, 50, 'RelTol', 0.06);
        end
    end
end

function [f3, H_dB] = single_pd_f3dB(f, pd, Zload, Cpad)
    [ip, Ypd] = pd_unit(f, pd);
    Y_ext = (1 / Zload) + 1j * 2 * pi * f * Cpad;
    Iload = ip .* (1 / Zload) ./ (Ypd + Y_ext);
    m = twpd_metrics(f, Iload, ip, 1, Zload);
    f3 = m.f3dB;
    H_dB = m.H_dB;
end
