function m = twpd_metrics(f, Iload, i_prime, N, Zload)
% TWPD_METRICS Compute bandwidth, flatness, group delay, efficiency, and RF power.
%
%   m = TWPD_METRICS(f, Iload, i_prime, N, Zload) computes standardized
%   small-signal figures of merit from the simulated load current phasor.
%
%   Plain-language definitions (AI_CONTEXT Section 3.7):
%     - H(f) = Iload(f) / Iload(f_min): normalized frequency response relative
%       to the lowest frequency f(1) (default 0.1 GHz). Also computed relative
%       to 1 GHz (f3dB_1GHz) because the slow diffusion tail causes a small
%       low-frequency droop between DC and ~5 GHz.
%     - f3dB: first frequency where 20*log10|H(f)| <= -3 dB (linearly
%       interpolated). Corresponds to half RF output power (-3 dB).
%     - peak: maximum positive gain peaking [dB] for f <= f3dB (>= 0 dB).
%     - gd & gdvar: group delay -d(phase)/dw [s] and its peak-to-peak
%       variation [s] over [f_min, f3dB].
%     - eta0: output current efficiency |Iload(1 GHz)| / |N * i_prime(1 GHz)|,
%       near 1.0 for an open input and near 0.5 for a 50 Ohm input.
%     - PRF: RF power delivered to Zload, 0.5 * |Iload|^2 * Re(Zload) [W].
%
%   Inputs (all SI):
%     f       - Nf x 1 frequency vector [Hz]
%     Iload   - Nf x 1 complex load current [A]
%     i_prime - Nf x 1 complex single-PD Norton current [A]
%     N       - Number of PD stages [-]
%     Zload   - Load impedance [Ohm]
%
%   Output struct m:
%     H, H_dB, f3dB, H_1GHz_dB, f3dB_1GHz, peak, gd, gdvar, eta0, PRF, PRF_dBm

    f       = f(:);
    Iload   = Iload(:);
    i_prime = i_prime(:);

    % Response normalized to f(1) (0.1 GHz default)
    H    = Iload ./ Iload(1);
    H_dB = 20 * log10(abs(H));
    f3dB = find_f3dB(f, H_dB);

    % Response normalized to 1 GHz (fast 2-point linear interpolation)
    f_ref = 1e9;
    if f(1) <= f_ref && f(end) >= f_ref
        idx_hi = find(f >= f_ref, 1, 'first');
        if idx_hi == 1 || f(idx_hi) == f_ref
            I_1G  = Iload(idx_hi);
            ip_1G = i_prime(idx_hi);
        else
            idx_lo = idx_hi - 1;
            t_lin  = (f_ref - f(idx_lo)) / (f(idx_hi) - f(idx_lo));
            I_1G   = Iload(idx_lo)   + t_lin * (Iload(idx_hi)   - Iload(idx_lo));
            ip_1G  = i_prime(idx_lo) + t_lin * (i_prime(idx_hi) - i_prime(idx_lo));
        end
    else
        [~, idx1] = min(abs(f - f_ref));
        I_1G  = Iload(idx1);
        ip_1G = i_prime(idx1);
    end

    H_1GHz_dB = 20 * log10(abs(Iload ./ I_1G));
    f3dB_1GHz = find_f3dB(f, H_1GHz_dB);

    % Passband mask for peaking and group-delay variation
    if isnan(f3dB)
        pass_mask = true(size(f));
    else
        pass_mask = f <= f3dB;
        if nnz(pass_mask) < 2
            pass_mask(1:min(2, numel(f))) = true;
        end
    end

    peak = max(0, max(H_dB(pass_mask)));

    % Group delay: gd = -d(unwrap(angle(Iload))) / d(omega)
    w = 2 * pi * f;
    phi = unwrap(angle(Iload));
    gd = -gradient(phi, w);
    gdvar = max(gd(pass_mask)) - min(gd(pass_mask));

    % Low-frequency (1 GHz) output current efficiency
    eta0 = abs(I_1G) / abs(N * ip_1G);

    % RF output power into Zload (peak phasors -> factor 0.5)
    PRF = 0.5 * abs(Iload).^2 * real(Zload);
    PRF_dBm = 10 * log10(max(PRF, 1e-30) / 1e-3);

    m = struct( ...
        'H',         H, ...
        'H_dB',      H_dB, ...
        'f3dB',      f3dB, ...
        'H_1GHz_dB', H_1GHz_dB, ...
        'f3dB_1GHz', f3dB_1GHz, ...
        'peak',      peak, ...
        'gd',        gd, ...
        'gdvar',     gdvar, ...
        'eta0',      eta0, ...
        'PRF',       PRF, ...
        'PRF_dBm',   PRF_dBm);
end

function f3 = find_f3dB(f, H_dB)
% First crossing where H_dB <= -3 dB using linear interpolation.
    idx = find(H_dB <= -3, 1, 'first');
    if isempty(idx)
        f3 = NaN;
    elseif idx == 1
        f3 = f(1);
    else
        y1 = H_dB(idx - 1);
        y2 = H_dB(idx);
        f1 = f(idx - 1);
        f2 = f(idx);
        if y2 == y1
            f3 = f2;
        else
            f3 = f1 + (-3 - y1) * (f2 - f1) / (y2 - y1);
        end
    end
end
