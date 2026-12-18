function out = twpd_solve(f, pd, plat, dsn, opts)
% TWPD_SOLVE Vectorized transfer-matrix + superposition solver for N-stage TWPDs.
%
%   out = TWPD_SOLVE(f, pd, plat, dsn, opts) solves the small-signal frequency
%   response of an N-stage Ge/Si traveling-wave photodetector array along a
%   CPW electrode with arbitrary input termination Zin, optional input lead
%   delta0, aperiodic inter-PD spacings delta(1..N-1), optional output lead
%   deltaOut, optional output peaking inductor, and optical delays d_opt.
%
%   Plain-language physics (Wu et al., JLT 2018, Eqs. 12-15; Wei 2022 Eq. 4):
%     1. Every PD unit is replaced by its Norton equivalent (i_prime, Y_PD)
%        from pd_unit. Its shunt matrix is M_PD = [1, 0; -Y_PD, 1].
%     2. Starting with zero input state s_0 = [0; 0], we march forward from
%        the input terminal through each CPW segment L_n and PD n:
%          s_n = M_PD * M_tl(L_n) * s_{n-1} + [0; i_prime] * exp(-j*beta_opt*(d_n - d_1))
%        giving the "particular" state s_N with all sources ON.
%     3. Concurrently we accumulate the homogeneous chain P = prod_{n=N..1} M_PD*M_tl(L_n).
%     4. Passing both through the output section M_out = M_ind * M_tl(deltaOut)
%        and applying the boundary conditions at the input (I_0 = -V_0 / Zin)
%        and load (I_L = V_L / Zload) yields a 2x2 linear system at every
%        frequency for [V_L; V_0]:
%          [1; 1/Zload] * V_L - M_out * P * [1; -1/Zin] * V_0 = M_out * s_N.
%     5. All matrix products are vectorized as 2x2xNf arrays via pagemtimes.
%
%   Inputs:
%     f    - Nf x 1 frequency vector [Hz] (if empty, defaults to 0.1..100 GHz)
%     pd   - PD parameter struct (SI)
%     plat - Platform struct (SI)
%     dsn  - Design struct (SI) with fields:
%              N, delta0 (0), delta (1 x N-1), deltaOut (0), W, S, Wg,
%              Zin (Inf), Zload (50), Lind (0), Qind (15), Cp (5e-15),
%              d_opt (zeros(1, N))
%     opts - Optional struct:
%              active_mask    - 1 x N logical/numeric mask (default ones(1,N))
%              apply_mmi_loss - logical; scale Pin_each by MMI loss (default false)
%
%   Output struct out:
%     f, Iload, VL, V0, H, H_dB, H_1GHz_dB, f3dB, f3dB_1GHz, peak, gd,
%     gdvar, eta0, Zdev, S22, PRF, PRF_dBm, i_prime, Y_PD

    if nargin < 1 || isempty(f)
        f = linspace(0.1e9, 100e9, 1000).';
    else
        f = f(:);
    end
    if nargin < 5 || isempty(opts)
        opts = struct();
    end

    c0 = 299792458;
    w  = 2 * pi * f;
    Nf = numel(f);

    % Design defaults
    N        = dsn.N;
    delta0   = get_field_default(dsn, 'delta0',   0);
    delta    = get_field_default(dsn, 'delta',    []);
    deltaOut = get_field_default(dsn, 'deltaOut', 0);
    Zin      = get_field_default(dsn, 'Zin',      Inf);
    Zload    = get_field_default(dsn, 'Zload',    50);
    Lind     = get_field_default(dsn, 'Lind',     0);
    Qind     = get_field_default(dsn, 'Qind',     15);
    Cp       = get_field_default(dsn, 'Cp',       5e-15);
    d_opt    = get_field_default(dsn, 'd_opt',    zeros(1, N));

    if N > 1
        assert(numel(delta) == N - 1, 'twpd_solve:BadDelta', ...
            'dsn.delta must have length N-1 (%d), got %d.', N - 1, numel(delta));
    end
    assert(numel(d_opt) == N, 'twpd_solve:BadOpticalDelay', ...
        'dsn.d_opt must have length N (%d), got %d.', N, numel(d_opt));

    active_mask    = get_field_default(opts, 'active_mask',    ones(1, N));
    apply_mmi_loss = get_field_default(opts, 'apply_mmi_loss', false);

    % Optional MMI splitter excess optical loss scaling
    pd_eff = pd;
    if apply_mmi_loss && N > 1 && isfield(plat, 'mmi_loss_dB') && plat.mmi_loss_dB > 0
        mmi_stages = log2(N);
        pd_eff.Pin_each = pd.Pin_each * 10^(-plat.mmi_loss_dB * mmi_stages / 10);
    end

    % Unit PD Norton equivalent (Nf x 1)
    [i_prime, Y_PD] = pd_unit(f, pd_eff);

    % Compute CPW propagation parameters only if at least one line length > 0
    has_tl = (delta0 > 0) || (deltaOut > 0) || (~isempty(delta) && any(delta > 0));
    if has_tl
        [gamma, Zc] = cpw_line(f, dsn.W, dsn.S, dsn.Wg, plat);
    else
        gamma = zeros(Nf, 1);
        Zc    = ones(Nf, 1);
    end

    % Segment lengths before each PD: L_1 = delta0, L_n = delta(n-1)
    L_seg = zeros(1, N);
    L_seg(1) = delta0;
    if N > 1
        L_seg(2:N) = delta(:).';
    end

    % Optical propagation constant (Wu Eq. 14)
    beta_opt = (plat.ng / c0) * w;

    % Particular state s = [s1; s2] and homogeneous chain P = [P11 P12; P21 P22]
    % Vectorized directly over Nf x 1 column vectors for speed (< 2 ms).
    s1  = zeros(Nf, 1);
    s2  = zeros(Nf, 1);
    P11 = ones(Nf, 1);
    P12 = zeros(Nf, 1);
    P21 = zeros(Nf, 1);
    P22 = ones(Nf, 1);

    for n = 1:N
        % Step 1: Propagate state and homogeneous chain across CPW segment L_seg(n)
        if L_seg(n) > 0
            gL = gamma * L_seg(n);
            ch = cosh(gL);
            sh = sinh(gL);
            m12 = -Zc .* sh;
            m21 = -sh ./ Zc;

            t1 = ch .* s1 + m12 .* s2;
            t2 = m21 .* s1 + ch .* s2;
            s1 = t1;
            s2 = t2;

            nP11 = ch .* P11 + m12 .* P21;
            nP12 = ch .* P12 + m12 .* P22;
            nP21 = m21 .* P11 + ch .* P21;
            nP22 = m21 .* P12 + ch .* P22;
            P11 = nP11; P12 = nP12; P21 = nP21; P22 = nP22;
        end

        % Step 2: Apply PD shunt M_PD = [1, 0; -Y_PD, 1] and add source
        s2  = s2 - Y_PD .* s1;
        P21 = P21 - Y_PD .* P11;
        P22 = P22 - Y_PD .* P12;

        if active_mask(n) ~= 0
            if d_opt(n) == d_opt(1)
                s2 = s2 + active_mask(n) * i_prime;
            else
                s2 = s2 + active_mask(n) * i_prime .* ...
                    exp(-1j * beta_opt * (d_opt(n) - d_opt(1)));
            end
        end
    end

    % Output section: M_out = M_ind * M_tl(deltaOut)
    if deltaOut > 0
        gL = gamma * deltaOut;
        ch = cosh(gL);
        sh = sinh(gL);
        m12 = -Zc .* sh;
        m21 = -sh ./ Zc;

        t1 = ch .* s1 + m12 .* s2;
        t2 = m21 .* s1 + ch .* s2;
        s1 = t1; s2 = t2;

        nP11 = ch .* P11 + m12 .* P21;
        nP12 = ch .* P12 + m12 .* P22;
        nP21 = m21 .* P11 + ch .* P21;
        nP22 = m21 .* P12 + ch .* P22;
        P11 = nP11; P12 = nP12; P21 = nP21; P22 = nP22;
    end

    if Lind > 0
        if isinf(Qind)
            RL = zeros(Nf, 1);
        else
            RL = (w * Lind) / Qind;
        end
        Zs = RL + 1j * w * Lind;
        Yp = 1j * w * (Cp / 2);
        Ai = 1 + Yp .* Zs;
        Bi = -Zs;
        Ci = -Yp .* (2 + Yp .* Zs);

        t1 = Ai .* s1 + Bi .* s2;
        t2 = Ci .* s1 + Ai .* s2;
        s1 = t1; s2 = t2;

        nP11 = Ai .* P11 + Bi .* P21;
        nP12 = Ai .* P12 + Bi .* P22;
        nP21 = Ci .* P11 + Ai .* P21;
        nP22 = Ci .* P12 + Ai .* P22;
        P11 = nP11; P12 = nP12; P21 = nP21; P22 = nP22;
    end

    if isinf(Zin)
        yin = 0;
    else
        yin = 1 / Zin;
    end

    % Homogeneous column h = M_tot * [1; -1/Zin]
    h1 = P11 - yin * P12;
    h2 = P21 - yin * P22;

    % 2x2 boundary system per frequency:
    %   [ 1,       -h1 ] [ VL ]   [ s1 ]
    %   [ 1/Zload, -h2 ] [ V0 ] = [ s2 ]
    a21  = 1 / Zload;
    detA = -h2 + h1 * a21;
    VL   = (-s1 .* h2 + h1 .* s2) ./ detA;
    V0   = (s2 - s1 * a21) ./ detA;

    Iload = VL / Zload;

    % Output impedance looking into device (all sources off):
    Zdev = -h1 ./ h2;
    S22  = (Zdev - 50) ./ (Zdev + 50);

    % Standardized metrics
    m = twpd_metrics(f, Iload, i_prime, N, Zload);

    out = struct( ...
        'f',         f, ...
        'Iload',     Iload, ...
        'VL',        VL, ...
        'V0',        V0, ...
        'H',         m.H, ...
        'H_dB',      m.H_dB, ...
        'H_1GHz_dB', m.H_1GHz_dB, ...
        'f3dB',      m.f3dB, ...
        'f3dB_1GHz', m.f3dB_1GHz, ...
        'peak',      m.peak, ...
        'gd',        m.gd, ...
        'gdvar',     m.gdvar, ...
        'eta0',      m.eta0, ...
        'Zdev',      Zdev, ...
        'S22',       S22, ...
        'PRF',       m.PRF, ...
        'PRF_dBm',   m.PRF_dBm, ...
        'i_prime',   i_prime, ...
        'Y_PD',      Y_PD);
end

function val = get_field_default(s, name, default)
    if isfield(s, name) && ~isempty(s.(name))
        val = s.(name);
    else
        val = default;
    end
end
