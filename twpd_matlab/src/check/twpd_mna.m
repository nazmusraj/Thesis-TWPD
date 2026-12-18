function [Iload, VL, Zdev] = twpd_mna(f, pd, plat, dsn, opts)
% TWPD_MNA Independent Modified Nodal Analysis (MNA) cross-check solver for TWPDs.
%
%   [Iload, VL, Zdev] = TWPD_MNA(f, pd, plat, dsn, opts) builds the full
%   circuit nodal admittance matrix Y_node(f) * V(f) = J(f) at every
%   frequency using 2-port Y-parameters for each CPW segment, Norton PD
%   admittances/sources, and the pi-model output inductor. Used to verify
%   twpd_solve.m independently to < 0.01 dB.
%
%   Plain-language physics:
%     Instead of marching transfer matrices left-to-right, MNA writes
%     Kirchhoff's Current Law (KCL) at every electrical node simultaneously:
%       (sum of branch admittances at node i) * V_i - sum(Y_ij * V_j) = I_injected_i.
%     Each CPW segment of length len contributes its exact 2-port Y-matrix:
%       Y11 = Y22 = coth(gamma*len)/Zc,  Y12 = Y21 = -csch(gamma*len)/Zc.
%     Zero-length segments collapse connected nodes into a single KCL node.
%
%   Inputs/Outputs match twpd_solve.m (all SI).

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

    active_mask    = get_field_default(opts, 'active_mask',    ones(1, N));
    apply_mmi_loss = get_field_default(opts, 'apply_mmi_loss', false);

    pd_eff = pd;
    if apply_mmi_loss && N > 1 && isfield(plat, 'mmi_loss_dB') && plat.mmi_loss_dB > 0
        mmi_stages = log2(N);
        pd_eff.Pin_each = pd.Pin_each * 10^(-plat.mmi_loss_dB * mmi_stages / 10);
    end

    [i_prime, Y_PD] = pd_unit(f, pd_eff);

    has_tl = (delta0 > 0) || (deltaOut > 0) || (~isempty(delta) && any(delta > 0));
    if has_tl
        [gamma, Zc] = cpw_line(f, dsn.W, dsn.S, dsn.Wg, plat);
    else
        gamma = zeros(Nf, 1);
        Zc    = ones(Nf, 1);
    end

    L_seg = zeros(1, N);
    L_seg(1) = delta0;
    if N > 1
        L_seg(2:N) = delta(:).';
    end

    % Assign topological node indices (merging 0-length segments)
    curr_node = 1;
    in_node   = curr_node;
    pd_nodes  = zeros(1, N);
    tl_edges  = []; % rows: [nodeA, nodeB, length]

    for n = 1:N
        if L_seg(n) > 0
            curr_node = curr_node + 1;
            tl_edges(end + 1, :) = [curr_node - 1, curr_node, L_seg(n)]; %#ok<AGROW>
        end
        pd_nodes(n) = curr_node;
    end

    if deltaOut > 0
        curr_node = curr_node + 1;
        tl_edges(end + 1, :) = [curr_node - 1, curr_node, deltaOut]; %#ok<AGROW>
    end
    pre_ind_node = curr_node;

    if Lind > 0
        curr_node = curr_node + 1;
        load_node = curr_node;
    else
        load_node = pre_ind_node;
    end
    num_nodes = curr_node;

    % Precompute TL Y-parameters per edge
    n_edges = size(tl_edges, 1);
    edge_Y11 = zeros(Nf, n_edges);
    edge_Y12 = zeros(Nf, n_edges);
    for e = 1:n_edges
        gL = gamma * tl_edges(e, 3);
        edge_Y11(:, e) = coth(gL) ./ Zc;
        edge_Y12(:, e) = -1 ./ (Zc .* sinh(gL));
    end

    % Precompute inductor pi-network admittances if present
    if Lind > 0
        if isinf(Qind)
            RL = zeros(Nf, 1);
        else
            RL = (w * Lind) / Qind;
        end
        Ys_ind = 1 ./ (RL + 1j * w * Lind);
        Yp_ind = 1j * w * (Cp / 2);
    end

    yin   = 0;
    if ~isinf(Zin), yin = 1 / Zin; end
    yload = 1 / Zload;

    beta_opt = (plat.ng / c0) * w;
    pd_src = zeros(Nf, N);
    for n = 1:N
        if active_mask(n) ~= 0
            if d_opt(n) == d_opt(1)
                pd_src(:, n) = active_mask(n) * i_prime;
            else
                pd_src(:, n) = active_mask(n) * i_prime .* ...
                    exp(-1j * beta_opt * (d_opt(n) - d_opt(1)));
            end
        end
    end

    VL   = zeros(Nf, 1);
    Zdev = zeros(Nf, 1);

    for k = 1:Nf
        Ymat = zeros(num_nodes, num_nodes);
        J    = zeros(num_nodes, 1);

        % Input termination
        Ymat(in_node, in_node) = Ymat(in_node, in_node) + yin;

        % Transmission line segments
        for e = 1:n_edges
            u = tl_edges(e, 1);
            v = tl_edges(e, 2);
            y11 = edge_Y11(k, e);
            y12 = edge_Y12(k, e);
            Ymat(u, u) = Ymat(u, u) + y11;
            Ymat(v, v) = Ymat(v, v) + y11;
            Ymat(u, v) = Ymat(u, v) + y12;
            Ymat(v, u) = Ymat(v, u) + y12;
        end

        % PD Norton shunts and current sources
        yk = Y_PD(k);
        for n = 1:N
            nd = pd_nodes(n);
            Ymat(nd, nd) = Ymat(nd, nd) + yk;
            J(nd) = J(nd) + pd_src(k, n);
        end

        % Output inductor pi-model
        if Lind > 0
            ys = Ys_ind(k);
            yp = Yp_ind(k);
            Ymat(pre_ind_node, pre_ind_node) = Ymat(pre_ind_node, pre_ind_node) + yp + ys;
            Ymat(load_node, load_node)       = Ymat(load_node, load_node)       + yp + ys;
            Ymat(pre_ind_node, load_node)    = Ymat(pre_ind_node, load_node)    - ys;
            Ymat(load_node, pre_ind_node)    = Ymat(load_node, pre_ind_node)    - ys;
        end

        % Output impedance check (sources off, Zload removed, 1 A test at load node)
        J_test = zeros(num_nodes, 1);
        J_test(load_node) = 1;
        V_test = Ymat \ J_test;
        Zdev(k) = V_test(load_node);

        % Load termination and active solution
        Ymat(load_node, load_node) = Ymat(load_node, load_node) + yload;
        V = Ymat \ J;
        VL(k) = V(load_node);
    end

    Iload = VL / Zload;
end

function val = get_field_default(s, name, default)
    if isfield(s, name) && ~isempty(s.(name))
        val = s.(name);
    else
        val = default;
    end
end
