function M = tl_M(gamma, Zc, len)
% TL_M Forward voltage-current transfer matrix (inverse ABCD) of a TL segment.
%
%   M = TL_M(gamma, Zc, len) returns the 2 x 2 x Nf array M = inv(ABCD) for
%   a transmission line of length len [m], propagating [V_in; I_in] forward
%   to [V_out; I_out] (Wu et al., JLT 2018, Eq. 12).
%
%   Plain-language physics:
%     Standard ABCD matrices relate input [V1; I1] = ABCD * [V2; I2]. To
%     march from the input end of the TWPD toward the load while adding each
%     PD's photocurrent along the way, we need [V2; I2] = M * [V1; I1], where
%     M = inv(ABCD). For a reciprocal symmetric line (det(ABCD) = 1),
%     inv([A, B; C, A]) = [A, -B; -C, A] = [cosh(gL), -Zc*sinh(gL);
%     -sinh(gL)/Zc, cosh(gL)]. Note Wei 2022 Eq. (2) has a printed typo in
%     its top-right entry; the analytical inverse here is exact.
%
%   Inputs:
%     gamma - Nf x 1 complex propagation constant [1/m]
%     Zc    - Nf x 1 complex characteristic impedance [Ohm]
%     len   - Scalar segment length [m]
%
%   Output:
%     M     - 2 x 2 x Nf forward transfer matrices

    gamma = gamma(:);
    Zc    = Zc(:);
    Nf    = numel(gamma);

    M = zeros(2, 2, Nf);
    if len == 0
        M(1, 1, :) = 1;
        M(2, 2, :) = 1;
        return;
    end

    gL = gamma * len;
    ch = cosh(gL);
    sh = sinh(gL);

    M(1, 1, :) = ch;
    M(1, 2, :) = -Zc .* sh;
    M(2, 1, :) = -sh ./ Zc;
    M(2, 2, :) = ch;
end
