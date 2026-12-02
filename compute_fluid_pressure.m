% Vector of conserved variables U = [rho, rho * v, rho * E]
% Flux vector F = [rho * V, rho * v * V + p, rho * E * V + v * p]
% partial t (int(U) over domain) + int(dF/dx) over domain = 0

% Equation 5 from the paper is the descretized conservation:
% dx_i^{n + 1}U_i^{n + 1} - dx_i^n U_i^n = -dt(F_{i+1/2}^n - F_{i-1/2}^n)

% U has the shape: (3, n_cells + 4)
% F has the shape: (3, n_cells + 1), and flux is defined only for non-fictitious cells.

function p = compute_fluid_pressure(E, gamma, rho, v)
    p = (gamma - 1) .* (E - 0.5 .* rho .* v.^2);
end

function U_star = reimann_harten_lax()
    % Harten-Lax-van Leer Riemann solver. Simpler than Roe, but works.

end

function riemann_solution = riemann_roe(U_L, U_R, F_L, F_R, gamma)
    delta_U = U_R - U_L;
    delta_F = F_R - F_L;

    rho_L = U_L(1);
    rho_R = U_R(1);
    u_L = U_L(2) ./ rho_L;
    u_R = U_R(2) ./ rho_R;
    E_L = U_L(3);
    E_R = U_R(3);
    p_L = compute_fluid_pressure(E_L, gamma, rho_L, u_L);
    p_R = compute_fluid_pressure(E_R, gamma, rho_R, u_R);
    h_L = (E_L + p_L) ./ rho_L; % specific enthalpy. See Toro equation 44
    h_R = (E_R + p_R) ./ rho_R;
    a_L = sqrt(gamma * p_L ./ rho_L);
    a_R = sqrt(gamma * p_R ./ rho_R);

    % Average properties. See Toro Equations 43a-d, 45, 46a-c.
    rho_avg = sqrt(rho_L .* rho_R);
    u_avg = (sqrt(rho_L) .* u_L + sqrt(rho_R) .* u_R) ./ (sqrt(rho_L) + sqrt(rho_R));
    h_avg = (sqrt(rho_L) .* h_L + sqrt(rho_R) .* h_R) ./ (sqrt(rho_L) + sqrt(rho_R));
    a_avg = sqrt((gamma - 1) * (h_avg - 0.5 * u_avg .^2))
    
    % Wave speeds
    % lambda_avg_1 = u_avg - a_avg;
    % lambda_avg_2 = u_avg;
    % lambda_avg_3 = u_avg + a_avg;

    delta_rho = rho_R - rho_L;
    delta_u = u_R - u_L;
    delta_p = p_R - p_L;
    
    % Wave strengths
    alpha_avg_1 = (1 ./ (2 * a_avg.^2)) .* (delta_p - rho_avg .* a_avg .* delta_u);
    alpha_avg_2 = delta_rho - delta_p ./ (a_avg.^2);
    alpha_avg_3 = (1 ./ (2 * a_avg.^2)) .* (delta_p + rho_avg .* a_avg .* delta_u);

    % 'Star' properties between acoustic waves in the Riemann problem (Equations 48)
    rho_R_star = rho_R - alpha_avg_3;
    rho_L_star = rho_L + alpha_avg_1;

    % Speed from equation 50 in Toro
    u_star = 0.5 * ((rho_L .* u_L + alpha_avg_1 .* (u_avg - a_avg)) ./ (rho_L + alpha_avg_1) + ...
                    (rho_R .* u_R - alpha_avg_3 .* (u_avg + a_avg)) ./ (rho_R - alpha_avg_3));

    p_star = 0.5 * (gamma - 1) * (E_L + E_R + alpha_avg_1 .* (h_avg - u_avg .* a_avg) - alpha_avg_3 .* (h_avg + u_avg .* a_avg) - 0.5 * u_star.^2 .* (rho_L_star + rho_r_star));
    a_L_star = sqrt(gamma * p_star ./ rho_L_star);
    a_R_star = sqrt(gamma * p_star ./ rho_R_star);

    % Reinterpreted wave speeds
    lambda_1 = min([u_L - a_L; u_star - a_L_star]);
    lambda_2 = u_star;
    lambda_3 = max(u_R + a_R, u_star + a_R_star);

    wave_speeds = [lambda_1; lambda_2; lambda_3];
    density_jumps = [alpha_avg_3; alpha_avg_2; alpha_avg_1];
    star_state_vars = [p_star; u_star; rho_L_star; rho_R_star];

    riemann_solution = [];
    riemann_solution(:,:,1) = wave_speeds;
    riemann_solution(:,:,2) = density_jumps;
    riemann_solution(:,:,3) = star_state_vars;
end

% function r_i_k = flow_parameter()

function [U_nplusone, F_nplusone, p_nplusone] = compute_fluid_properties(U_n, F_n, u_str_n, u_str_nplusone, udot_str_nplusone, gamma, n_cells, dt)
    dx_nplusone = u_str_nplusone / n_cells;
    dx_n = u_str_n / n_cells;

    real_cells = [3:n_cells + 2];

    U_nplusone = zeros(size(U_prev));
    F_nplusone = zeros(size(F_prev));

    F_diff = F[:, 2:n_cells + 1] - F[:, 1:n_cells];

    % Real cell properties
    U_nplusone[:, real_cells] = (U_n[:, real_cells] * dx_n - dt * (F_diff)) / dx_nplusone;

    % Left fictitious cell properties are reflective symmetric
    U_nplusone[:, 1:2] = U_nplusone[:, 4:-1:3];
    U_nplusone[2, 1:2] *= -1;

    % Right fictitious cell properties given by Equation 6
    U1_right_ficticious = U_nplusone[1, real_cells[end]:-1:real_cells[end] - 1]; % density
    U2_right_ficticious = (- U_nplusone[2, real_cells[end]:-1:real_cells[end] - 1] + 2 * udot_str_nplusone) * U1_right_ficticious; % density * velocity

    U_right = U_nplusone[:, real_cells[end]:-1:real_cells[end] - 1]

    % Pressure calculation. See Equation 3 in Toro for pressure-energy relation.
    p_right_fictitious = compute_fluid_pressure(U_right[3], gamma, U_right[1], U_right[2] ./ U_right[1])
    U3_right_fictitious = 0.5 * U1_right_ficticious .* (U2_right_ficticious ./ U1_right_ficticious).^2 + ...
                          p_right_fictitious / (gamma - 1);

    U_nplusone[:, real_cells[end] + 1:real_cells[end] + 2] = [U1_right_ficticious; U2_right_ficticious; U3_right_fictitious];



    % U_nplusone[1, real_cells[end] + 1: real_cells[end] + 2] = U1_right_ficticious;
    % U_nplusone[2, real_cells[end] + 1: real_cells[end] + 2] = U2_right_ficticious;
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":19.6}
%---
