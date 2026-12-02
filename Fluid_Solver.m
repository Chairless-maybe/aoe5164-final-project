% Vector of conserved variables U = [rho, rho * v, rho * E]
% Flux vector F = [rho * V, rho * v * V + p, rho * E * V + v * p]
% partial t (int(U) over domain) + int(dF/dx) over domain = 0

% Equation 5 from the paper is the descretized conservation:
% dx_i^{n + 1}U_i^{n + 1} - dx_i^n U_i^n = -dt(F_{i+1/2}^n - F_{i-1/2}^n)

% U has the shape: (3, n_cells + 4)
% F has the shape: (3, n_cells + 1), and flux is defined only for non-fictitious cells.

function U_F_p = Fluid_Solver(U_n, u_str_n, u_d_n, u_dd_n, gamma, n_cells, cfl_coeff)
    % First, calculate flux by the WAF method.

    % a: Solve Riemann problem
    U_L = U_n(:, 1:end - 1);
    U_R = U_n(:, 2:end);
    riemann_solution = riemann_roe(U_L, U_R, gamma);
    wave_velocities = riemann_solution{1};
    density_jumps = riemann_solution{2};
    star_state_vars = riemann_solution{3};

    p_star = star_state_vars(1);
    u_star = star_state_vars(2);
    rho_L_star = star_state_vars(3);
    rho_R_star = star_state_vars(4);

    E_L_star = compute_fluid_energy(p_star, gamma, u_star, rho_L_star);
    E_R_star = compute_fluid_energy(p_star, gamma, u_star, rho_R_star);

    U_L_star = [rho_L_star; u_star .* rho_L_star; E_L_star];
    U_R_star = [rho_R_star; u_star .* rho_R_star; E_R_star];

    r_i_k = flow_parameters(density_jumps, wave_velocities);
    dt = cfl_coeff * dx_n / max(abs(wave_velocities));
    courant_k = wave_velocities(2:end - 1) / (dx_n / dt);
    B_k = superbee_limiter(r_i_k);

    modified_courant = sign(courant_k) * (1 - (1 - abs(courant_k)) .* B_k);

    % Get predicted structural position
    [u_str_nplusone, u_d_nplusone, ~, ~] = structural_predictor(u_str_n, u_d_n, u_dd_n, dt);

    % Calculate coordinate velocity at each cell boundary (including the
    % imaginary cells)
    interface_velocities = u_d_nplusone / n_cells * (-2:n_cells + 2);

    density = U_n(1);
    velocity = U_n(2) ./ density;
    energy = U_n(3) ./ density;
    p = compute_fluid_pressure(energy .* density, gamma, density, velocity);
    contravariant_velocity = velocity - 0.5 * (interface_velocities(1:end-1) + interface_velocities(2:end));

    % Flux vector at each node
    F_i = [density .* contravariant_velocity;...
           density .* velocity .* contravariant_velocity + p;...
           density .* energy .* contravariant_velocity + velocity .* p];

    all_Us = cat(3, U_L, U_L_star, U_R_star, U_R);
    all_Fs = [];
    for i = 1:4
        this_U = all_Us(i);
        this_density = this_U(1);
        this_velocity = this_U(2);
        this_energy = this_U(3);
        this_p = compute_fluid_pressure(this_energy .* this_density, gamma, this_density, this_velocity);
        this_contravariant_v = this_velocity - interface_velocities(2:end-1);
        all_Fs(:,:,i) = [this_density .* this_contravariant_v;...
                         this_density .* this_velocity .* this_contravariant_v + this_p;...
                         this_density .* this_energy .* this_contravariant_v + this_velocity .* this_p];
    end

    % Flux difference across each wave
    delta_F_i_k = [];
    for k = 1:3
        delta_F_i_k(:,:,k) = all_Fs(:,:,k+1) - all_Fs(:,:k);
    end
    
    delta_F_contribution = zeros([3, n_cells + 3]);
    
    for i = 1:n_cells + 3
        this_contrib = [0; 0; 0];
        for k = 1:3
            this_contrib = this_contrib + 0.5 * A_k(k, i) * modified_courant(k, i) * delta_F_i_k(:,i,k);
        end

        delta_F_contribution(:, i) = this_contrib;
    end

    % Interfacial flux from Toro equation 96:
    F_n = 0.5 * (F_i(:, 1:end-1) + F_i(:, 2:end)) - delta_F_contribution;

    % Next, compute new properties from computed flux.
    dx_nplusone = u_str_nplusone / n_cells;
    dx_n = u_str_n / n_cells;

    real_cells = [3:n_cells + 2];

    U_nplusone = zeros(size(U_n));

    F_diff = F_n(:, 2:n_cells + 3) - F_n(:, 1:n_cells + 2);

    % Real cell properties
    U_nplusone(:, real_cells) = (U_n(:, real_cells) * dx_n - dt * (F_diff(:, 2:n_cells + 1))) / dx_nplusone;

    % Left fictitious cell properties are reflective symmetric
    U_nplusone(:, 1:2) = U_nplusone(:, 4:-1:3);
    U_nplusone(2, 1:2) = U_nplusone(2, 1:2) * -1;

    % Right fictitious cell properties given by Equation 6
    U1_right_ficticious = U_nplusone(1, real_cells(end):-1:real_cells(end) - 1); % density
    U2_right_ficticious = (- U_nplusone(2, real_cells(end):-1:real_cells(end) - 1) + 2 * udot_str_nplusone) * U1_right_ficticious; % density * velocity

    U_right = U_nplusone(:, real_cells(end):-1:real_cells(end) - 1);

    % Pressure calculation. See Equation 3 in Toro for pressure-energy relation.
    p_right_fictitious = compute_fluid_pressure(U_right(3), gamma, U_right(1), U_right(2) ./ U_right(1));
    U3_right_fictitious = 0.5 * U1_right_ficticious .* (U2_right_ficticious ./ U1_right_ficticious).^2 + ...
                          p_right_fictitious / (gamma - 1);

    U_nplusone(:, real_cells(end) + 1:real_cells(end) + 2) = [U1_right_ficticious; U2_right_ficticious; U3_right_fictitious];
    
    surface_p = p_star(end);

    U_F_p = {U_nplusone, F_n, surface_p, dt};
end

function p = compute_fluid_pressure(E, gamma, rho, v)
    p = (gamma - 1) .* (E - 0.5 .* rho .* v.^2);
end

function E = compute_fluid_energy(p, gamma, rho, v)
    E = 0.5 * rho .* v.^2 + p ./ (gamma - 1);
end

function riemann_solution = riemann_roe(U_L, U_R, gamma)
    % Returns the solution to the Riemann problem at each cell-cell interface.
    % U_L is a list of cells to the left of each boundary
    % U_R is a list of cells to the right of each boundary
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
    a_avg = sqrt((gamma - 1) * (h_avg - 0.5 * u_avg .^2));
    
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
    density_jumps = [alpha_avg_1; rho_R_star - rho_L_star; alpha_avg_3];
    star_state_vars = [p_star; u_star; rho_L_star; rho_R_star];

    riemann_solution = {};
    riemann_solution{1} = wave_speeds;
    riemann_solution{2} = density_jumps;
    riemann_solution{3} = star_state_vars;
end
   

function r_i_k = flow_parameters(density_jumps, wave_velocities)
    % Flow parameters for each wave at each interface (Equation 98 in Toro)
    positive_velocity = wave_velocities(:, 2:end - 1) > 0;
    negative_velocity = wave_velocities(:, 2:end - 1) < 0;
    % r corresponds to i = 2-(N - 1)
    r_i_k = density_jumps(:, 1:end - 2) ./ density_jumps(:, 2:end - 1) .* positive_velocity + density_jumps(:, 3:end) ./ density_jumps(:, 2:end - 1) .* negative_velocity;
    r_i_k(density_jumps==0) = 0.75;
end

% function A_k = superbee_limiter(courant_k, r_i_k)
%     % Amplifier for wave k
%     abs_v = abs(courant_k)
%     abs_v(abs_v == 0) = 
%     A_k = (1 - 2 * (1 - abs_v))/abs_v * (r >= 2) +...
%         (1 - r * (1 - abs_v))/abs_v * (r >= 1 & r <= 2) +...
%         1 * (r >= 0.5 & r <= 1) + ...
%         (1 - 2 * r * (1 - abs_v))/abs_v * (r >= 0 & r <= 0.5) +...
%         1 / abs_v * (r <= 0);
% end

function B_k = superbee_limiter(r)
    % SUPERBEE limiter
        B_k = 2 * (r >= 2) +...
        r * (r >= 1 & r < 2) +...
        1 * (r >= 0.5 & r < 1) + ...
        2 * r * (r >= 0 & r < 0.5) +...
        0 * (r <= 0);
end