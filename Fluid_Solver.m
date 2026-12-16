% Vector of conserved variables U = [rho, rho * v, rho * E]
% Flux vector F = [rho * V, rho * v * V + p, rho * E * V + v * p]
% partial t (int(U) over domain) + int(dF/dx) over domain = 0

% Equation 5 from the paper is the descretized conservation:
% dx_i^{n + 1}U_i^{n + 1} - dx_i^n U_i^n = -dt(F_{i+1/2}^n - F_{i-1/2}^n)

% U has the shape: (3, n_cells + 4)
% F has the shape: (3, n_cells + 1), and flux is defined only for non-fictitious cells.

function U_F_p = Fluid_Solver(U_n, L, u_str_n, u_d_n, u_dd_n, gamma, n_cells, cfl_coeff, FSI, dt_max)
 
if nargin < 10
    dt_max = Inf;
end


    % First, calculate flux by the WAF method.
    % L is the zero-displacement length of the fluid domain.

    % Update right fictitious cells using current structural velocity

    if FSI
        v_wall = u_d_n;
    else
        v_wall = 0;
    end

    U_right = U_n(:, n_cells+2:-1:n_cells+1);

    rho_right = U_right(1,:);
    v_right = U_right(2,:)./rho_right;

    p_right = compute_fluid_pressure(U_right(3,:), gamma, rho_right, v_right);

    % Equation 6: Moving-wall boundary condition
    v_fictitious = -v_right + 2*v_wall;

    E_fictitious = compute_fluid_energy(p_right, gamma, rho_right, v_fictitious);

    U_n(:,n_cells+3:n_cells+4) = [rho_right; rho_right.*v_fictitious; E_fictitious];


    % a: Solve Riemann problem
    U_L = U_n(:, 1:end - 1);
    U_R = U_n(:, 2:end);

    riemann_solution = riemann_roe(U_L, U_R, gamma);
    %riemann_solution = riemann_exact(U_L, U_R, gamma);
    density_jumps = riemann_solution{2};
    star_state_vars = riemann_solution{3};
    energy_jumps = riemann_solution{4};

    p_star = star_state_vars(1, :);
    u_star = star_state_vars(2, :);
    rho_L_star = star_state_vars(3, :);
    rho_R_star = star_state_vars(4, :);

    E_L_star = compute_fluid_energy(p_star, gamma, rho_L_star, u_star);
    E_R_star = compute_fluid_energy(p_star, gamma, rho_R_star, u_star);

    U_L_star = [rho_L_star; u_star .* rho_L_star; E_L_star];
    U_R_star = [rho_R_star; u_star .* rho_R_star; E_R_star];

    dt_good = false;

    % Estimate wave velocities for now, correct them with interface
    % velocities below.
    wave_velocities = riemann_solution{1}; % - interface_velocities(3:end - 2);

    if ~FSI
        u_d_avg = 0;
        u_str_n = 0;
        u_d_n = 0;
        u_dd_n = 0;
    end

    dx_n = (u_str_n + L) / n_cells;
    dt_CFL = cfl_coeff * dx_n / max(abs(wave_velocities), [], "all") * 0.95; % Decrease dt by a little bit to hopefully reach a good solution by a reasonable number of iterations.

    dt = min(dt_CFL, dt_max);
    dt_iter = 0;

    while ~dt_good

        dt_iter = dt_iter + 1;

        % Get predicted structural position
        [u_str_nplusone, ~, ~, u_d_avg] = structural_predictor(u_str_n, u_d_n, u_dd_n, dt);
        dx_nplusone = (u_str_nplusone + L) / n_cells;

        % Calculate coordinate velocity at each cell boundary (including the
        % imaginary cells). Then, check Courant number at each cell and 
        interface_velocities = u_d_avg / n_cells * (-2:n_cells + 2);
        wave_velocities = riemann_solution{1} - interface_velocities(2:end - 1);

        courant_k = wave_velocities(:, 2:end - 1) / (dx_n / dt);

        if all(isfinite(courant_k), 'all') && all(abs(courant_k) <= cfl_coeff, 'all') && dx_nplusone > 0

            dt_good = true;

        else

            dt = dt / 2;

        end
    end


    r_i_k = flow_parameters(density_jumps, wave_velocities);
    r_i_k_e = flow_parameters(energy_jumps, wave_velocities);

    B_k = min(superbee_limiter(r_i_k), superbee_limiter(r_i_k_e)); % Choose minimum of density-based or energy-based limiter.


    modified_courant = sign(courant_k) .* (1 - (1 - abs(courant_k)) .* B_k);
    if any(abs(modified_courant) > 1)
        disp(courant_k(abs(modified_courant) > 1))
    end

    %density = U_n(1, :);
    %velocity = U_n(2, :) ./ density;
    %energy = U_n(3, :) ./ density;
    %p = compute_fluid_pressure(energy .* density, gamma, density, velocity);
    %contravariant_velocity = velocity - 0.5 * (interface_velocities(1:end-1) + interface_velocities(2:end));

    % Flux vector at each node
    %F_i = [density .* contravariant_velocity;...
    %       density .* velocity .* contravariant_velocity + p;...
    %       energy .* contravariant_velocity + velocity .* p];

    all_Us = cat(3, U_L, U_L_star, U_R_star, U_R);
    all_Fs = [];
    for i = 1:4
        this_U = all_Us(:, :, i);
        this_density = this_U(1, :);
        this_velocity = this_U(2, :) ./ this_density;
        this_energy = this_U(3, :);
        this_p = compute_fluid_pressure(this_energy, gamma, this_density, this_velocity);
        this_contravariant_v = this_velocity - interface_velocities(2:end-1);
        all_Fs(:,:,i) = [this_density .* this_contravariant_v;...
                         this_density .* this_velocity .* this_contravariant_v + this_p;...
                         this_energy .* this_contravariant_v + this_velocity .* this_p];
    end

    % Flux difference across each wave
    delta_F_i_k = [];
    for k = 1:3
        delta_F_i_k(:,:,k) = all_Fs(:,:,k+1) - all_Fs(:,:,k);
    end

    delta_F_i_k = delta_F_i_k(:,2:end-1,:);
    delta_F_contribution = zeros([3, n_cells+1]);
    
    for i = 1:n_cells+1
        this_contrib = [0; 0; 0];
        for k = 1:3
            this_contrib = this_contrib + 0.5 * modified_courant(k, i) .* delta_F_i_k(:,i,k); % for equation 96 flux
        end

        delta_F_contribution(:, i) = this_contrib;
    end

    % Roe flux from Toro equation 53:
    %F_n = 0.5 * (all_Fs(:, 2:end-1, 1) + all_Fs(:, 2:end-1, 4))

    % Interfacial flux from Toro equation 96:
    % Derived from the flux from U_L_star and U_R_star.
    F_n = 0.5 * (all_Fs(:, 2:end-1, 1) + all_Fs(:, 2:end-1, 4)) - delta_F_contribution;

    % Calculate surface pressure according to Subramaniam Equation 7
    % Use current fluid properties before updating the fluid domain

    rho_N = U_n(1, n_cells + 2);
    v_N = U_n(2, n_cells + 2) / rho_N;

    p_N = compute_fluid_pressure(U_n(3, n_cells + 2), gamma, rho_N, v_N);

    a_N = sqrt(gamma * p_N / rho_N);

    A_N = 2 / ((gamma + 1) * rho_N);
    B_N = (gamma - 1) / (gamma + 1) * p_N;
    C_N = v_N - u_d_avg;

    if v_N < u_d_avg

        surface_p = p_N * (1 + 0.5 * (gamma - 1) * (C_N / a_N))^(2 * gamma / (gamma - 1));
    else

        surface_p = p_N + C_N / (2 * A_N) * (C_N + (C_N^2 + 4 * A_N * (B_N + p_N))^0.5);
    end

    % Apply consistent piston boundary fluxes
    F_n(1,end) = 0;
    F_n(2,end) = surface_p;
    F_n(3,end) = u_d_avg * surface_p;

    % Next, compute new properties from computed flux.
    real_cells = 3:n_cells + 2;

    U_nplusone = zeros(size(U_n));

    F_diff = F_n(:, 2:n_cells + 1) - F_n(:, 1:n_cells);

    % Real cell properties
    U_nplusone(:, real_cells) = (U_n(:, real_cells) * dx_n - dt * (F_diff)) / dx_nplusone;

    % Left fictitious cell properties are reflective symmetric
    U_nplusone(:, 1:2) = U_nplusone(:, 4:-1:3);
    U_nplusone(2, 1:2) = U_nplusone(2, 1:2) * -1;

    if FSI
        % Right fictitious cell properties given by Equation 6
        U_right = U_nplusone(:, real_cells(end):-1:real_cells(end) - 1);
        U1_right_fictitious = U_right(1, :); % density
        v_right = U_right(2, :) ./ U_right(1, :); % velocity

        U2_right_fictitious = (- v_right + 2 * u_d_avg) .* U1_right_fictitious; % density * velocity
        
        % Pressure calculation. See Equation 3 in Toro for pressure-energy relation.
        p_right_fictitious = compute_fluid_pressure(U_right(3,:), gamma, U_right(1,:), U_right(2,:) ./ U_right(1,:));
        U3_right_fictitious = 0.5 * U1_right_fictitious .* (U2_right_fictitious ./ U1_right_fictitious).^2 + ...
            p_right_fictitious / (gamma - 1);
    
    else
        % Right fictitious cells with fixed wall boundary condition
        U1_right_fictitious = U_nplusone(1, real_cells(end):-1:real_cells(end) - 1);
        U2_right_fictitious = -U_nplusone(2, real_cells(end):-1:real_cells(end) - 1);
        U3_right_fictitious = U_nplusone(3, real_cells(end):-1:real_cells(end) - 1);
    end

    U_nplusone(:, real_cells(end) + 1:real_cells(end) + 2) = [U1_right_fictitious; U2_right_fictitious; U3_right_fictitious];
  
   
    U_F_p = {U_nplusone, F_diff, surface_p, dt, u_str_nplusone};
end

function riemann_solution = riemann_exact(U_L, U_R, gamma)
    % Inputs: 3-by-N conserved states [rho; rho*u; total energy density].
    % Outputs: {3-by-N wave speeds, density jumps, 4-by-N star primitives,
    %           3-by-N jumps in specific total energy}.
    n = size(U_L, 2);
    wave_speeds = zeros(3, n);
    density_jumps = zeros(3, n);
    star_state_vars = zeros(4, n);
    energy_jumps = zeros(3, n);
    
    for i = 1:n
        rho_L = U_L(1, i);
        rho_R = U_R(1, i);
        u_L = U_L(2, i) / rho_L;
        u_R = U_R(2, i) / rho_R;
        p_L = (gamma - 1) * (U_L(3, i) - 0.5 * U_L(2, i)^2 / rho_L);
        p_R = (gamma - 1) * (U_R(3, i) - 0.5 * U_R(2, i)^2 / rho_R);
        if ~all(isfinite([rho_L, rho_R, p_L, p_R])) || ...
                rho_L <= 0 || rho_R <= 0 || p_L <= 0 || p_R <= 0
            error('riemann_exact:invalidState', ...
                'Nonphysical state at interface %d: rho_L=%g, p_L=%g, rho_R=%g, p_R=%g', ...
                i, rho_L, p_L, rho_R, p_R);
        end
    
        a_L = sqrt(gamma * p_L / rho_L);
        a_R = sqrt(gamma * p_R / rho_R);
        if u_R - u_L >= 2 * (a_L + a_R) / (gamma - 1)
            error('riemann_exact:vacuum', 'Vacuum forms at interface %d', i);
        end
    
        residual = @(p) pressure_function(p, p_L, rho_L, a_L, gamma) + ...
            pressure_function(p, p_R, rho_R, a_R, gamma) + u_R - u_L;
        upper = max(p_L, p_R);
        while residual(upper) < 0
            upper = 2 * upper;
        end

        if residual(upper) == 0
            p_star = upper;
        else
            p_star = fzero(residual, [0, upper]);
        end
        f_L = pressure_function(p_star, p_L, rho_L, a_L, gamma);
        f_R = pressure_function(p_star, p_R, rho_R, a_R, gamma);
        u_star = 0.5 * (u_L + u_R + f_R - f_L);
    
        if p_star > p_L
            ratio = p_star / p_L;
            rho_L_star = rho_L * ((gamma + 1) * ratio + gamma - 1) / ...
                ((gamma - 1) * ratio + gamma + 1);
            lambda_1 = u_L - a_L * sqrt(1 + (gamma + 1) / (2 * gamma) * (ratio - 1));
        else
            rho_L_star = rho_L * (p_star / p_L)^(1 / gamma);
            lambda_1 = u_L - a_L; % Rarefaction head speed (Toro's WAF choice).
        end
        if p_star > p_R
            ratio = p_star / p_R;
            rho_R_star = rho_R * ((gamma + 1) * ratio + gamma - 1) / ...
                ((gamma - 1) * ratio + gamma + 1);
            lambda_3 = u_R + a_R * sqrt(1 + (gamma + 1) / (2 * gamma) * (ratio - 1));
        else
            rho_R_star = rho_R * (p_star / p_R)^(1 / gamma);
            lambda_3 = u_R + a_R; % Rarefaction head speed.
        end
    
        e_L_star = p_star / ((gamma - 1) * rho_L_star) + 0.5 * u_star^2;
        e_R_star = p_star / ((gamma - 1) * rho_R_star) + 0.5 * u_star^2;
        e_L = U_L(3, i) / rho_L;
        e_R = U_R(3, i) / rho_R;
        wave_speeds(:, i) = [lambda_1; u_star; lambda_3];
        density_jumps(:, i) = [rho_L_star - rho_L; ...
            rho_R_star - rho_L_star; rho_R - rho_R_star];
        star_state_vars(:, i) = [p_star; u_star; rho_L_star; rho_R_star];
        energy_jumps(:, i) = [e_L_star - e_L; e_R_star - e_L_star; e_R - e_R_star];
    end
    riemann_solution = {wave_speeds, density_jumps, star_state_vars, energy_jumps};
end

function f = pressure_function(p, p_k, rho_k, a_k, gamma)
    if p > p_k
        A = 2 / ((gamma + 1) * rho_k);
        B = (gamma - 1) * p_k / (gamma + 1);
        f = (p - p_k) * sqrt(A / (p + B));
    else
        exponent = (gamma - 1) / (2 * gamma);
        f = 2 * a_k / (gamma - 1) * ((p / p_k)^exponent - 1);
    end
end

function riemann_solution = riemann_roe(U_L, U_R, gamma)
    % Returns the solution to the Riemann problem at each cell-cell interface.
    % U_L is a list of cells to the left of each boundary
    % U_R is a list of cells to the right of each boundary
    rho_L = U_L(1, :);
    rho_R = U_R(1, :);
    u_L = U_L(2, :) ./ rho_L;
    u_R = U_R(2, :) ./ rho_R;
    E_L = U_L(3, :);
    E_R = U_R(3, :);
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
    p_star = 0.5 * (gamma - 1) * (E_L + E_R + alpha_avg_1 .* (h_avg - u_avg .* a_avg) - alpha_avg_3 .* (h_avg + u_avg .* a_avg) - 0.5 * u_star.^2 .* (rho_L_star + rho_R_star));
    a_L_star = sqrt(gamma * p_star ./ rho_L_star);
    a_R_star = sqrt(gamma * p_star ./ rho_R_star);

    e_jumps = [compute_fluid_energy(p_star, gamma, rho_L_star, u_star)./rho_L_star-compute_fluid_energy(p_L, gamma, rho_L, u_L)./rho_L;
               compute_fluid_energy(p_star, gamma, rho_R_star, u_star)./rho_R_star-compute_fluid_energy(p_star, gamma, rho_L_star, u_star)./rho_L_star;
               compute_fluid_energy(p_R, gamma, rho_R, u_R)./rho_R-compute_fluid_energy(p_star, gamma, rho_R_star, u_star)./rho_R_star];

    % Reinterpreted wave speeds
    lambda_1 = min([u_L - a_L; u_star - a_L_star]);
    lambda_2 = u_star;
    lambda_3 = max([u_R + a_R; u_star + a_R_star]);

    wave_speeds = [lambda_1; lambda_2; lambda_3];
    density_jumps = [alpha_avg_1; rho_R_star - rho_L_star; alpha_avg_3];
    star_state_vars = [p_star; u_star; rho_L_star; rho_R_star];

    riemann_solution = {};
    riemann_solution{1} = wave_speeds;
    riemann_solution{2} = density_jumps;
    riemann_solution{3} = star_state_vars;
    riemann_solution{4} = e_jumps;
end
   

function r_i_k = flow_parameters(density_jumps, wave_velocities)

    % Identify neighboring and current wave jumps
    left_jump = density_jumps(:, 1:end-2);
    center_jump = density_jumps(:, 2:end-1);
    right_jump = density_jumps(:, 3:end);

    % Determine wave propagation direction
    positive_velocity = wave_velocities(:, 2:end-1) > 0;
    negative_velocity = wave_velocities(:, 2:end-1) < 0;

    % Initialize flow parameters
    r_i_k = zeros(size(center_jump));

    % Identify valid denominators
    valid = center_jump ~= 0;

    % Positive wave velocity: use left neighboring jump
    idx_positive = positive_velocity & valid;
    r_i_k(idx_positive) = left_jump(idx_positive) ./ center_jump(idx_positive);

    % Negative wave velocity: use right neighboring jump
    idx_negative = negative_velocity & valid;

    r_i_k(idx_negative) = right_jump(idx_negative) ./ center_jump(idx_negative);
    r_i_k = max(-2, min(r_i_k, 2));

end

function B_k = superbee_limiter(r)

    B_k = max(0, max(min(2*r,1), min(r,2)));

end