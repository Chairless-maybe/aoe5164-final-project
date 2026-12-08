function E = compute_fluid_energy(p, gamma, rho, v)
    E = 0.5 * rho .* v.^2 + p ./ (gamma - 1);
end