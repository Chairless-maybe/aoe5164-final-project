function p = compute_fluid_pressure(E, gamma, rho, v)
p = (gamma - 1) .* (E - 0.5 .* rho .* v.^2);
end

%[appendix]{"version":"1.0"}
%---
