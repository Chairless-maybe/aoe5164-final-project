function [u_pred, u_d_pred, u_dd_pred, u_d_interface_pred] = structural_predictor(u_old, u_d_old, u_dd_old, dt)

% Prediction of Structural Parameters, Assuming constant acceleration
% (Section 4.4 of reference paper)

% Predicted structural acceleration
u_dd_pred = u_dd_old;

% Predicted structural velocity
u_d_pred = u_d_old + dt.*u_dd_pred;

% Predicted structural displacement
u_pred = u_old + (dt/2).*(u_d_old + u_d_pred);

% Equation (12)
% Interface boundary velocity
u_d_interface_pred = (u_d_old + u_d_pred)./2;

end

%[appendix]{"version":"1.0"}
%---
