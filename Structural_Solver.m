% Fluids Project
% 11/26/26

% Structural Inputs

clc
clear

% Following structural solver method in Blast response simulation of an elastic structure: Evaluation of the
%fluid–structure interaction effect by Subramaniam \

% Model uses 1-DOF & shock tube with frictionless piston

% The structural solver is responsible for calculating:
% Structural displacement, \(u_s(t)\)
% Structural velocity, \(\dot u_s(t)\)
% Structural acceleration, \(\ddot u_s(t)\)
% The position of the fluid–structure interface
% The velocity of the fluid–structure interface

% Notes
% Needed equations, 9-11 from paper
% EOM = ms*us_dd + ks*us == fs(t)
% EF = (P_d(t) - P0)*A == fs(t)


% Inputs
% ms, ks, dt, F_new, u_old, u_d_old, u_dd_old, F_new, dt
% Solve for u_new, u_d_new, u_dd_new

% In main integrated function run time steps so that this runs over again
% for each time needed intead of including it here

function [u_new_A, u_d_new_A, u_dd_new_A, u_new_B, u_d_new_B, u_dd_new_B] = structural_solver(ms_A, ks_A, u_old_A, u_d_old_A, u_dd_old_A, F_new_A, ms_B, ks_B, u_old_B, u_d_old_B, u_dd_old_B, F_new_B, dt)

params = structural_inputs()


% Solves for Case A

 


% Solves for Case B



end


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":16}
%---
