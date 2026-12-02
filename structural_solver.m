% Fluids Project
% 11/26/26

% Structural Inputs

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
% Old variables are current timestep & new is for the next timestep
% dt = timestep

% In main integrated function run time steps so that this runs over again
% for each time needed intead of including it here

function [u_new_A, u_d_new_A, u_dd_new_A, F_new_A, u_new_B, u_d_new_B, u_dd_new_B, F_new_B] = structural_solver(p_interface_A, u_old_A, u_d_old_A, u_dd_old_A, p_interface_B, u_old_B, u_d_old_B, u_dd_old_B, dt, i)

%% Import structural Parmeters
params = structural_inputs()

% Make case A and Case B integrated
ms = [params.ms_A, params.ms_B].*params.A;
ks = [params.ks_A, params.ks_B].*params.A;

% Newmark-Beta coefficient
gamma = params.gamma;

%% Import Information needed from Fluid Solver
% p_interface from fluid solver
p_interface = [p_interface_A, p_interface_B];
%%\

%% Inital conditions and when the solver uses them
% Initial Conditions
u_old0 = params.u_0;
u_d_old0 = params.u_d_0;
u_dd_old0 = params.u_dd_0;

if i == 1

    % Using initial conditions
    u_old = u_old0;
    u_d_old = u_d_old0;
    u_dd_old = u_dd_old0;

else

    % Use most recent updated conditions
    u_old = [u_old_A, u_old_B];
    u_d_old = [u_d_old_A, u_d_old_B];
    u_dd_old = [u_dd_old_A, u_dd_old_B];

end
%%\

%% Solve using Eqs 9-11 from ref. paper
% Equation (10)
% External Force using P_interface from Fluid solver
F_new = (p_interface - params.P0)*params.A; % Pressure Force due to fluid on interface [N]

% Equation (11)
keff = ks + (4.*ms)./dt^2;
Feff = F_new + (4.*ms./dt^2).*u_old + (4.*ms./dt).*u_d_old + ms.*u_dd_old;
u_new = Feff./keff;


% Equation (9)
% Structural Acceleration
u_dd_new = (F_new - ks.*u_new)./ms;


% Newmark-Beta
% Structural Velocity
u_d_new = u_d_old + dt.*((1-gamma).*u_dd_old + gamma.*u_dd_new);
%%\

%% Output Variables
% Case A
F_new_A = F_new(1);
u_new_A = u_new(1);
u_d_new_A = u_d_new(1);
u_dd_new_A = u_dd_new(1);

% Case B
F_new_B = F_new(2);
u_new_B = u_new(2);
u_d_new_B = u_d_new(2);
u_dd_new_B = u_dd_new(2);
%%\

%[appendix]{"version":"1.0"}
%---
