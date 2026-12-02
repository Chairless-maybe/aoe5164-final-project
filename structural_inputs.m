% Fluids Project
% 11/26/26

% Structural Inputs

% Following structural solver method in Blast response simulation of an elastic structure: Evaluation of the
%fluid–structure interaction effect by Subramaniam \

% Model uses 1-DOF & shock tube with frictionless piston


function params = structural_inputs()


% Initialize structural parameters

% Shared Structural properties
params.P0 = 101325; % ambient pressure [Pa = 1atm]
params.A = 1; % Unit cross-sectinal area [m^2]

% Case A
params.ms_A = 148.2; % Mass per unit area [kg/m^2]
params.ks_A = 1.397e6; % Stiffness per unit area [N/m^3]
params.TN_A = 0.064715; % natural period [s]

% Case B
params.ms_B = 1482; % Mass per unit area [kg/m^2]
params.ks_B = 1.397e8;        % Stiffness per unit area [N/m^3]
params.TN_B = 0.020465; % natural period [s]

% natural frequency, rad/s
params.wn_A = sqrt(params.ks_A/params.ms_A);
params.wn_B = sqrt(params.ks_B/params.ms_B);

% Initial Conditions for Case A and B
params.u_0 = [0, 0];
params.u_d_0 = [0, 0];
params.u_dd_0 = [0, 0];

% Newmark-beta method
% Newmark-beta ceofficients
params.Beta = 1/4;
params.gamma = 1/2;


end


%[appendix]{"version":"1.0"}
%---
