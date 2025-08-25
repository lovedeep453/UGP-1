clc; clear all;
% Initialize parameters
theta = 38;
d = 1;
H_initial = 39;
H_new = H_initial;
W = 250 / 1.25;
g = 9.81;
dia = 1.25 * 0.001;
mu_s = 0.4;
mu_m = 0.79;
mu_w = 0.45;
I_0 = 0.3;
I = 0;
phi_max = 0.60;
a = 0.317;
alpha = 0.797;
phi = phi_max;
V0 = 2.25;
V10 = V0;

% Initialize vectors
v_w = [];
t_w = [0];
phi_w = [];
I_w = [];
H_w = [];

del_t = 0.01;
sin_theta = sind(theta);
cos_theta = cosd(theta);
A = sin_theta - mu_s * cos_theta;

% Ensure the loop runs until t_w reaches or exceeds 10
while t_w(end) <= 10
    C = 2^1.5 * d / (H_new * (phi * H_new * cos_theta)^0.5);
    I = C * V0;
    B = (mu_m - mu_s) / (I + I_0);
    D = A * C - B;

    % Ensure D is positive to prevent domain errors in log
    if D <= 0
        warning('D is non-positive, breaking out of the loop.');
        break;
    end

    % Solve the equation using fsolve with default settings
    % Define the function to solve
    fun = @(v) C * (v - V0) - (B * I_0 * log((v * D + a * I_0) / (V0 * D + a * I_0))) / D - t_w(end) * D;

    % Provide an initial guess
    v_guess = V0;

    % Solve the function using fsolve
    options = optimset('Display','off'); % Turn off display for fsolve
    [v, fval, exitflag] = fsolve(fun, v_guess, options);

    % Check for fsolve success
    if exitflag <= 0
        warning('fsolve did not converge, breaking out of the loop.');
        break;
    end

    I = C * v;
    phi = phi_max; % Uncomment and adjust if dynamic phi is required: phi = phi_max - a * I^alpha;
    H_new = H_initial * phi_max * V10 / (phi * v);
    V0 = v;

    % Update vectors
    v_w = [v_w, V0];
    phi_w = [phi_w, phi];
    I_w = [I_w, I];
    H_w = [H_w, H_new];
    t_w = [t_w, t_w(end) + del_t];
end

% Initialize area
area = zeros(size(t_w));
fname = sprintf('Data-theta_2_%.1f.txt', theta);

% Open file
fileID = fopen(fname, 'w');

for i = 1:length(t_w)-1
    if i > 1
        area(i) = ((v_w(i) + v_w(i - 1)) * (t_w(i) - t_w(i - 1)) / 2) + area(i - 1);
    end
    fprintf(fileID, '%f\t%f\t%f\t%f\t%f\t%f\n', t_w(i), area(i), v_w(i), H_w(i), phi_w(i), I_w(i));
end

% Close file
fclose(fileID);
